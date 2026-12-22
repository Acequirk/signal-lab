"""Validation case study: Kepler-6 (MAST DR25, Quarter 1), real photometry.

Find a periodic box on the first 75% of cleaned observations, predict the
remaining 25% without re-fitting, and only then compare the period to NASA.
"""
from __future__ import annotations
import argparse,csv,hashlib,json,sqlite3
from pathlib import Path
import numpy as np
from astropy.io import fits
from signal_lab import grid,scores

SOURCE_URL="https://archive.stsci.edu/pub/kepler/lightcurves/0108/010874614/kplr010874614-2009166043257_llc.fits"
CATALOG_URL="https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-6%20b"
CATALOG_PERIOD=3.234699282
MIRROR_URL="https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0108/010874614/kplr010874614-2009166043257_llc.fits"
VERIFIED_SHA256="9fa1cfd9ec06c1640dd622cbcc68808219d6d7af8630798d2402e97509d1d615"

def load_photometry(path):
    """Reject flagged/nonfinite cadences. Preserve observed time and original row."""
    path=Path(path)
    with fits.open(path,memmap=False,checksum=True) as hd:
        hdr=hd[0].header
        checksum_status={h.name:int(h.verify_checksum()) for h in hd}
        if hdr.get("KEPLERID")!=10874614 or hdr.get("QUARTER")!=1:
            raise ValueError("Expected Kepler-6 KIC 10874614, quarter 1")
        d=hd["LIGHTCURVE"].data
        t=np.array(d["TIME"],float); f=np.array(d["PDCSAP_FLUX"],float)
        err=np.array(d["PDCSAP_FLUX_ERR"],float);q=np.array(d["SAP_QUALITY"],int)
        good=(q==0)&np.isfinite(t)&np.isfinite(f)&np.isfinite(err)&(f>0)&(err>0)
        idx=np.flatnonzero(good)
        o=np.argsort(t[idx]);idx=idx[o];t=t[idx];f=f[idx];err=err[idx]
        if len(t)<100 or np.any(np.diff(t)<=0):raise ValueError("Insufficient or duplicate times")
        provenance=dict(source_url=SOURCE_URL,catalog_url=CATALOG_URL,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                        fits_checksum_status=checksum_status,mirror_url=MIRROR_URL,
                        matches_archive_and_mirror_sha256=(hashlib.sha256(path.read_bytes()).hexdigest()==VERIFIED_SHA256),
                        kepler_id=int(hdr["KEPLERID"]),quarter=int(hdr["QUARTER"]),data_release=int(hdr["DATA_REL"]),
                        flux_column="PDCSAP_FLUX",time_reference="BKJD (BJD - 2454833)",raw_rows=len(d),valid_rows=len(t),rejected_rows=len(d)-len(t),
                        first_bkjd=float(t[0]),last_bkjd=float(t[-1]))
    return t,f,err,idx,provenance

def box(t,period,phase,duration):
    return np.abs((t-period*phase+period/2)%period-period/2)<duration/2

def contrast(y,inside):
    if inside.sum()<3 or (~inside).sum()<3:return None
    return float(y[~inside].mean()-y[inside].mean())

def blind_search(t,y):
    coarse=scores(grid(t),y)
    p0=float(coarse["period"][0])
    # Refine only the highest-scoring coarse peak; no catalog period in search.
    best=None
    yy=y-y.mean(); sig=float(y.std(ddof=1))
    if sig<=0:raise ValueError("No flux variation")
    phase_grid=np.arange(96)/96
    duration_grid=np.array([.10,.14,.18,.22,.26,.30])
    phases=np.repeat(phase_grid,len(duration_grid)); durations=np.tile(duration_grid,len(phase_grid))
    for p in np.arange(max(2.,p0-.15),min(7.5,p0+.15)+.0001,.002):
        delta=(t[None,:]-p*phases[:,None]+p/2)%p-p/2
        m=np.abs(delta)<durations[:,None]/2
        n=m.sum(axis=1);valid=(n>=3)&((len(t)-n)>=3)
        norm=np.sqrt(n*(1-n/len(t)))
        stat=np.where(valid,-(m@yy)/np.maximum(norm,1e-9)/sig,-np.inf)
        i=int(stat.argmax())
        if best is None or stat[i]>best["score"]:
            inside=m[i]
            best=dict(period=float(p),phase=float(phases[i]),duration=float(durations[i]),score=float(stat[i]),depth=float(contrast(y,inside)))
    return best

def analyze(path,out):
    t,raw,err,idx,meta=load_photometry(path)
    elapsed=t-t[0]; cut=elapsed[0]+.75*(elapsed[-1]-elapsed[0])
    is_train=elapsed<cut
    # Normalization fixed using training flux only.
    median=float(np.median(raw[is_train])); y=raw/median; e=err/median
    fit=blind_search(elapsed[is_train],y[is_train])
    predicted=box(elapsed,fit["period"],fit["phase"],fit["duration"])
    test=~is_train
    holdout_depth=contrast(y[test],predicted[test])
    if holdout_depth is None:raise ValueError("Not enough holdout transit data")
    days_error=abs(fit["period"]-CATALOG_PERIOD)
    # Comparison only here; known target selected intentionally, not a discovery.
    metrics=dict(provenance=meta,fit_rows=int(is_train.sum()),holdout_rows=int(test.sum()),
        fit_span_days=float(np.ptp(elapsed[is_train])),holdout_span_days=float(np.ptp(elapsed[test])),
        split_bkjd=float(t[0]+cut),period_days=fit["period"],catalog_period_days=CATALOG_PERIOD,
        absolute_period_error_days=days_error,relative_period_error_pct=100*days_error/CATALOG_PERIOD,
        estimated_phase=fit["phase"],duration_days=fit["duration"],training_score=fit["score"],
        fit_depth_ppm=fit["depth"]*1e6,holdout_depth_ppm=holdout_depth*1e6,
        holdout_in_transit_rows=int(predicted[test].sum()),holdout_out_of_transit_rows=int((~predicted[test]).sum()),
        holdout_predicted_transits=len(np.unique(np.rint(elapsed[test & predicted]/fit["period"]-fit["phase"]).astype(int))))
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    phase=((elapsed/fit["period"]-fit["phase"]+.5)%1)-.5
    for i in range(len(t)):
        rows.append((int(idx[i]),float(t[i]),float(elapsed[i]),float(y[i]),float(e[i]),float(phase[i]),"train" if is_train[i] else "holdout",int(predicted[i])))
    fields=["source_row_zero_based","time_bkjd","elapsed_days","normalized_flux","normalized_flux_error","phase_cycles","split","predicted_transit"]
    with (out/"kepler_observations.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(fields);w.writerows(rows)
    with sqlite3.connect(out/"kepler.sqlite") as db:
        db.execute("DROP TABLE IF EXISTS observations")
        db.execute("""CREATE TABLE observations(source_row_zero_based INTEGER PRIMARY KEY,time_bkjd REAL,elapsed_days REAL,
           normalized_flux REAL,normalized_flux_error REAL,phase_cycles REAL,split TEXT,predicted_transit INTEGER)""")
        db.executemany("INSERT INTO observations VALUES(?,?,?,?,?,?,?,?)",rows)
        db.execute("CREATE VIEW IF NOT EXISTS transit_summary AS SELECT split,predicted_transit,COUNT(*) n,AVG(normalized_flux) mean_flux FROM observations GROUP BY split,predicted_transit")
    (out/"kepler_metrics.json").write_text(json.dumps(metrics,indent=2))
    chart_data={"metrics":metrics,"phase":phase.tolist(),"flux_ppm":((y-1)*1e6).tolist(),"train":is_train.tolist(),"time":elapsed.tolist()}
    html=(Path(__file__).parent/"kepler_template.html").read_text().replace("/*__DATA__*/",json.dumps(chart_data,separators=(",",":")))
    (out/"kepler_case.html").write_text(html)
    return metrics

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fits",type=Path,default=Path("data/kepler6_q1.fits"))
    p.add_argument("--out",type=Path,default=Path("outputs"))
    a=p.parse_args()
    print(json.dumps(analyze(a.fits,a.out),indent=2))
if __name__=="__main__":main()
