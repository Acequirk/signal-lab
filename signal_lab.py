"""Synthetic periodic signal detection with independent null calibration.

A simplified box-model transit search; not an astronomical discovery pipeline.
All generated observations are synthetic.
"""
from __future__ import annotations
import argparse, csv, json, math, sqlite3
from pathlib import Path
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class SearchGrid:
    times: np.ndarray
    periods: np.ndarray
    phases: np.ndarray
    durations: np.ndarray
    templates: np.ndarray
    norm: np.ndarray

def grid(times: np.ndarray) -> SearchGrid:
    """Center and L2-normalize boxes so scores compare different duty cycles."""
    if len(times) < 50 or not np.all(np.diff(times)>0):
        raise ValueError("need at least 50 strictly increasing observation times")
    params=[]
    for period in np.arange(2., 7.51, .1):
        for phase in np.linspace(0, 1, 32, endpoint=False):
            for duration in (.17,.25):
                params.append((period, phase, duration))
    p,ph,d=np.asarray(params).T
    delta=(times[None,:]-p[:,None]*ph[:,None]+p[:,None]/2)%p[:,None]-p[:,None]/2
    mask=(np.abs(delta)<d[:,None]/2).astype(np.float32)
    mask-=mask.mean(axis=1,keepdims=True)
    norm=np.linalg.norm(mask,axis=1)
    keep=norm>0
    return SearchGrid(times,p[keep],ph[keep],d[keep],mask[keep]/norm[keep,None],norm[keep])

def observe(times: np.ndarray, rng: np.random.Generator, depth: float, sigma: float, rho: float):
    """Synthetic normalized light curve with optional stationary AR(1) noise."""
    if depth<0 or sigma<=0 or not 0<=rho<1:
        raise ValueError("invalid depth, noise, or autocorrelation")
    period=rng.uniform(2.2,7.3) if depth>0 else None
    phase=rng.random() if depth>0 else None
    duration=rng.uniform(.17,.25) if depth>0 else None
    noise=rng.normal(size=len(times))
    # Cadence is irregular: decay correlation over gaps on a one-hour reference cadence.
    for i in range(1,len(times)):
        a=rho**((times[i]-times[i-1])*24)
        noise[i]=a*noise[i-1]+math.sqrt(1-a*a)*noise[i]
    flux=1+sigma*noise
    if depth>0:
        delta=(times-period*phase+period/2)%period-period/2
        flux-=depth*(np.abs(delta)<duration/2)
    return flux, period, phase, duration

def scores(g: SearchGrid, flux: np.ndarray):
    """Blindly scan all periods/phases. The known simulation labels are never used."""
    y=np.atleast_2d(np.asarray(flux,dtype=np.float32))
    if y.shape[1]!=len(g.times) or not np.all(np.isfinite(y)):
        raise ValueError("flux and times must align and be finite")
    y=y-y.mean(axis=1,keepdims=True)
    sigma=np.std(y,axis=1,ddof=1)
    sigma=np.maximum(sigma,1e-9)
    matched=-(y @ g.templates.T)
    idx=matched.argmax(axis=1)
    rows=np.arange(len(y))
    contrast=matched[rows,idx]
    return dict(score=contrast/sigma, baseline=-y.min(axis=1)/sigma,
                period=g.periods[idx],phase=g.phases[idx],duration=g.durations[idx],
                depth=contrast/g.norm[idx])

def threshold(null_scores: np.ndarray, alpha: float=.05)->float:
    """Conservative empirical cutoff; threshold is set only from independent nulls."""
    if not 0<alpha<1 or len(null_scores)<20:
        raise ValueError("calibration requires at least 20 null trials and 0<alpha<1")
    return float(np.quantile(null_scores,1-alpha,method="higher"))

def auc(pos,neg):
    pos,neg=np.asarray(pos),np.asarray(neg)
    diff=pos[:,None]-neg[None,:]
    return float(((diff>0)+.5*(diff==0)).mean())

def wilson(k,n):
    if not n:return [None,None]
    p=k/n; z=1.95996398454; d=1+z*z/n
    center=(p+z*z/2/n)/d; half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return [max(0,center-half),min(1,center+half)]

def experiment(seed=20261222,cal_n=300,per_class=240,dropout=.12):
    if not 0<=dropout<.5 or per_class<40 or cal_n<20 or per_class%4:
        raise ValueError("dropout in [0,.5), >=20 calibration, test per class >=40 divisible by 4")
    times=np.arange(0,30,1/24)
    rng=np.random.default_rng(seed)
    times=times[rng.random(len(times))>=dropout]
    g=grid(times)
    trials=[]; summaries=[]; examples={}
    for scenario,rho in (("white",0.),("correlated",.65)):
        # Independent RNG streams for calibration and evaluation.
        child=np.random.SeedSequence([seed,int(rho*1000)]).spawn(2)
        c=np.random.default_rng(child[0]); e=np.random.default_rng(child[1])
        cal=np.array([observe(times,c,0.,.001,rho)[0] for _ in range(cal_n)])
        cs=scores(g,cal)
        ct=threshold(cs["score"]); bt=threshold(cs["baseline"])
        depths=np.concatenate([np.zeros(per_class),np.repeat([.0004,.0008,.0015,.003],per_class//4)])
        e.shuffle(depths)
        generated=[observe(times,e,float(depth),.001,rho) for depth in depths]
        flux=np.array([x[0] for x in generated]); sc=scores(g,flux)
        rows=[]
        for i,depth in enumerate(depths):
            p=generated[i][1]
            row=dict(scenario=scenario,trial=i,signal=int(depth>0),depth_ppm=float(depth*1e6),
                     true_period_days=p,estimated_period_days=float(sc['period'][i]),
                     estimated_depth_ppm=float(sc['depth'][i]*1e6),
                     score=float(sc['score'][i]),baseline_score=float(sc['baseline'][i]),
                     detected=int(sc['score'][i]>ct),baseline_detected=int(sc['baseline'][i]>bt),
                     period_recovered=None if p is None else int(abs(sc['period'][i]-p)/p<.05))
            rows.append(row)
        trials.extend(rows)
        positive=[r for r in rows if r['signal']]; negative=[r for r in rows if not r['signal']]
        for method,col,scorecol,cut in (("periodic_box","detected","score",ct),("single_dip","baseline_detected","baseline_score",bt)):
            tp=sum(r[col] for r in positive); fp=sum(r[col] for r in negative)
            summaries.append(dict(scenario=scenario,method=method,threshold=cut,calibration_nulls=cal_n,
              test_positive=len(positive),test_negative=len(negative),tp=tp,fp=fp,
              recall=tp/len(positive),recall_ci=wilson(tp,len(positive)),fpr=fp/len(negative),
              fpr_ci=wilson(fp,len(negative)),auc=auc([r[scorecol] for r in positive],[r[scorecol] for r in negative]),
              detected_period_accuracy=(sum(r['period_recovered'] for r in positive if r[col])/tp if method=="periodic_box" and tp else None),
              by_depth={str(int(x)):sum(r[col] for r in positive if r['depth_ppm']==x)/sum(1 for r in positive if r['depth_ppm']==x) for x in (400,800,1500,3000)}))
        # Pick the first injected 1500 ppm trial, whether detected or not (no cherry-picking).
        idx=next(i for i,d in enumerate(depths) if d==.0015)
        examples[scenario]=dict(time=times.tolist(),flux=flux[idx].tolist(),true_period=generated[idx][1],
            period=float(sc['period'][idx]),phase=float(sc['phase'][idx]),duration=float(sc['duration'][idx]),
            depth=float(sc['depth'][idx]),score=float(sc['score'][idx]),threshold=ct,detected=bool(sc['score'][idx]>ct))
    return trials,summaries,examples,dict(seed=seed,calibration_per_scenario=cal_n,
        test_per_class_per_scenario=per_class,observation_count=len(times),dropout_probability=dropout,
        template_count=len(g.periods),noise_sigma_ppm=1000)

def save(out:Path,trials,summaries,examples,config):
    out.mkdir(parents=True,exist_ok=True)
    with (out/"trials.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(trials[0]));w.writeheader();w.writerows(trials)
    data={"config":config,"metrics":summaries,"examples":examples}
    (out/"summary.json").write_text(json.dumps(data,indent=2))
    with sqlite3.connect(out/"signals.sqlite") as db:
        db.execute("DROP TABLE IF EXISTS trials")
        db.execute("""CREATE TABLE trials(scenario TEXT, trial INTEGER, signal INTEGER, depth_ppm REAL,
           true_period_days REAL, estimated_period_days REAL, estimated_depth_ppm REAL,
           score REAL, baseline_score REAL, detected INTEGER, baseline_detected INTEGER, period_recovered INTEGER,
           PRIMARY KEY(scenario,trial))""")
        db.executemany("INSERT INTO trials VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",[tuple(r.values()) for r in trials])
        db.execute("CREATE VIEW IF NOT EXISTS detection_by_depth AS SELECT scenario,depth_ppm,count(*) n,avg(detected) recovery,avg(baseline_detected) baseline FROM trials GROUP BY scenario,depth_ppm")
    # Self-contained report; JS only reads generated local example and held-out metrics.
    html=(Path(__file__).parent/"dashboard_template.html").read_text().replace("/*__DATA__*/",json.dumps(data,separators=(",",":")))
    (out/"dashboard.html").write_text(html)
    print(json.dumps({"config":config,"metrics":summaries},indent=2))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seed",type=int,default=20261222)
    p.add_argument("--calibration",type=int,default=300)
    p.add_argument("--test-per-class",type=int,default=240)
    p.add_argument("--dropout",type=float,default=.12)
    p.add_argument("--out",type=Path,default=Path("outputs"))
    args=p.parse_args()
    save(args.out,*experiment(args.seed,args.calibration,args.test_per_class,args.dropout))
if __name__=="__main__":main()
