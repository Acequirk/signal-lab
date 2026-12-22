import unittest,tempfile,json,sqlite3,warnings
from pathlib import Path
import numpy as np
from kepler_case import load_photometry,blind_search,box,contrast,analyze
FITS=Path(__file__).resolve().parent.parent/"data"/"kepler6_q1.fits"
class TestKepler(unittest.TestCase):
    def test_provenance_and_quality(self):
        t,y,e,idx,m=load_photometry(FITS)
        self.assertEqual(m["kepler_id"],10874614)
        self.assertEqual(m["raw_rows"],1639)
        self.assertEqual(m["valid_rows"],1405)
        self.assertTrue(m["matches_archive_and_mirror_sha256"])
        self.assertTrue(np.all(np.diff(t)>0));self.assertTrue(np.all(np.isfinite(y)))
    def test_box_search_independent_of_catalog(self):
        t=np.arange(0,24,1/24)
        p=5.11
        f=1-.01*box(t,p,.23,.18)+np.random.default_rng(12).normal(0,.0001,len(t))
        r=blind_search(t,f)
        self.assertLess(abs(r["period"]-p),.04)
        self.assertNotAlmostEqual(r["period"],3.234699282)
    def test_contrast(self):
        y=np.array([1.,1.,1.,.99,.99,.99])
        self.assertAlmostEqual(contrast(y,np.array([0,0,0,1,1,1],bool)),.01)
    def test_fits_analysis_end_to_end(self):
        with tempfile.TemporaryDirectory() as d:
            m=analyze(FITS,d)
            self.assertLess(m["relative_period_error_pct"],.5)
            self.assertEqual(m["fit_rows"]+m["holdout_rows"],1405)
            self.assertGreater(m["holdout_depth_ppm"],0)
            self.assertGreaterEqual(m["holdout_predicted_transits"],2)
            with sqlite3.connect(Path(d)/"kepler.sqlite") as db:
                self.assertEqual(db.execute("SELECT count(*) FROM observations").fetchone()[0],1405)
                self.assertEqual(db.execute("SELECT count(*) FROM transit_summary").fetchone()[0],4)
            self.assertNotIn("/*__DATA__*/",(Path(d)/"kepler_case.html").read_text())
            self.assertEqual(json.loads((Path(d)/"kepler_metrics.json").read_text())["provenance"]["quarter"],1)
if __name__=="__main__":unittest.main()
