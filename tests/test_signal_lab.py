import unittest
import json,sqlite3,tempfile,contextlib,io
from pathlib import Path
import numpy as np
from signal_lab import grid,observe,scores,threshold,auc,wilson,experiment,save

class TestSignal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t=np.arange(0,30,1/24)
        cls.g=grid(cls.t)
    def test_grid_centered(self):
        np.testing.assert_allclose(self.g.templates.mean(axis=1),0,atol=1e-6)
    def test_grid_norm(self):
        np.testing.assert_allclose(np.linalg.norm(self.g.templates,axis=1),1,atol=1e-6)
    def test_known_signal(self):
        t=self.t
        j=np.flatnonzero(np.isclose(self.g.periods,4.2)&np.isclose(self.g.phases,.25)&np.isclose(self.g.durations,.25))[0]
        p=self.g.periods[j];ph=self.g.phases[j];duration=self.g.durations[j]
        mask=np.abs((t-p*ph+p/2)%p-p/2)<duration/2
        flux=1-.01*mask
        r=scores(self.g,flux)
        self.assertAlmostEqual(r["period"][0],p,places=5)
        self.assertAlmostEqual(r["depth"][0],.01,places=5)
    def test_scale_invariant(self):
        f=observe(self.t,np.random.default_rng(3),.001,.001,.3)[0]
        a=scores(self.g,f); b=scores(self.g,3*f+4)
        np.testing.assert_allclose(a["score"],b["score"],rtol=1e-3)
    def test_null_label(self):
        _,p,ph,d=observe(self.t,np.random.default_rng(3),0,.001,0)
        self.assertEqual((p,ph,d),(None,None,None))
    def test_reproducible(self):
        a=observe(self.t,np.random.default_rng(5),.002,.001,.65)
        b=observe(self.t,np.random.default_rng(5),.002,.001,.65)
        np.testing.assert_array_equal(a[0],b[0]);self.assertEqual(a[1:],b[1:])
    def test_invalid_values(self):
        with self.assertRaises(ValueError):scores(self.g,np.full(len(self.t),np.nan))
        with self.assertRaises(ValueError):observe(self.t,np.random.default_rng(5),0,-1,0)
        with self.assertRaises(ValueError):grid(np.zeros(50))
    def test_threshold(self):
        cal=np.arange(100); c=threshold(cal)
        self.assertLessEqual(np.mean(cal>c),.05)
    def test_auc(self):
        self.assertEqual(auc([2,3],[0,1]),1)
        self.assertEqual(auc([1],[1]),.5)
        self.assertEqual(auc([0],[1]),0)
    def test_wilson(self):
        lo,hi=wilson(5,10); self.assertLess(lo,.5);self.assertGreater(hi,.5)
        self.assertEqual(wilson(0,0),[None,None])
    def test_end_to_end(self):
        trials,ms,ex,cfg=experiment(seed=9,cal_n=40,per_class=40)
        self.assertEqual(len(trials),160)
        self.assertEqual(len(ms),4)
        for m in ms:
            self.assertEqual(m['test_positive'],40);self.assertEqual(m['test_negative'],40)
            self.assertTrue(0<=m['fpr']<=1 and 0<=m['auc']<=1)
        for r in trials:
            self.assertEqual(r['true_period_days'] is None,not r['signal'])
        with tempfile.TemporaryDirectory() as tmp:
            with contextlib.redirect_stdout(io.StringIO()):
                save(Path(tmp),trials,ms,ex,cfg)
            with sqlite3.connect(Path(tmp)/"signals.sqlite") as db:
                self.assertEqual(db.execute("SELECT count(*) FROM trials").fetchone()[0],160)
                self.assertEqual(db.execute("SELECT count(*) FROM detection_by_depth").fetchone()[0],10)
            self.assertEqual(json.loads((Path(tmp)/"summary.json").read_text())["config"]["seed"],9)
            html=(Path(tmp)/"dashboard.html").read_text()
            self.assertIn("SignalLab",html);self.assertNotIn("/*__DATA__*/",html)

if __name__=="__main__":unittest.main()
