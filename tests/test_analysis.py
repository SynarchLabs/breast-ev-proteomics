"""Pruebas sobre la ejecución de python run.py."""
import os
import unittest
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"runs"/os.environ.get("EV_TEST_RUN","current")


def table(name):
    return pd.read_csv(OUT/"tables"/(name+".csv"),float_precision="round_trip")


class Analysis(unittest.TestCase):
    def test_cohorts(self):
        for name, rows, cols, prefix in [("xu",114,358,"X"),("hyon",130,21,"H"),("cptac",80,18,"C")]:
            d = pd.read_csv(ROOT/"data/input"/(name+".csv"))
            self.assertEqual(d.shape,(rows,cols))
            self.assertTrue(d["sample"].is_unique and d["sample"].str.fullmatch(prefix+r"\d{3}").all())

    def test_discovery(self):
        self.assertEqual(table("01_counts").strict.tolist(),[45,41,80,53,13,27])
        self.assertEqual(table("01_union").protein_ac.nunique(),123)
        t = table("01_shen")
        self.assertEqual([t.s4.sum(),t.s7_rule.sum(),t.s7_published.sum()],[348,223,94])

    def test_candidates(self):
        self.assertEqual(table("02_counts").xu.tolist(),[3,4,6,15,142])
        self.assertEqual(table("02_strict_hits").human_accession.count(),42)
        self.assertEqual(len(table("02_pools").query("route=='common'")),8)

    def test_oof(self):
        d = table("03_oof")
        self.assertEqual(len(d),18078)
        key = ["cohort","experiment","route","mode","seed"]
        self.assertFalse(d.duplicated(key+["sample"]).any())
        self.assertTrue((d.groupby(key).fold.nunique()==5).all())
        np.testing.assert_allclose(d[["LumA","LumB","HER2","Basal","TNBC","Normal"]].sum(axis=1),1)
        s = table("03_folds")
        self.assertEqual(len(d[key+["fold"]].drop_duplicates().merge(s,on=key+["fold"],validate="1:1")),len(s))

    def test_reference(self):
        d = table("04_comparison")
        self.assertEqual(len(d),26)
        self.assertTrue(d.auc.between(0,1).all())
        if OUT.name=="current":
            self.assertEqual(int((d.delta.abs()<1e-8).sum()),25)
            self.assertAlmostEqual(d.query("route=='panel_b'").auc.item(),.719250646,places=7)

    def test_xu(self):
        d = table("05_xu_pairs").query("rule=='at_min'")
        self.assertEqual(d.ordered.tolist(),[2093,2091])
        self.assertEqual(d.tied.tolist(),[0,1])
        self.assertEqual(d.reversed.tolist(),[0,1])

    def test_cfl2(self):
        d = table("06_cfl2_pairs")
        self.assertEqual(d.tied.tolist(),[0,2160,150])
        self.assertEqual(d.pairs.tolist(),[2093,2365,153])
        np.testing.assert_allclose((d.greater+.5*d.tied)/d.pairs,d.concordance)

    def test_screen(self):
        for target, stem in [("TNBC","cruce_combinaciones"),("LumA","luminal_a")]:
            new = pd.read_csv(ROOT/f"results/tables/08_{target}.csv").set_index("genes")
            old = pd.read_csv(ROOT/f"data/reference/{stem}_cribado_completo.csv").set_index("genes")
            self.assertEqual(new.index.nunique(),9384)
            np.testing.assert_allclose(new.auc.sort_index(),old.auc_cribado.sort_index())

    def test_plots(self):
        for name in ["discovery","audit"]:
            self.assertTrue((OUT/f"figures/{name}.png").read_bytes().startswith(b"\x89PNG"))


if __name__=="__main__":
    unittest.main()
