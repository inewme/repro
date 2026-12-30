# -*- coding: utf-8 -*-
"""Unit tests for scripts/scoring_package.py (run: python scripts/test_scoring_package.py)."""
import os
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scoring_package as sp


class TestScoringPackage(unittest.TestCase):
    def test_sm_distance(self):
        self.assertAlmostEqual(float(sp.sm_distance(1.0)), 0.0)
        self.assertAlmostEqual(float(sp.sm_distance(0.0)), 1.0)
        self.assertAlmostEqual(float(sp.sm_distance(1.5)), -0.5)

    def test_identity_preservation(self):
        self.assertAlmostEqual(float(sp.identity_preservation(0.0)), 1.0)
        self.assertAlmostEqual(float(sp.identity_preservation(0.5)), 0.5)
        self.assertAlmostEqual(float(sp.identity_preservation(1.5)), 0.0)

    def test_m_escape(self):
        self.assertAlmostEqual(float(sp.m_escape_from_delta(-0.432, 0.432)), 1.0)
        self.assertAlmostEqual(float(sp.m_escape_from_delta(0.432, 0.432)), -1.0)

    def test_classify(self):
        self.assertEqual(sp.classify(0.2, 0.8, 0.5), "corridor_A_reset")
        self.assertEqual(sp.classify(0.2, 0.8, 1.2), "M_escape")
        self.assertEqual(sp.classify(0.2, 0.4, 0.5), "identity_fail")
        self.assertEqual(sp.classify(0.8, 0.8, 0.5), "no_A_reset")
        self.assertEqual(sp.classify(np.nan, 0.8, 0.5), "no_SM_reference")

    def test_score_expression_direction(self):
        # 2 samples: up genes high in old (s2), dn genes high in young (s1)
        genes = ["UP1", "UP2", "DN1", "DN2", "MAT1", "MAT2", "IMM1", "IMM2"]
        expr = pd.DataFrame({
            "young": [1, 2, 10, 11, 2, 3, 9, 8],
            "old":   [10, 11, 2, 3, 9, 8, 2, 3],
        }, index=genes)
        sigs = {"a_pan_up": {"UP1", "UP2"}, "a_pan_dn": {"DN1", "DN2"},
                "a_kid_up": {"UP1"}, "a_kid_dn": {"DN1"},
                "m_imm": {"IMM1", "IMM2"}, "m_mat": {"MAT1", "MAT2"}}
        out, hits = sp.score_expression(expr, sigs)
        self.assertGreater(out.loc["old", "A_pan"], out.loc["young", "A_pan"])
        self.assertGreater(out.loc["old", "Mmat"], out.loc["young", "Mmat"])
        self.assertEqual(hits["a_pan_up"], 2)
        self.assertEqual(hits["m_mat"], 2)

    def test_score_csv_roundtrip(self):
        with tempfile.TemporaryDirectory() as td:
            res = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
            sigs = sp.load_signatures(res)
            # use a few real signature genes so hits are non-zero
            up = sorted(sigs["a_pan_up"])[:5]
            dn = sorted(sigs["a_pan_dn"])[:5]
            genes = up + dn
            expr = pd.DataFrame({"s1": np.arange(1, len(genes) + 1, dtype=float),
                                 "s2": np.arange(len(genes), 0, -1, dtype=float)}, index=genes)
            inp = os.path.join(td, "in.csv")
            outp = os.path.join(td, "out.csv")
            expr.to_csv(inp)
            scores, hits = sp.score_csv(inp, outp, res)
            self.assertTrue(os.path.exists(outp))
            self.assertEqual(list(scores.columns), ["A_pan", "A_kid", "Mmat", "Mimm"])
            self.assertGreaterEqual(hits["a_pan_up"], 5)


if __name__ == "__main__":
    unittest.main(verbosity=2)
