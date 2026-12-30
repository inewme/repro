# -*- coding: utf-8 -*-
"""Regression test for the A-axis scorer (stdlib unittest, no pytest needed)."""
import os
import sys
import unittest

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_a_axis import load_signature, score_a_axis  # noqa: E402


class TestScorer(unittest.TestCase):
    def test_signature_counts(self):
        up, dn = load_signature(os.path.join(HERE, "panorgan_core_shell.csv"))
        self.assertEqual((len(up), len(dn)), (363, 227))

    def test_example_matches_expected(self):
        up, dn = load_signature(os.path.join(HERE, "panorgan_core_shell.csv"))
        df = pd.read_csv(os.path.join(HERE, "example_input.csv"), index_col=0)
        s, n_up, n_dn = score_a_axis(df.to_numpy(), list(df.index), up, dn)
        exp = pd.read_csv(os.path.join(HERE, "example_scores.csv"))
        np.testing.assert_allclose(s, exp["a_score"].to_numpy(), rtol=1e-5)
        self.assertEqual((n_up, n_dn), (10, 10))


if __name__ == "__main__":
    unittest.main()
