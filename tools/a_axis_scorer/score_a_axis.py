#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Standalone scorer for the pan-organ aging-axis (A-axis) signature.

Convention (identical to the manuscript's pan-organ bulk core scorer):
  raw counts or TPM/CPM (genes x samples)
  -> log1p(CPM) where CPM = x / library_size * 1e6
  -> gene-wise z-score across samples (ddof=0)
  -> A_sig = mean(z_up) - mean(z_dn);  higher = older.

Two entry points:
  1) Python API:  score_a_axis(X, symbols, up_genes, dn_genes)
     (dependency-light: numpy only)
  2) CLI:         python score_a_axis.py --input expr.csv --output scores.csv
     (input CSV: genes x samples by default; use --samples-in-rows otherwise;
      pandas is required for the CLI)

Signature file: panorgan_core_shell.csv (columns gene, direction, status).
  direction: up (increases with age) / dn (decreases with age)
  status:    core (590 genes; default) / shell / intermediate / other
"""
from __future__ import annotations

import argparse
import sys

import numpy as np


def load_signature(path, statuses=("core",)):
    """Read panorgan_core_shell.csv -> (up_genes, dn_genes), uppercase symbols."""
    import pandas as pd

    df = pd.read_csv(path)
    if "status" in df.columns and statuses is not None:
        df = df[df["status"].isin(statuses)]
    up = set(df.loc[df["direction"] == "up", "gene"].astype(str).str.upper())
    dn = set(df.loc[df["direction"] == "dn", "gene"].astype(str).str.upper())
    return up, dn


def score_a_axis(X, symbols, up_genes, dn_genes):
    """Score samples against the A-axis signature.

    Parameters
    ----------
    X : array-like, shape (n_genes, n_samples)
        Raw counts or TPM/CPM expression (genes x samples).
    symbols : sequence of str, length n_genes
        Gene symbols (case-insensitive; matched after upper()).
    up_genes, dn_genes : sets of str (uppercase)
        Signature gene lists.

    Returns
    -------
    scores : ndarray, shape (n_samples,)
    n_up, n_dn : int
        Number of signature genes matched in ``symbols``.
    """
    X = np.asarray(X, dtype=float)
    if X.ndim != 2:
        raise ValueError("X must be 2-D (genes x samples)")
    syms = np.array([str(s).upper() for s in symbols])
    iu = np.array([i for i, s in enumerate(syms) if s in up_genes])
    idn = np.array([i for i, s in enumerate(syms) if s in dn_genes])
    if len(iu) == 0 or len(idn) == 0:
        raise ValueError("No signature genes matched the provided symbols")
    lib = X.sum(axis=0)
    lib[lib == 0] = 1.0
    L = np.log1p(X / lib * 1e6)
    mu = L.mean(axis=1, keepdims=True)
    sd = L.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (L - mu) / sd
    scores = Z[iu].mean(axis=0) - Z[idn].mean(axis=0)
    return scores, int(len(iu)), int(len(idn))


def _cli(argv=None):
    ap = argparse.ArgumentParser(
        description="Score samples against the pan-organ A-axis signature.")
    ap.add_argument("--input", required=True,
                    help="CSV expression matrix: genes x samples (default) "
                         "or samples x genes with --samples-in-rows. "
                         "First column = gene/sample names.")
    ap.add_argument("--signature", default="panorgan_core_shell.csv",
                    help="signature CSV (gene, direction, status)")
    ap.add_argument("--status", default="core",
                    help="comma-separated status filter; 'all' disables "
                         "filtering (default: core)")
    ap.add_argument("--samples-in-rows", action="store_true",
                    help="input matrix is samples x genes instead of genes x samples")
    ap.add_argument("--output", default="a_axis_scores.csv",
                    help="output CSV (sample, a_score, n_up, n_dn)")
    args = ap.parse_args(argv)

    import pandas as pd

    statuses = None if args.status.lower() == "all" else tuple(
        s.strip() for s in args.status.split(",") if s.strip())
    up, dn = load_signature(args.signature, statuses=statuses)

    df = pd.read_csv(args.input, index_col=0)
    if args.samples_in_rows:
        df = df.T
    X = df.to_numpy(dtype=float)
    scores, n_up, n_dn = score_a_axis(X, df.index.astype(str).tolist(), up, dn)
    out = pd.DataFrame({"sample": df.columns.astype(str),
                        "a_score": scores,
                        "n_up": n_up,
                        "n_dn": n_dn})
    out.to_csv(args.output, index=False)
    print(f"scored {len(out)} samples; matched {n_up} up / {n_dn} dn signature genes")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(_cli())
