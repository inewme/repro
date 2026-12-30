# -*- coding: utf-8 -*-
"""panorgan bulk core A 轴打分（独立实现，无框架依赖）。

输入：X (基因 x 样本 numpy float)，symbols (长度=基因数 list[str])，
up_genes / dn_genes（本数据集 gene list，直接传入）。
口径（与论文一致）：log1p(TPM 或 CPM) -> 矩阵内逐基因 z ->
A_sig = mean(z_up) - mean(z_dn)。A_sig 高 = 年老。
"""
import numpy as np


def score_a_axis(X, symbols, up_genes, dn_genes):
    symbols = np.array([str(s).upper() for s in symbols])
    iu = np.array([i for i, s in enumerate(symbols) if s in up_genes])
    idn = np.array([i for i, s in enumerate(symbols) if s in dn_genes])
    lib = X.sum(axis=0)
    lib[lib == 0] = 1
    L = np.log1p(X / lib * 1e6)
    mu = L.mean(axis=1, keepdims=True)
    sd = L.std(axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    Z = (L - mu) / sd
    return Z[iu].mean(axis=0) - Z[idn].mean(axis=0), len(iu), len(idn)
