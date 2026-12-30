"""增量 B 本地收尾：身份峰 per-type marker 匹配 + 漂移峰 A 轴方向富集（P2）。

内核（williamhlq/atac-gse328206-liver-1204b）只输出漂移峰全表与身份峰
DA 候选；TSS marker 匹配按预注册修订移到本地（全量 GENCODE vM1 GTF）。
口径：TSS ±25kb，marker 清单与内核 CT_MARKERS 冻结一致。
漂移 top500 开/关集合按内核相同 argsort 规则从 drift_peaks_all 重算，
保证与内核 drift_set 逐峰一致。
"""
import gzip
import os

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

DIR = r"D:\code\bioinformatics\repro"
KOUT = os.path.join(DIR, r"data\raw\GSE328206\kaggle_atac\out")
PEAKS = os.path.join(DIR, r"data\raw\GSE328206\kaggle_extract\out\archR_peaks.bed")
GTF = os.path.join(DIR, r"data\external\gencode_vM1.gtf.gz")
SIG = os.path.join(DIR, r"results\a_axis_signature_v3.csv")
OUT = os.path.join(DIR, r"results\liver_atac_marker_enrichment.csv")

TOP = 500          # 与内核 TOP_DRIFT 一致
TSS_WIN = 25_000   # 与内核/预注册一致

# 与内核 kernel.py 冻结一致；键 = archR_metadata.csv 实测 cell_type 标签
# （2026-12-04 value_counts：Kupffer 01/02、T/ILC cells、non-resident
#   myeloid、mesenchymal、cholangiocyte 01/02 等）
CT_MARKERS = {
    "hepatocyte": ["Alb", "Ttr", "Apoa1", "Apoa2", "Cyp2e1", "Cyp1a2",
                   "Hamp", "Serpina1a"],
    "endothelial": ["Cldn5", "Cdh5", "Kdr", "Pecam1", "Stab1"],
    "Kupffer 01": ["Clec4f", "Vsig4", "Mrc1", "Lyz2", "Cd68", "Marco"],
    "Kupffer 02": ["Clec4f", "Vsig4", "Mrc1", "Lyz2", "Cd68", "Marco"],
    "mesenchymal": ["Col1a1", "Dcn", "Pdgfra", "Rgs5"],
    "T/ILC cells": ["Cd3d", "Cd3e", "Lck", "Trbc1", "Nkg7", "Gzma",
                    "Klrb1c"],
    "non-resident myeloid": ["Ly6c2", "Ccr2", "S100a8", "S100a9",
                             "Itgax", "Flt3", "H2-Ab1"],
    "B cells": ["Cd79a", "Ms4a1", "Bank1"],
    "cholangiocyte 01": ["Krt19", "Krt7", "Sox9", "Spp1"],
    "cholangiocyte 02": ["Krt19", "Krt7", "Sox9", "Spp1"],
}


def load_tss_genes():
    """GENCODE vM1 蛋白编码 transcript TSS：chrom -> (sorted tss, gene 名)。"""
    tss = {}
    for ln in gzip.open(GTF, "rt"):
        if ln.startswith("#"):
            continue
        p = ln.split("\t")
        if p[2] == "transcript" and 'gene_type "protein_coding"' in ln:
            t = int(p[3]) - 1 if p[6] == "+" else int(p[4])
            g = ln.split('gene_name "')[1].split('"')[0]
            tss.setdefault(p[0], ([], []))
            tss[p[0]][0].append(t)
            tss[p[0]][1].append(g)
    out = {}
    for ch, (t, g) in tss.items():
        order = np.argsort(np.asarray(t))
        out[ch] = (np.asarray(t)[order], np.asarray(g)[order])
    return out


def nearest_gene(tssg, chrom, start):
    """TSS ±25kb 内最近基因（同内核 searchsorted 口径）；无则 None。"""
    arr, genes = tssg.get(chrom, (None, None))
    if arr is None or len(arr) == 0:
        return None
    k = np.searchsorted(arr, start)
    lo = max(0, k - 1)
    seg_t, seg_g = arr[lo:k + 1], genes[lo:k + 1]
    if not len(seg_t):
        return None
    d = np.abs(seg_t - start)
    j = int(np.argmin(d))
    return seg_g[j] if d[j] <= TSS_WIN else None


def main():
    peaks = pd.read_csv(PEAKS, sep="\t", header=None,
                        names=["chrom", "start", "end"])
    print(f"peaks: {len(peaks)}", flush=True)

    drift = pd.read_csv(os.path.join(KOUT, "drift_peaks_all.csv.gz"))
    pk = drift["peak_idx"].to_numpy()
    rho = drift["rho"].to_numpy()
    print(f"漂移表峰: {len(pk)}", flush=True)

    # 重算内核 top500 开/关集合（同口径）
    open_idx = pk[np.argsort(-rho)[:TOP]]
    close_idx = pk[np.argsort(rho)[:TOP]]
    print(f"open {len(open_idx)}, close {len(close_idx)}", flush=True)

    tssg = load_tss_genes()
    print(f"TSS chroms: {len(tssg)}", flush=True)

    # —— P2：漂移峰近邻基因 vs A 轴 top500 up/dn ——
    sig = pd.read_csv(SIG, index_col=0)["rho_resid_age"]
    up_set = set(sig.sort_values(ascending=False).head(500).index)
    dn_set = set(sig.sort_values().head(500).index)
    print(f"A 轴签名: up {len(up_set)}, dn {len(dn_set)}", flush=True)

    # 背景 = 漂移表全部检出峰的近邻基因（缓存映射）
    starts = peaks["start"].to_numpy()
    chroms = peaks["chrom"].to_numpy()
    cache = {}
    def gene_of(i):
        i = int(i)
        if i not in cache:
            cache[i] = nearest_gene(tssg, chroms[i], starts[i])
        return cache[i]

    rows = []
    for tag, idx in (("open", open_idx), ("close", close_idx)):
        genes = [g for g in (gene_of(i) for i in idx) if g]
        bg_genes = [g for g in (gene_of(i) for i in pk) if g]
        for side, gset in (("up", up_set), ("dn", dn_set)):
            hit = sum(g in gset for g in genes)
            bg_hit = sum(g in gset for g in bg_genes)
            tab = [[hit, len(genes) - hit],
                   [bg_hit, len(bg_genes) - bg_hit]]
            orr, p = fisher_exact(tab, alternative="two-sided")
            rows.append({"peaks": tag, "axis_side": side,
                         "n_peaks_with_gene": len(genes),
                         "hits": hit, "bg_hits": bg_hit,
                         "bg_n": len(bg_genes),
                         "odds_ratio": float(orr), "fisher_p": float(p)})
            print(f"{tag}×{side}: {hit}/{len(genes)} vs bg {bg_hit}/"
                  f"{len(bg_genes)} OR={orr:.2f} p={p:.2e}", flush=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"写出 {OUT}", flush=True)

    # —— 身份峰 per-type marker 匹配（预注册条目 4）——
    ident = pd.read_csv(os.path.join(KOUT, "identity_peaks.csv"))
    mrows = []
    if len(ident):
        for ct, sub in ident.groupby("cell_type"):
            marks = set(CT_MARKERS.get(ct, []))
            gs = [gene_of(i) for i in sub["peak_idx"]]
            hit = sum(g in marks for g in gs if g)
            mrows.append({"cell_type": ct, "n_peaks": len(sub),
                          "marker_hit": hit,
                          "frac": hit / max(len(sub), 1)})
            print(f"marker {ct}: {hit}/{len(sub)}", flush=True)
        mdf = pd.DataFrame(mrows)
        mdf.to_csv(OUT.replace(".csv", "_by_ct.csv"), index=False)
        print(f"总命中 {mdf['marker_hit'].sum()}/{mdf['n_peaks'].sum()}",
              flush=True)


if __name__ == "__main__":
    main()
