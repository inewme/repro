"""模块 3b：ATAC 漂移峰 motif 富集 + Perturb-seq TF 交叉（任务 D）。

问题：衰老漂移关闭峰（closing, rho<=-0.11, 500 个）相对冻结身份峰
（identity, 533 个）富集哪些 TF motif？富集 TF 与 Perturb-seq 框架判定
（safe / identity_break / no_reset, 371 TF）能否对上叙事？

流程：
  1. 峰序列取自 Ensembl REST（mouse = GRCm38，与 mm10 同坐标），±100bp
  2. JASPAR2024 vertebrates NR PFM（879）扫描：log-odds 归一化分
     （hit = best log-odds >= 0.80 x max possible，双链），向量化滑窗
  3. Fisher exact 每 motif（closing vs identity），BH-FDR
  4. 富集 TF（FDR<0.05）与 perturbseq_tf_framework_stats.csv 的 TF 名
     大小写不敏感对齐，输出交叉表

输出: results/atac_motif_enrichment_closing.csv
      results/atac_motif_tf_crossref.csv
      figures/fig_atac_motif.png
"""
from __future__ import annotations

import json
import os
import re
import time
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
FIG = rf"{DIR}\figures"
EXT = rf"{DIR}\data\external"
JASPAR = rf"{EXT}\jaspar2024_vert_nr.zip"
EXT_FLANK = 100
SCORE_THRESH = 0.80
ALPHA = 0.05
CACHE = rf"{EXT}\peak_seqs.json"

BASES = {0: "A", 1: "C", 2: "G", 3: "T"}


def fetch_all_sequences(keys):
    """Persistent-connection sequential fetch; incremental cache."""
    import http.client
    cache = {}
    if os.path.exists(CACHE):
        cache = json.load(open(CACHE))
    todo = [k for k in keys if k not in cache]
    print(f"seq cache: {len(cache)}, to fetch: {len(todo)}", flush=True)
    if todo:
        conn = None
        n_new = 0
        for i, key in enumerate(todo):
            chrom, start, end = key.split(":")
            url = (f"/sequence/region/mouse/{chrom.lstrip('chr')}:"
                   f"{start}:{end}:1?content-type=text/plain")
            for attempt in range(5):
                try:
                    if conn is None:
                        conn = http.client.HTTPSConnection(
                            "rest.ensembl.org", timeout=30)
                    conn.request("GET", url, headers={
                        "User-Agent": "snc-repro/1.0"})
                    r = conn.getresponse()
                    body = r.read().decode().strip()
                    if r.status != 200:
                        raise RuntimeError(f"HTTP {r.status}")
                    cache[key] = body
                    n_new += 1
                    break
                except Exception:
                    try:
                        conn.close()
                    except Exception:
                        pass
                    conn = None
                    time.sleep(1 + attempt)
            else:
                cache[key] = ""
            if (i + 1) % 100 == 0:
                json.dump(cache, open(CACHE, "w"))
                print(f"  fetched {i + 1}/{len(todo)} "
                      f"(empty: {sum(1 for v in cache.values() if not v)})",
                      flush=True)
        json.dump(cache, open(CACHE, "w"))
    return cache


def load_pwams(zip_path):
    pfms = {}
    with zipfile.ZipFile(zip_path) as z:
        for n in z.namelist():
            if not n.endswith(".jaspar"):
                continue
            txt = z.read(n).decode()
            head = txt.splitlines()[0]
            m = re.match(r">\s*(\S+)\s+(\S+)", head)
            if not m:
                continue
            mid, tname = m.group(1), m.group(2)
            rows = []
            for line in txt.splitlines()[1:]:
                p = line.strip()
                if p.startswith(">"):
                    break
                rows.append([float(x) for x in
                             re.split(r"[\s\[\]\t]+", p)[1:] if x])
            if len(rows) == 4:
                pfms[mid] = (tname, np.array(rows, dtype=np.float32))
    return pfms


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))


def seq_to_idx(seq):
    return np.array([{"A": 0, "C": 1, "G": 2, "T": 3, "N": 4}[c]
                     for c in seq], dtype=np.int8)


def norm_pfm(pfm):
    tot = pfm.sum(axis=0, keepdims=True)
    tot[tot == 0] = 1
    return pfm / tot


def logodds(pfm):
    with np.errstate(divide="ignore"):
        lo = np.log2(pfm / 0.25)
    return np.where(np.isfinite(lo), lo, -20.0).astype(np.float32)


def max_score(pfm):
    return float(np.log2(np.maximum(pfm.max(axis=0), 0.25) / 0.25).sum())


def count_hits(win, lo, thresh):
    """win: (n, L) sliding-window view; 1 if ANY window hits, else 0."""
    flat = lo.reshape(-1)                                    # index b*L + j
    win16 = win.astype(np.int16)
    gain = flat[np.clip(win16, 0, 3) * lo.shape[1] + np.arange(lo.shape[1])]
    valid = (win16 < 4).all(axis=1)
    scores = gain.sum(axis=1)
    return int((valid & (scores >= thresh)).any())


def main():
    pfms = load_pwams(JASPAR)
    print(f"PFMs loaded: {len(pfms)}")

    drift = pd.read_csv(rf"{RES}\atac_age_drift_peaks.csv")
    ident = pd.read_csv(rf"{RES}\atac_identity_peaks.csv")
    closing = drift[drift["rho_resid_age"] <= -0.11]
    pk = ident["peak"].str.split(":|-", expand=True)
    ident = ident.assign(chrom=pk[0], start=pk[1].astype(int),
                         end=pk[2].astype(int))
    print(f"closing {len(closing)}, identity {len(ident)}")

    def fetch(df):
        keys = [f"{r['chrom']}:{r['start']}:{r['end']}"
                for _, r in df.iterrows()]
        cache = fetch_all_sequences(keys)
        return [cache[k] for k in keys]

    seq_close = fetch(closing)
    seq_ident = fetch(ident.drop_duplicates("peak"))
    print(f"sequences: closing {sum(bool(s) for s in seq_close)}/"
          f"{len(seq_close)}, identity {sum(bool(s) for s in seq_ident)}/"
          f"{len(seq_ident)}", flush=True)

    rows = []
    from numpy.lib.stride_tricks import sliding_window_view
    close_idx = [seq_to_idx(s) for s in seq_close if s]
    ident_idx = [seq_to_idx(s) for s in seq_ident if s]
    n_c, n_i = len(close_idx), len(ident_idx)
    lengths = sorted({pfm.shape[1] for _, pfm in pfms.values()})
    win_close = {L: [sliding_window_view(si, L) for si in close_idx
                     if len(si) >= L] for L in lengths}
    win_ident = {L: [sliding_window_view(si, L) for si in ident_idx
                     if len(si) >= L] for L in lengths}
    # 每序列是否含 N 窗口与长度不足的对应关系：跳过的序列恒为 0
    print("scanning motifs ...", flush=True)
    motif_ids, tf_names = [], []
    Hc = np.zeros((n_c, len(pfms)), dtype=bool)
    Hi = np.zeros((n_i, len(pfms)), dtype=bool)
    for k, (mid, (tname, pfm)) in enumerate(pfms.items()):
        pfm_n = norm_pfm(pfm)
        mx = max_score(pfm_n)
        if mx <= 0:
            continue
        thr = mx * SCORE_THRESH
        lo = logodds(pfm_n)
        lo_rc = logodds(pfm_n[::-1, ::-1])
        L = pfm_n.shape[1]
        wc = win_close[L]
        wi = win_ident[L]
        for j, w in enumerate(wc):
            if count_hits(w, lo, thr) + count_hits(w, lo_rc, thr) > 0:
                Hc[j, k] = True
        for j, w in enumerate(wi):
            if count_hits(w, lo, thr) + count_hits(w, lo_rc, thr) > 0:
                Hi[j, k] = True
        motif_ids.append(mid)
        tf_names.append(tname)
        if k % 100 == 0:
            print(f"  {k}/{len(pfms)}", flush=True)
    np.savez_compressed(rf"{EXT}\motif_hit_matrix.npz",
                        Hc=Hc, Hi=Hi, motif_ids=np.array(motif_ids),
                        tf_names=np.array(tf_names))
    print(f"hit matrix saved: {Hc.shape}, {Hi.shape}", flush=True)

    rows = []
    from scipy.stats import fisher_exact
    for k, mid in enumerate(motif_ids):
        n_hit_c = int(Hc[:, k].sum())
        n_hit_i = int(Hi[:, k].sum())
        nc, ni = n_c, n_i
        table = [[n_hit_c, nc - n_hit_c], [n_hit_i, ni - n_hit_i]]
        odds, p = fisher_exact(table)
        rows.append({"motif_id": mid, "tf_name": tf_names[k],
                     "n_hit_closing": n_hit_c, "n_closing": nc,
                     "n_hit_identity": n_hit_i, "n_identity": ni,
                     "frac_closing": round(n_hit_c / nc, 4),
                     "frac_identity": round(n_hit_i / ni, 4),
                     "odds_ratio": round(float(odds), 4), "p_fisher": p})

    res = pd.DataFrame(rows)
    p = res["p_fisher"].to_numpy()
    order = np.argsort(p)
    q = np.minimum.accumulate((p[order] * len(p)
                               / np.arange(1, len(p) + 1))[::-1])[::-1]
    q_full = np.empty(len(p))
    q_full[order] = np.clip(q, 0, 1)
    res["q_bh"] = q_full
    res["enriched_in"] = np.where(res["frac_closing"] > res["frac_identity"],
                                  "closing", "identity")
    res = res.sort_values("p_fisher")
    res.to_csv(rf"{RES}\atac_motif_enrichment_closing.csv", index=False)
    sig = res[res["q_bh"] < ALPHA]
    print(f"motifs with q<0.05: {len(sig)}; closing-enriched: "
          f"{(sig['enriched_in'] == 'closing').sum()}")
    print(sig.head(25).to_string(index=False))

    # ---- 家族级聚合（降低多重校正负担）----
    FAMILY_RULES = [
        ("AP-1", r"^(JUN|FOS|BATF|ATF[237]|BACH|MAF[NBK]?|NRL|BATF)"),
        ("ETS", r"^(ETS[12]|ELF[1-5]|ELK[134]|ERG|ETV|FEV|SPIB|SPI1|FLI1)"),
        ("bHLH", r"(MYOD|MYF[56]|NEURO|ASCL|OLIG|TCF[34]|HAND|MXI|USF|TFE3|MITF|MYCN|MYC|MAX|BHLH|MLX|TWIST)"),
        ("Homeobox/TALE", r"(HOX|PBX|MEIS|PAX|DLX|EMX|LHX|NKX|ONECUT|CRX|VSX|ARX|OTX|GBX|BARX|MSX|ISL|PHOX|PITX|ALX|ZEB|PKNOX|TGIF)"),
        ("Forkhead", r"^FOX"),
        ("GATA", r"^GATA"),
        ("SOX", r"^SOX"),
        ("Nuclear receptor", r"(RXR|PPAR|HNF4|ESR|THRB|VDR|RARA|RORA|NR[0-9]|REV-ERB|EAR|COUP|LXR|FXR|ANDR|GLUC|PROG)"),
        ("C2H2/ZFP", r"(KLF|ZFP|ZNF|SP[1-8]|EGR[1-4]|MAZ|CTCF|PRDM|BCL11|IKZF|YY1|GLI|SNAIL|SCX|WT1|HIC|GFI1|RREB|ZIC|FEZF|SNAI)"),
        ("NF-Y/CCAAT", r"(NFY|NF-Y|CAAT)"),
        ("SMAD", r"^SMAD"),
        ("MADS/MEF2", r"(MEF2|SRF|TEAD)"),
        ("T-box", r"(^TBX|^BRACHYURY|^T$)"),
        ("Nrf/bZIP", r"(NFE2|NRF[12]|MAFF|GABPA|XBP1|CREB|CREM|ATF1|JDP2)"),
        ("Interferon/IRF", r"(IRF[1-9]|ISGF|STAT[1-6])"),
        ("Heat-shock/other", r"(HSF|NF-?kB|RELA|RELB|NFKB|REL[AB])"),
    ]

    def tf_family(name):
        for fam, pat in FAMILY_RULES:
            if re.search(pat, name, re.I):
                return fam
        return "Other"

    fam_map = pd.DataFrame({"tf_name": tf_names})
    fam_map["family"] = [tf_family(n) for n in tf_names]
    fam_rows = []
    for fam, grp in fam_map.groupby("family"):
        idx = grp.index.to_numpy()
        hc = Hc[:, idx].any(axis=1)
        hi = Hi[:, idx].any(axis=1)
        table = [[int(hc.sum()), n_c - int(hc.sum())],
                 [int(hi.sum()), n_i - int(hi.sum())]]
        odds, p = fisher_exact(table)
        fam_rows.append({"family": fam, "n_motifs": len(idx),
                         "tfs": ",".join(sorted(grp["tf_name"]))[:200],
                         "n_hit_closing": int(hc.sum()),
                         "n_closing": n_c, "n_hit_identity": int(hi.sum()),
                         "n_identity": n_i,
                         "frac_closing": round(float(hc.mean()), 4),
                         "frac_identity": round(float(hi.mean()), 4),
                         "odds_ratio": round(float(odds), 4), "p_fisher": p})
    famdf = pd.DataFrame(fam_rows)
    p = famdf["p_fisher"].to_numpy()
    order = np.argsort(p)
    q = np.minimum.accumulate((p[order] * len(p)
                               / np.arange(1, len(p) + 1))[::-1])[::-1]
    q_full = np.empty(len(p))
    q_full[order] = np.clip(q, 0, 1)
    famdf["q_bh"] = q_full
    famdf["enriched_in"] = np.where(famdf["frac_closing"]
                                    > famdf["frac_identity"],
                                    "closing", "identity")
    famdf = famdf.sort_values("p_fisher")
    famdf.to_csv(rf"{RES}\atac_motif_family_enrichment.csv", index=False)
    print("\n--- family-level enrichment ---", flush=True)
    print(famdf[["family", "n_motifs", "frac_closing", "frac_identity",
                 "odds_ratio", "p_fisher", "q_bh", "enriched_in"]].to_string(
                     index=False))

    # 家族级 Perturb-seq 交叉
    ps = pd.read_csv(rf"{RES}\perturbseq_tf_framework_stats.csv")
    call_by_tf = ps.groupby(ps["tf"].str.upper())["safety_call_fdr"].agg(
        lambda s: ",".join(sorted(set(s))))
    ps_tfs = set(call_by_tf.index)
    cross_rows = []
    for _, r in famdf.iterrows():
        members = r["tfs"].split(",")
        hits = [m for m in members if m.upper() in ps_tfs]
        if hits:
            cross_rows.append({
                "family": r["family"], "enriched_in": r["enriched_in"],
                "q_bh": r["q_bh"], "odds_ratio": r["odds_ratio"],
                "perturbseq_tfs": ",".join(hits),
                "perturbseq_calls": ";".join(
                    f"{t}:{call_by_tf[t.upper()]}" for t in hits)})
    cross_df = pd.DataFrame(cross_rows)
    cross_df.to_csv(rf"{RES}\atac_motif_tf_crossref.csv", index=False)
    print("\n--- families x Perturb-seq TFs ---")
    print(cross_df.to_string(index=False))

    # 图：家族级富集 + Perturb-seq 交叉标注
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    ax = axes[0]
    top_f = famdf[famdf["enriched_in"] == "closing"].head(15).iloc[::-1]
    ax.barh(top_f["family"],
            np.log2(top_f["odds_ratio"].clip(lower=0.05)), color="#c0392b")
    for i, (_, r) in enumerate(top_f.iterrows()):
        ax.text(0.05, i, f"q={r['q_bh']:.3f}" if r["q_bh"] < 0.1 else
                f"p={r['p_fisher']:.3f}", fontsize=6.5, va="center")
    ax.axvline(0, c="k", lw=0.8)
    ax.set_xlabel("log2 odds ratio (closing vs identity peaks)")
    ax.tick_params(axis="y", labelsize=7)
    ax.set_title("Closing-peak TF families (JASPAR 2024)")

    ax = axes[1]
    cc = famdf[famdf["enriched_in"] == "closing"].head(12).iloc[::-1]
    ax.barh(cc["family"], np.log2(cc["odds_ratio"].clip(lower=0.05)),
            color="#3b7bb8")
    labs = []
    for fam in cc["family"]:
        row = cross_df[cross_df["family"] == fam] if len(cross_df) else None
        labs.append(row["perturbseq_tfs"].iloc[0] if row is not None
                    and len(row) else "")
    for i, lab in enumerate(labs):
        if lab:
            ax.text(0.05, i, lab, fontsize=6.5, va="center", fontweight="bold")
    ax.axvline(0, c="k", lw=0.8)
    ax.set_xlabel("log2 odds ratio (labels = Perturb-seq TF members)")
    ax.tick_params(axis="y", labelsize=7)
    ax.set_title("Family enrichment x Perturb-seq overlap")
    fig.tight_layout()
    fig.savefig(rf"{FIG}\fig_atac_motif.png", dpi=200)
    print("figure saved")


if __name__ == "__main__":
    main()
