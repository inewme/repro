"""61b：补跑脚本 61 的核心/外壳分类与 sc-bulk core 对齐
（panorgan_sc_signatures.csv 已由 61 产出；61 后半段因等待 60 的
panorgan_core_shell.csv 失败）。"""
from __future__ import annotations

import pandas as pd
from scipy.stats import fisher_exact

DIR = r"D:\code\bioinformatics\repro"
RES = rf"{DIR}\results"
N_TOP = 300
CORE_K = 3

sig = pd.read_csv(rf"{RES}\panorgan_sc_signatures.csv")
organ_top = {}
for organ, grp in sig.groupby("organ"):
    organ_top[organ] = {
        "up": list(grp[grp["direction"] == "up"]["gene"]),
        "dn": list(grp[grp["direction"] == "dn"]["gene"]),
    }
    print(organ, "up", len(organ_top[organ]["up"]), "dn", len(organ_top[organ]["dn"]))

genes = sorted({g for s in organ_top.values() for g in s["up"] + s["dn"]})
rows = []
for g in genes:
    up_organs = [o for o, s in organ_top.items() if g in s["up"]]
    dn_organs = [o for o, s in organ_top.items() if g in s["dn"]]
    for direction, tops in (("up", up_organs), ("dn", dn_organs)):
        n_top = len(tops)
        if n_top == 0:
            continue
        opp = dn_organs if direction == "up" else up_organs
        if n_top >= CORE_K and not opp:
            status = "core"
        elif n_top == 1:
            status = "shell"
        elif n_top == 2:
            status = "intermediate"
        else:
            status = "other"
        rows.append({"gene": g, "direction": direction, "n_organs_top": n_top,
                     "organs_top": ";".join(sorted(tops)),
                     "organs_opposite_top": ";".join(sorted(opp)),
                     "status": status})
scdf = pd.DataFrame(rows)
scdf.to_csv(rf"{RES}\panorgan_sc_core_shell.csv", index=False)
for st in ("core", "shell"):
    for d in ("up", "dn"):
        n = int(((scdf["status"] == st) & (scdf["direction"] == d)).sum())
        print(f"sc {st}_{d}: {n}")
core_up = list(scdf[(scdf["status"] == "core") & (scdf["direction"] == "up")]["gene"])
core_dn = list(scdf[(scdf["status"] == "core") & (scdf["direction"] == "dn")]["gene"])
print("sc core_up:", core_up)
print("sc core_dn:", core_dn)

bdf = pd.read_csv(rf"{RES}\panorgan_core_shell.csv")
align = []
for direction in ("up", "dn"):
    sc_core = set(scdf[(scdf["status"] == "core")
                       & (scdf["direction"] == direction)]["gene"])
    b_core = set(bdf[(bdf["status"] == "core")
                     & (bdf["direction"] == direction)]["gene"])
    sc_any = set(scdf[(scdf["direction"] == direction)]["gene"])
    b_any = set(bdf[(bdf["direction"] == direction)]["gene"])
    bg = sc_any | b_any
    inter = sc_core & b_core
    table = [[len(inter), len(sc_core) - len(inter)],
             [len(b_core) - len(inter), len(bg) - len(sc_core | b_core)]]
    odds, p = fisher_exact(table)
    align.append({"direction": direction, "n_sc_core": len(sc_core),
                  "n_bulk_core": len(b_core), "overlap": len(inter),
                  "odds_ratio": round(float(odds), 3), "fisher_p": float(p),
                  "bg": len(bg), "genes": ";".join(sorted(inter))})
    print(align[-1])
pd.DataFrame(align).to_csv(rf"{RES}\panorgan_sc_bulk_core_alignment.csv",
                           index=False)
