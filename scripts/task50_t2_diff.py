# -*- coding: utf-8 -*-
"""T2 对照：独立重算 (task50_gtex_recompute.csv) vs 冻结 (gtex_tissue_rhos.csv)。"""
import csv
import os

DIR = r"D:\code\bioinformatics\repro"
ref = {r["smtsd"]: r for r in csv.DictReader(
    open(os.path.join(DIR, "results", "gtex_tissue_rhos.csv"),
         encoding="utf-8-sig"))}
t2 = {r["smtsd"]: r for r in csv.DictReader(
    open(os.path.join(DIR, "results", "task50_gtex_recompute.csv"),
         encoding="utf-8-sig"))}
print("ref units:", len(ref), "t2 units:", len(t2))
extra = set(t2) - set(ref)
missing = set(ref) - set(t2)
if extra:
    print("EXTRA in T2:", sorted(extra))
if missing:
    print("MISSING in T2:", sorted(missing))

bad = 0
for u, r in sorted(ref.items()):
    if u not in t2:
        continue
    t = t2[u]
    dr = abs(float(r["rho"]) - float(t["rho"]))
    dp = abs(float(r["p"]) - float(t["p"]))
    dq = abs(float(r["q"]) - float(t["q"]))
    dn = abs(int(r["n"]) - int(t["n"]))
    ok = dr < 1e-9 and dp < 1e-9 and dq < 1e-9 and dn == 0
    if not ok:
        bad += 1
        print(f"  FAIL {u}: n {r['n']}vs{t['n']} d_rho={dr:.2e} "
              f"d_p={dp:.2e} d_q={dq:.2e}")
n_pos_r = sum(r["sig_pos"] == "True" for r in ref.values())
n_pos_t = sum(float(t["rho"]) > 0 and float(t["q"]) < 0.05
              for t in t2.values() if t["smtsd"] in ref)
print(f"\nT2: {len(set(ref)&set(t2))} matched units, FAIL={bad}; "
      f"sig_pos frozen={n_pos_r} recomputed={n_pos_t}")
