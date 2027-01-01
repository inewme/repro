"""Machine audit of plotting-script literals for stale/forbidden strings.

Checks the five main-figure plotting scripts for:
  - root-shaped symbol
  - "A-axis reset"
  - "MHC-II B2M" / "B2M"
  - literal p=<number> smaller than 1e-16
Writes results/figure_string_audit.txt and exits 1 on any hit.
"""
from __future__ import annotations
import os, re

BASE = r"D:\code\bioinformatics\repro"
SCRIPTS = [
    "scripts/28_main_fig1_decoupling.py",
    "scripts/29_main_fig2_sm_anchor.py",
    "scripts/33_main_fig6_human_validation.py",
    "scripts/70_main_fig_restructure.py",
    "scripts/106_stemcells_fig3.py",
]
BANNED_SUB = ["\u221a", "A-axis reset", "MHC-II B2M", "B2M"]
PAT_P = re.compile(r"p\s*=\s*([0-9]+(?:\.[0-9]+)?(?:e|E)[-+]?[0-9]+)")
lines = []
hits = 0
for rel in SCRIPTS:
    p = os.path.join(BASE, rel)
    txt = open(p, encoding="utf8").read()
    file_hits = []
    for s in BANNED_SUB:
        if s in txt:
            file_hits.append(f"substring:{s!r}")
    for m in PAT_P.finditer(txt):
        try:
            val = float(m.group(1))
        except ValueError:
            continue
        if val < 1e-16:
            file_hits.append(f"p_literal:{m.group(0)}")
    if file_hits:
        hits += len(file_hits)
        lines.append(f"[FAIL] {rel}: " + "; ".join(file_hits))
    else:
        lines.append(f"[PASS] {rel}: no banned literals")
lines.append(f"TOTAL_HITS={hits}")
out = os.path.join(BASE, "results", "figure_string_audit.txt")
open(out, "w", encoding="utf8").write("\n".join(lines) + "\n")
print("\n".join(lines))
raise SystemExit(1 if hits else 0)
