"""生成 task37-young-pancreas-v4：条码双侧归一化（末16位核心）匹配。
v3 诊断显示 counts 条码含样本前缀（X_i4F_37_...），i4F metadata
Cell_ID 前缀不一致 → exact 0.297。冻结口径不变（机械性）。
"""
import json
import os

DIR = r"D:\code\bioinformatics\repro"
v3 = open(rf"{DIR}\kaggle_kernel\task37_young_pancreas_v3\task37_young_pancreas_v3.py",
          encoding="utf-8").read()

OLD = '''    s, f, name = best_series()
    print(f"  exact best: {name} frac={f:.3f}", flush=True)
    strat = [(s, f, "exact")]
    s2 = s.str.strip().str.replace(r"[-_][-\\w]*$", "", regex=True)
    strat.append((s2, s2.isin(bc).mean(), "strip_suffix"))
    s3 = s.str.strip().str.slice(0, 16)
    strat.append((s3, s3.isin(bc).mean(), "first16"))
    s4 = s.str.strip().str.upper()
    strat.append((s4, s4.isin(bc).mean(), "upper"))
    s5 = s3.str.upper()
    strat.append((s5, s5.isin(bc).mean(), "first16upper"))
    ss, ff, sname = max(strat, key=lambda t: t[1])
    print(f"  chosen: {sname} frac={ff:.3f}", flush=True)
    if ff < 0.8:
        print("  bc:", bc[:2].tolist(), "meta:", s[:2].tolist(), flush=True)
        print("WARN: 条码匹配失败", flush=True)
        return df
    df.index = ss.values
    return df'''

NEW = '''    s, f, name = best_series()
    print(f"  exact best: {name} frac={f:.3f}", flush=True)
    # 双侧归一化：counts 条码含样本前缀（如 X_i4F_37_AAAC...），
    # metadata Cell_ID 前缀可能不同 → 取末16位条码核心比较
    b16 = pd.Index([x[-16:] for x in bc])
    strat = [(s, f, "exact")]
    s16 = s.str.strip().str.slice(-16)
    strat.append((s16, s16.isin(b16).mean(), "last16"))
    s4 = s.str.strip().str.upper()
    strat.append((s4, s4.isin(bc).mean(), "upper"))
    ss, ff, sname = max(strat, key=lambda t: t[1])
    print(f"  chosen: {sname} frac={ff:.3f}", flush=True)
    if ff < 0.8:
        print("  bc:", bc[:2].tolist(), "meta:", s[:2].tolist(), flush=True)
        print("WARN: 条码匹配失败", flush=True)
        return df
    if sname == "last16":
        df.index = [str(x)[-16:] for x in ss.values]
    else:
        df.index = ss.values
    return df'''

assert OLD in v3, "strategy block not found"
v3 = v3.replace(OLD, NEW)

PKG = rf"{DIR}\kaggle_kernel\task37_young_pancreas_v4"
os.makedirs(PKG, exist_ok=True)
with open(rf"{PKG}\task37_young_pancreas_v4.py", "w", encoding="utf-8") as f:
    f.write(v3)
meta = {"id": "williamhlq/task37-young-pancreas-v4",
        "title": "task37-young-pancreas-v4",
        "code_file": "task37_young_pancreas_v4.py", "language": "python",
        "kernel_type": "script", "is_private": "true",
        "enable_gpu": "false", "enable_internet": "true",
        "dataset_sources": [], "competition_sources": [],
        "kernel_sources": ["williamhlq/task37-young-pancreas"]}
with open(rf"{PKG}\kernel-metadata.json", "w") as f:
    json.dump(meta, f, indent=2)
print("package ready:", PKG)
