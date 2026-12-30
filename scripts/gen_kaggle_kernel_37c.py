"""生成 task37-young-pancreas-v3：在 v2 基础上把条码匹配改为
多策略鲁棒版（exact / strip -1 / 前16字符 / 大写），并打印诊断。
冻结口径不变（机械性 schema 适配）。
"""
import json
import os

DIR = r"D:\code\bioinformatics\repro"
v2 = open(rf"{DIR}\kaggle_kernel\task37_young_pancreas_v2\task37_young_pancreas_v2.py",
          encoding="utf-8").read()

OLD_READMETA = '''def read_meta(path, barcodes):
    df = pd.read_csv(path, sep="\\t")
    print("meta cols:", df.columns.tolist(), flush=True)
    if df.index.astype(str).str.strip().isin(barcodes).mean() > 0.9:
        df.index = df.index.astype(str).str.strip()
        return df
    for c in df.columns:
        s = df[c].astype(str).str.strip()
        if s.isin(barcodes).mean() > 0.9:
            df.index = s.values
            return df
    print("WARN: 未找到条码列", flush=True)
    return df'''

NEW_READMETA = '''def read_meta(path, barcodes):
    df = pd.read_csv(path, sep="\\t")
    print("meta cols:", df.columns.tolist(), flush=True)
    bc = pd.Index([str(x) for x in barcodes])
    print("  bc sample:", bc[:3].tolist(), flush=True)

    def best_series():
        cands = [("index", df.index.astype(str))]
        for c in df.columns:
            cands.append((c, df[c].astype(str)))
        best, bf, bname = None, -1, None
        for name, s in cands:
            f = s.str.strip().isin(bc).mean()
            if f > bf:
                best, bf, bname = s, f, name
        return best, bf, bname

    s, f, name = best_series()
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

assert OLD_READMETA in v2, "read_meta block not found"
v2 = v2.replace(OLD_READMETA, NEW_READMETA)

PKG = rf"{DIR}\kaggle_kernel\task37_young_pancreas_v3"
os.makedirs(PKG, exist_ok=True)
with open(rf"{PKG}\task37_young_pancreas_v3.py", "w", encoding="utf-8") as f:
    f.write(v2)
meta = {"id": "williamhlq/task37-young-pancreas-v3",
        "title": "task37-young-pancreas-v3",
        "code_file": "task37_young_pancreas_v3.py", "language": "python",
        "kernel_type": "script", "is_private": "true",
        "enable_gpu": "false", "enable_internet": "true",
        "dataset_sources": [], "competition_sources": [],
        "kernel_sources": ["williamhlq/task37-young-pancreas"]}
with open(rf"{PKG}\kernel-metadata.json", "w") as f:
    json.dump(meta, f, indent=2)
print("package ready:", PKG)
