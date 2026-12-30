"""task44：GTEx V8 审计 v2（AGE 在 SubjectPhenotypes，按供体映射）。"""
import gzip
import urllib.request

BASE = "https://storage.googleapis.com/adult-gtex"
ANNO = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt")
SUBJ = BASE + ("/annotations/v8/metadata-files/"
               "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt")
FULL_TPM = BASE + ("/bulk-gex/v8/rna-seq/"
                   "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz")
CTX_TPM = BASE + ("/bulk-gex/v8/rna-seq/tpms-by-tissue/"
                  "gene_tpm_2017-06-05_v8_brain_cortex.gct.gz")


def fetch(url):
    req = urllib.request.Request(url)
    return urllib.request.urlopen(req, timeout=300).read()


# ---- 0. 供体表：SUBJID -> AGE/SEX/DTHHRDY ----
print("=== SubjectPhenotypes ===", flush=True)
stxt = fetch(SUBJ).decode("utf-8")
sl = stxt.rstrip("\n").split("\n")
shdr = sl[0].split("\t")
print("n_subjects:", len(sl) - 1, flush=True)
print("columns:", shdr, flush=True)
j_sub, j_age, j_sex, j_dth = (shdr.index("SUBJID"), shdr.index("AGE"),
                              shdr.index("SEX"), shdr.index("DTHHRDY"))
subj = {}
for ln in sl[1:]:
    p = ln.split("\t")
    subj[p[j_sub]] = (p[j_age], p[j_sex], p[j_dth])

# ---- 1. 样本注释 join 供体 AGE -> AGE x SMTS 交叉表 ----
print("\n=== SampleAttributes x AGE ===", flush=True)
txt = fetch(ANNO).decode("utf-8")
lines = txt.rstrip("\n").split("\n")
hdr = lines[0].split("\t")
print("n_samples(all rows):", len(lines) - 1, flush=True)
i_smpl, i_smts, i_smsd = (hdr.index("SAMPID"), hdr.index("SMTS"),
                          hdr.index("SMTSD"))

from collections import Counter, defaultdict
cross = defaultdict(Counter)
sex_by_smts = defaultdict(Counter)
age_all = Counter()
n_noage = 0
for ln in lines[1:]:
    p = ln.split("\t")
    sid = p[i_smpl]
    sub = "-".join(sid.split("-")[:2])
    a, s, d = subj.get(sub, ("NA", "NA", "NA"))
    if a == "NA":
        n_noage += 1
        continue
    cross[p[i_smts]][a] += 1
    sex_by_smts[p[i_smts]][s] += 1
    age_all[a] += 1
print("n_samples(no subject age):", n_noage, flush=True)
print("AGE distribution:", dict(age_all), flush=True)
tissues = sorted(cross)
print("n_tissues(SMTS):", len(tissues), flush=True)
ages = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]
print("\t".join(["SMTS", "TOTAL"] + ages), flush=True)
for t in tissues:
    tot = sum(cross[t].values())
    row = [str(cross[t].get(a, 0)) for a in ages]
    print("\t".join([t, str(tot)] + row), flush=True)
print("SEX per tissue (1=male,2=female):", flush=True)
for t in tissues:
    print(t, dict(sex_by_smts[t]), flush=True)

# ---- 2. 全组织 TPM gct 头部（流式，只读前 3 行）----
def gct_head(url, nlines=3, maxbytes=5_000_000):
    req = urllib.request.Request(url)
    op = urllib.request.urlopen(req, timeout=600)
    gz = gzip.GzipFile(fileobj=op)
    out = []
    for _ in range(nlines):
        ln = gz.readline()
        if not ln:
            break
        out.append(ln.decode(errors="replace").rstrip("\n"))
    op.close()
    return out

print("\n=== full gene_tpm head ===", flush=True)
for i, ln in enumerate(gct_head(FULL_TPM)):
    if i == 1:
        cols = ln.split("\t")
        print("col1(Description):", cols[0], "| col2(gene id):", cols[1],
              "| n_cols:", len(cols), flush=True)
        print("first sample cols:", cols[2:7], flush=True)
        print("last sample cols:", cols[-3:], flush=True)
    else:
        print(ln[:200], flush=True)

# ---- 3. brain_cortex 逐组织 TPM 头部 ----
print("\n=== brain_cortex per-tissue head ===", flush=True)
for i, ln in enumerate(gct_head(CTX_TPM)):
    if i == 1:
        cols = ln.split("\t")
        print("n_cols(samps):", len(cols) - 2, flush=True)
        print("first:", cols[2:5], "last:", cols[-2:], flush=True)
    else:
        print(ln[:160], flush=True)
print("DONE", flush=True)
