"""拉取 Kaggle kernel 输出：打印 stdout 日志 + 文件清单（不下载大文件）。"""
import base64
import json
import sys
import urllib.request

cred = json.load(open(r"C:\Users\wutiyiming\.kaggle\kaggle.json"))
auth = base64.b64encode(
    f"{cred['username']}:{cred['key']}".encode()).decode()
slug = sys.argv[1]
filt = sys.argv[2] if len(sys.argv) > 2 else None
url = (f"https://www.kaggle.com/api/v1/kernels/output?"
       f"userName={cred['username']}&kernelSlug={slug}")
req = urllib.request.Request(url, headers={"Authorization": "Basic " + auth})
d = json.load(urllib.request.urlopen(req, timeout=120))

log = d.get("logNullable")
if log:
    try:
        log = json.loads(log)
    except Exception:
        pass
lines = []
if isinstance(log, list):
    for item in log:
        lines.append(item.get("data", "") if isinstance(item, dict) else str(item))
elif log:
    lines.append(str(log))
text = "\n".join(lines) if lines else "(no log)"
import re
if filt:
    text = "\n".join(l for l in text.splitlines()
                     if re.search(filt, l, re.I))
print(text)
print("=== FILES ===")
for f in d.get("files", []):
    print(f["fileName"], f.get("sizeBytes"), f["url"])
