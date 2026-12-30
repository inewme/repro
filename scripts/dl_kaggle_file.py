"""下载 Kaggle kernel 输出中的指定文件（API 拿直链后 urllib 下载）。
用法: python scripts/dl_kaggle_file.py <kernel-slug> <fileName> <dst>
"""
import base64
import json
import sys
import urllib.request

cred = json.load(open(r"C:\Users\wutiyiming\.kaggle\kaggle.json"))
auth = base64.b64encode(
    f"{cred['username']}:{cred['key']}".encode()).decode()
slug, fname, dst = sys.argv[1], sys.argv[2], sys.argv[3]
url = (f"https://www.kaggle.com/api/v1/kernels/output?"
       f"userName={cred['username']}&kernelSlug={slug}")
req = urllib.request.Request(url, headers={"Authorization": "Basic " + auth})
d = json.load(urllib.request.urlopen(req, timeout=120))
link = [f["url"] for f in d.get("files", []) if f["fileName"] == fname][0]
req2 = urllib.request.Request(link, headers={"Authorization": "Basic " + auth})
with urllib.request.urlopen(req2, timeout=600) as r, open(dst, "wb") as f:
    while True:
        chunk = r.read(1 << 20)
        if not chunk:
            break
        f.write(chunk)
print("downloaded", dst)
