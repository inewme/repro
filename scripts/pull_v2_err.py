"""拉取 task43 v2 错误日志（临时脚本，避开 PowerShell 引号问题）。"""
import base64
import json
import re
import urllib.request

cred = json.load(open(r"C:\Users\wutiyiming\.kaggle\kaggle.json"))
auth = base64.b64encode(
    f"{cred['username']}:{cred['key']}".encode()).decode()
slug = "task43-frozen-v11"
url = (f"https://www.kaggle.com/api/v1/kernels/output?"
       f"userName={cred['username']}&kernelSlug={slug}")
d = json.load(urllib.request.urlopen(
    urllib.request.Request(url, headers={"Authorization": "Basic " + auth}),
    timeout=120))
log = d.get("logNullable") or ""
try:
    log = json.loads(log)
    if isinstance(log, list):
        log = "\n".join(i.get("data", "") if isinstance(i, dict) else str(i)
                        for i in log)
except Exception:
    pass
pat = re.compile(r"VERDICT|mapped|RNA sig|dA=|hits|Traceback|Error|File |"
                 r"\^|style|rows|best symbol", re.I)
for line in str(log).splitlines():
    if pat.search(line):
        print(line)
