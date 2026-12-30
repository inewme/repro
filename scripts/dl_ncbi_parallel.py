"""Parallel ranged downloader for NCBI HTTPS files (multi-connection).

Usage: python dl_ncbi_parallel.py <url> <out> [nconn]
Splits the file into nconn byte ranges, downloads each with curl.exe in
parallel (ThreadPoolExecutor), then concatenates in order.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor


def head_len(url: str) -> int:
    out = subprocess.run(["curl.exe", "-sI", "--ssl-no-revoke", url],
                         capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        if line.lower().startswith("content-length:"):
            return int(line.split(":")[1].strip())
    raise RuntimeError("no content-length: " + url[:120])


def fetch_range(url: str, start: int, end: int, part: str) -> str:
    need = end - start + 1
    for attempt in range(24):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have == need:
            return part
        if have > need or have >= need:
            os.remove(part)
            have = 0
        # 限速中止：<100 B/s 持续 60s 或总时长 40 分钟 → 断点续传重试
        r = subprocess.run([
            "curl.exe", "-s", "--ssl-no-revoke", "--fail",
            "--speed-limit", "100", "--speed-time", "60",
            "--max-time", "2400",
            "-r", f"{start + have}-{end}", "-o", part + ".tail", url
        ])
        tail = part + ".tail"
        if os.path.exists(tail):
            if r.returncode == 0:
                with open(part, "ab" if have else "wb") as out, open(tail, "rb") as fh:
                    import shutil
                    shutil.copyfileobj(fh, out, 1 << 20)
            os.remove(tail)
        if (os.path.getsize(part) if os.path.exists(part) else 0) == need:
            return part
        time.sleep(5)
    raise RuntimeError(f"range failed after retries: {part}")


def main(url: str, out: str, nconn: int = 12):
    total = head_len(url)
    print(f"total {total/1e6:.1f} MB, {nconn} connections")
    step = total // nconn
    jobs = []
    s = 0
    for i in range(nconn):
        e = total - 1 if i == nconn - 1 else s + step - 1
        jobs.append((s, e, f"{out}.part{i}"))
        s = e + 1
    with ThreadPoolExecutor(max_workers=nconn) as ex:
        futs = [ex.submit(fetch_range, url, a, b, p) for a, b, p in jobs]
        for f in futs:
            f.result()
    with open(out, "wb") as o:
        for _, _, p in jobs:
            with open(p, "rb") as f:
                shutil.copyfileobj(f, o, 1 << 24)
    for _, _, p in jobs:
        os.remove(p)
    print(f"done: {out} {os.path.getsize(out)} bytes")


if __name__ == "__main__":
    import shutil
    main(sys.argv[1], sys.argv[2],
         int(sys.argv[3]) if len(sys.argv) > 3 else 12)
