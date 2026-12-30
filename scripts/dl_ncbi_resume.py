"""Resume-capable ranged downloader for throttled NCBI files.

Usage: python dl_ncbi_resume.py <url> <out> [nconn]
Small ranges (default 24 chunks); each chunk resumes from its current
size instead of restarting, and chunks are retried indefinitely.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

URL = sys.argv[1]
OUT = sys.argv[2]
NCONN = int(sys.argv[3]) if len(sys.argv) > 3 else 24


def total_size() -> int:
    r = subprocess.run(["curl.exe", "-sI", "--ssl-no-revoke", URL],
                       capture_output=True, text=True)
    for line in r.stdout.splitlines():
        if line.lower().startswith("content-length:"):
            return int(line.split(":")[1].strip())
    raise RuntimeError("no content-length")


def fetch_chunk(i: int, start: int, end: int) -> str:
    part = f"{OUT}.c{i}"
    want = end - start + 1
    for attempt in range(200):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have == want:
            return part
        if have > want:
            os.remove(part)
            have = 0
        rs = start + have
        r = subprocess.run(
            ["curl.exe", "-s", "--ssl-no-revoke", "--fail", "--speed-time", "30",
             "--speed-limit", "1000", "-r", f"{rs}-{end}",
             "-o", f"{part}.tmp", URL], capture_output=True)
        if r.returncode == 0 and os.path.exists(f"{part}.tmp"):
            with open(part, "ab") as o, open(f"{part}.tmp", "rb") as f:
                o.write(f.read())
            os.remove(f"{part}.tmp")
            have = os.path.getsize(part)
            if have == want:
                return part
        elif os.path.exists(f"{part}.tmp"):
            sz = os.path.getsize(f"{part}.tmp")
            if sz:
                with open(part, "ab") as o, open(f"{part}.tmp", "rb") as f:
                    o.write(f.read())
            os.remove(f"{part}.tmp")
        time.sleep(min(2 * (attempt % 5 + 1), 10))
    raise RuntimeError(f"chunk {i} failed")


def main():
    total = total_size()
    print(f"total {total/1e6:.1f} MB, {NCONN} chunks", flush=True)
    step = total // NCONN
    jobs = []
    s = 0
    for i in range(NCONN):
        e = total - 1 if i == NCONN - 1 else s + step - 1
        jobs.append((i, s, e))
        s = e + 1
    with ThreadPoolExecutor(max_workers=NCONN) as ex:
        parts = list(ex.map(lambda j: fetch_chunk(*j), jobs))
    with open(OUT, "wb") as o:
        for p in parts:
            with open(p, "rb") as f:
                o.write(f.read())
    for p in parts:
        os.remove(p)
    print(f"done: {OUT} {os.path.getsize(OUT)} bytes", flush=True)


if __name__ == "__main__":
    main()
