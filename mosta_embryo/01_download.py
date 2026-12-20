"""Chunked parallel HTTP download (Range requests) for MOSTA h5ad files; resumable via .done chunk list."""
import os, sys, threading, urllib.request, concurrent.futures as cf, time
F = "https://ftp.cngb.org/pub/SciRAID/stomics/STDS0000058/stomics"
# Usage: MOSTA_DIR=<dir> python chunked_download.py WORKERS SECTION ...  (SECTION like E12.5 or E12.5_E2S1.MOSTA.h5ad)
D = os.environ.get("MOSTA_DIR", "data/mosta")
CH = 32 * 1024 * 1024
workers = int(sys.argv[1]); stages = sys.argv[2:]
def size(u):
    r = urllib.request.urlopen(urllib.request.Request(u, method="HEAD"), timeout=60); return int(r.headers["Content-Length"])
jobs = []; meta = {}
for s in stages:
    name = s if s.endswith(".h5ad") else f"{s}_E1S1.MOSTA.h5ad"; u = f"{F}/{name}"; n = size(u); f = os.path.join(D, name + ".part")
    if os.path.exists(os.path.join(D, name)) and os.path.getsize(os.path.join(D, name)) == n: print("have", s, flush=True); continue
    if not os.path.exists(f) or os.path.getsize(f) != n:
        with open(f, "wb") as h: h.truncate(n)
    donef = f + ".done"; done = set(int(x) for x in open(donef)) if os.path.exists(donef) else set()
    meta[s] = dict(u=u, n=n, f=f, donef=donef, lock=threading.Lock(), left=0)
    for i in range(0, n, CH):
        if i not in done: jobs.append((s, i, min(i + CH, n) - 1)); meta[s]["left"] += 1
    print(s, n, "chunks left", meta[s]["left"], flush=True)
def get(job):
    s, a, b = job; m = meta[s]
    for t in range(30):
        try:
            req = urllib.request.Request(m["u"], headers={"Range": f"bytes={a}-{b}"})
            data = urllib.request.urlopen(req, timeout=120).read()
            if len(data) != b - a + 1: raise IOError("short read")
            fd = os.open(m["f"], os.O_WRONLY); os.pwrite(fd, data, a); os.close(fd)
            with m["lock"]:
                open(m["donef"], "a").write(f"{a}\n"); m["left"] -= 1
                if m["left"] == 0:
                    os.rename(m["f"], m["f"][:-5]); os.remove(m["donef"]); print("done", s, flush=True)
            return
        except Exception:
            time.sleep(min(60, 2 * (t + 1)))
    print("FAILED chunk", s, a, flush=True)
with cf.ThreadPoolExecutor(workers) as ex: list(ex.map(get, jobs))
print("ALL_DONE", flush=True)
