#!/usr/bin/env python3
"""Extract selected members of a remote VEP cache tarball without storing it.

The human cache is ~25 GB; this streams it with parallel, resumable HTTP
range requests through tarfile's stream mode and writes only the members
whose path matches one of the given regexes.

Usage: stream_cache.py URL OUTDIR REGEX [REGEX...] [--stop-after REGEX]
  e.g. stream_cache.py .../homo_sapiens_vep_115_GRCh38.tar.gz cache \
         '/21/' '/MT/' '\\.txt$'
With --stop-after, stop once a member matching it has been followed by a
member that does not.
"""
import os
import re
import sys
import tarfile
import threading
import time
import urllib.request
from collections import deque

CHUNK = 16 << 20
AHEAD = 6


class RangeReader:
    def __init__(self, url):
        self.url = url
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            self.size = int(r.headers["Content-Length"])
        self.next_chunk = 0
        self.pending = deque()
        self.buf = b""
        self.pos = 0
        self.done_bytes = 0
        self.t0 = time.time()

    def _fetch(self, start, end, slot):
        while True:
            try:
                req = urllib.request.Request(self.url, headers={"Range": f"bytes={start}-{end}"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = r.read()
                if len(data) != end - start + 1:
                    raise IOError(f"short read {len(data)}")
                slot["data"] = data
                slot["ev"].set()
                return
            except Exception as e:  # retry forever with backoff
                sys.stderr.write(f"retry {start}: {e}\n")
                time.sleep(5)

    def _fill(self):
        while len(self.pending) < AHEAD and self.next_chunk * CHUNK < self.size:
            s = self.next_chunk * CHUNK
            e = min(self.size, s + CHUNK) - 1
            slot = {"ev": threading.Event(), "data": None}
            threading.Thread(target=self._fetch, args=(s, e, slot), daemon=True).start()
            self.pending.append(slot)
            self.next_chunk += 1

    def read(self, n=-1):
        out = []
        need = n if n >= 0 else 1 << 62
        while need > 0:
            if not self.buf:
                self._fill()
                if not self.pending:
                    break
                slot = self.pending.popleft()
                slot["ev"].wait()
                self.buf = slot["data"]
                self.done_bytes += len(self.buf)
                el = time.time() - self.t0
                sys.stderr.write(
                    f"\r{self.done_bytes / 1e9:.2f}/{self.size / 1e9:.2f} GB {self.done_bytes / 1e6 / max(el, 1):.1f} MB/s   "
                )
            take = self.buf[:need]
            self.buf = self.buf[len(take):]
            out.append(take)
            need -= len(take)
        return b"".join(out)


def main():
    args = sys.argv[1:]
    stop = None
    if "--stop-after" in args:
        i = args.index("--stop-after")
        stop = re.compile(args[i + 1])
        del args[i:i + 2]
    url, outdir, pats = args[0], args[1], [re.compile(p) for p in args[2:]]
    rr = RangeReader(url)
    seen_stop = False
    with tarfile.open(fileobj=rr, mode="r|gz") as tf:
        for m in tf:
            if stop is not None:
                if stop.search(m.name):
                    seen_stop = True
                elif seen_stop:
                    sys.stderr.write(f"\nstopping at {m.name}\n")
                    break
            if any(p.search(m.name) for p in pats):
                tf.extract(m, outdir, filter="data") if hasattr(tarfile, "data_filter") else tf.extract(m, outdir)
                sys.stderr.write(f"\nextracted {m.name}\n")
    sys.stderr.write("\ndone\n")


if __name__ == "__main__":
    main()
