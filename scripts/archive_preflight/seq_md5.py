#!/usr/bin/env python3
"""Print seqid, length, md5(uppercase sequence) per FASTA record (.gz ok).
Optional prefix to strip from seqids. Usage: seq_md5.py <fasta[.gz]> [strip_prefix]"""
import gzip, hashlib, sys
path = sys.argv[1]; strip = sys.argv[2] if len(sys.argv) > 2 else ""
op = gzip.open if path.endswith(".gz") else open
def emit(n, h, L):
    if n is not None:
        print(f"{n[len(strip):] if strip and n.startswith(strip) else n}\t{L}\t{h.hexdigest()}")
name, h, L = None, None, 0
with op(path, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            emit(name, h, L); name = line[1:].split()[0]; h = hashlib.md5(); L = 0
        else:
            s = line.strip().upper().encode(); h.update(s); L += len(s)
emit(name, h, L)
