#!/usr/bin/env python3
"""Emit a self-contained, read-only checker that realises a v2 AGP from the raw hifiasm contigs
on the NAS and compares per-object md5 to the v2 build (validation.json `v2_seq_md5`).

  python3 nas_agpcheck.py <v2.agp> <v2.validation.json> <raw_fasta_on_nas> > check.py
  ssh nas '/usr/bin/python3 -' < check.py > result.json
Nothing is written on the NAS; the AGP and expected digests travel inside the script."""
import json
import sys

TEMPLATE = r'''
import hashlib, json, sys
AGP = %(agp)r
EXP = %(exp)r
RAW = %(raw)r
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
need = set()
for line in AGP.splitlines():
    f = line.split("\t")
    if line and not line.startswith("#") and f[4] == "W":
        need.add(f[5])
raw, name, buf = {}, None, []
with open(RAW) as fh:
    for line in fh:
        if line.startswith(">"):
            if name in need:
                raw[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        elif name in need:
            buf.append(line.strip().upper())
if name in need:
    raw[name] = "".join(buf)
objs = {}
for line in AGP.splitlines():
    if not line or line.startswith("#"):
        continue
    f = line.split("\t")
    if f[4] in ("N", "U"):
        objs.setdefault(f[0], []).append("N" * int(f[5]))
    else:
        s = raw[f[5]][int(f[6]) - 1:int(f[7])]
        if len(s) != int(f[7]) - int(f[6]) + 1:
            sys.exit("component out of range: " + line)
        objs.setdefault(f[0], []).append(s if f[8] == "+" else s.translate(COMP)[::-1])
got = {k: hashlib.md5("".join(v).encode()).hexdigest() for k, v in objs.items()}
bad = sorted(k for k in set(EXP) | set(got) if EXP.get(k) != got.get(k))
print(json.dumps(dict(raw=RAW, objects=len(got), expected=len(EXP), raw_contigs_used=len(raw),
                      mismatched=len(bad), first=bad[:5], status="PASS" if not bad else "FAIL")))
'''


def main():
    agp, val, raw = sys.argv[1:4]
    exp = json.load(open(val))["v2_seq_md5"]
    sys.stdout.write(TEMPLATE % dict(agp=open(agp).read(), exp=exp, raw=raw))


if __name__ == "__main__":
    main()
