#!/usr/bin/env python3
"""Print name, length and MD5 of the upper-cased sequence for each FASTA record.

Usage: seq_md5.py <fasta> [name ...]   (names restrict the output to those records)
"""
import hashlib
import sys


def main() -> None:
    path, keep = sys.argv[1], set(sys.argv[2:])
    name, h, n = None, None, 0

    def emit() -> None:
        if name is not None and (not keep or name in keep):
            print(f"{name}\t{n}\t{h.hexdigest()}")

    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                emit()
                name, h, n = line[1:].split()[0], hashlib.md5(), 0
            else:
                s = line.strip().upper().encode()
                h.update(s)
                n += len(s)
    emit()


if __name__ == "__main__":
    main()
