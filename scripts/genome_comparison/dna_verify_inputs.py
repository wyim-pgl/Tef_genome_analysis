#!/usr/bin/env python3
"""Fail closed on missing/partial frozen chromosome FASTAs."""
import hashlib
import json
from pathlib import Path
import sys


def verify(root, manifest):
    checked = []
    for item in manifest['inputs']:
        path = root / item['file']
        if not path.is_file() or path.stat().st_size != item['bytes']:
            raise ValueError(f'not ready: missing or wrong size: {path}')
        digest = hashlib.sha256()
        with path.open('rb') as handle:
            for chunk in iter(lambda: handle.read(1024*1024), b''):
                digest.update(chunk)
        if digest.hexdigest() != item['sha256']:
            raise ValueError(f'not ready: SHA256 mismatch: {path}')
        checked.append(dict(item, path=str(path.resolve())))
    return {'status': 'verified', 'inputs': checked}


if __name__ == '__main__':
    print(json.dumps(verify(Path(sys.argv[1]), json.loads(Path(sys.argv[2]).read_text())), indent=2))
