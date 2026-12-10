"""Deterministic synthetic data, only for testing tool execution, not biological QV."""
import random
from pathlib import Path
random.seed(21)
seq = ''.join(random.choice('ACGT') for _ in range(100000))
for hap in (1, 2):
    assembly = list(seq)
    for i in range(hap * 1000, len(seq), 10000):
        assembly[i] = next(b for b in 'ACGT' if b != assembly[i])
    fasta = '>smoke%d\n%s\n' % (hap, ''.join(assembly))
    # Exercise every spectra copy-number class, including >4.
    for copies in range(2, 7):
        start = copies * 10000
        for rep in range(copies - 1):
            fasta += '>repeat%d_%d\n%s\n' % (copies, rep, seq[start:start + 5000])
    Path('smoke_hap%d.fa' % hap).write_text(fasta)
with open('smoke_reads.fa', 'w') as out:
    for i in range(3000):
        start = random.randrange(len(seq) - 1000)
        read = list(seq[start:start + 1000])
        if i % 3 == 0:
            j = random.randrange(1000)
            read[j] = next(b for b in 'ACGT' if b != read[j])
        out.write('>read%d\n%s\n' % (i, ''.join(read)))
