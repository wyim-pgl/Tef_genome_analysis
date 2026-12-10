"""Additional independently derived contracts and historical feature metadata."""
import subprocess,csv,json,re,hashlib
from pathlib import Path
O=Path(__file__).resolve().parent;I=O/'inputs'
base='/data/gpfs/home/wyim/scratch/data/Teff/'
cmd="/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/python -c 'import csv; f=open(\""+base+"hap1_quant/counts/D_0_Rep1.s0.txt\"); next(f); print(\"\".join(\"\\t\".join(x.rstrip().split(\"\\t\")[:6])+\"\\n\" for x in f),end=\"\")'"
r=subprocess.run(['ssh','pronghorn',cmd],stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True);(I/'historical_count_feature_metadata.tsv').write_bytes(r.stdout)
# Header command records bind the actual historical run, not just a source script.
h=(I/'count_headers.txt').read_text().splitlines();headers=[s for s in h if s.startswith('# Program:')]
assert len(headers)==72
assert all('featureCounts v2.0.6' in s and '"-s" "0"' in s and '"-p" "--countReadPairs"' in s and '"-a" "'+base+'ref/HAP1.gtf"' in s and '"-t"' not in s and '"-g"' not in s for s in headers)
from assess import merge,bp,gunion,genes,meta,summary,ex,cds
f=list(csv.DictReader(open(I/'historical_count_feature_metadata.tsv'),delimiter='\t'))
assert len(f)==len(gunion)
for r in f:
    g=r['Geneid'];intervals=list(zip(map(int,r['Start'].split(';')),map(int,r['End'].split(';'))))
    assert merge(intervals)==gunion[g]
    assert int(r['Length'])==bp(gunion[g])
    assert set(r['Chr'].split(';'))=={meta[genes[g][0]][1]}
# Independent base-set implementation on affected genes validates interval subtraction.
rr=list(csv.DictReader(open(O/'gene_exposure.tsv'),delimiter='\t'))
from assess import bad,parse
for r in rr:
    g=r['gene']; union=set();retained=set();extra=set();clean=set()
    for t in genes[g]:
        bases={i for a,b in ex[t] for i in range(a,b+1)};union |= bases
        z={i for a,b in parse(bad[t]['extra_exonic_intervals']) for i in range(a,b+1)} if t in bad else set()
        retained |= bases-z;extra |= z
        if t not in bad:clean |= bases
    assert len(union-retained)==int(r['novel_gene_union_bp'])
    assert len(extra)==int(r['extra_union_bp'])
    assert len(extra&clean)==int(r['covered_by_clean_bp'])
# Exact historical triplet denominator check, no result regeneration.
orig=list(csv.DictReader(open(O.parents[2]/'analysis/ecurv/cross_species_triplets.csv')))
new=list(csv.DictReader(open(O/'triplet_summary.tsv'),delimiter='\t'))
assert all(int(n['all3_tested'])==next(int(r['n']) for r in orig if r['genotype']==n['genotype'] and r['time']==n['time']) for n in new)
out=dict(actual_count_headers_verified=72,historical_feature_gene_unions_match_current_GTF=len(f),historical_feature_lengths_match=True,independent_base_set_checks=len(rr),triplet_tested_denominators_match_existing_summary=True,limits='Historical header stores annotation path, not its checksum. Current GTF is fingerprinted; historical count feature intervals independently bind all gene unions. STAR metadata does not store a historical GTF hash.')
(O/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
