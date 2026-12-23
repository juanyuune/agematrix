import re, subprocess, tempfile
import pandas as pd
from Bio import SeqIO
lab = pd.read_csv('by_label/labels_634.csv'); acc = set(lab.uniprot_accession)
seq = {}
for r in SeqIO.parse('by_label/labeled_634.fasta', 'fasta'):
    for t in re.split(r'[|\s]', r.id):
        if t in acc: seq[t] = str(r.seq); break
fo = pd.read_csv('by_label/folds_5x10_long.csv')
def hits(tr, te, d):
    for n, ids in (('tr', tr), ('te', te)):
        with open(f'{d}/{n}.fa', 'w') as fh: fh.write(''.join(f'>{i}\n{seq[i]}\n' for i in ids))
    subprocess.run(['cd-hit-2d','-i',f'{d}/tr.fa','-i2',f'{d}/te.fa','-o',f'{d}/out','-c','0.4','-n','2','-d','0','-T','2','-M','2000'], check=True, capture_output=True)
    kept = {l[1:].split()[0] for l in open(f'{d}/out') if l[0] == '>'}
    return [a for a in te if a not in kept]
rows = []
with tempfile.TemporaryDirectory() as d:
    for (rep, f), g in fo.groupby(['repeat', 'fold']):
        te = list(g.uniprot_accession); tr = list(fo[(fo.repeat == rep) & (fo.fold != f)].uniprot_accession)
        rows += [(rep, f, a) for a in hits(tr, te, d)]
h = pd.DataFrame(rows, columns=['repeat', 'fold', 'uniprot_accession']); h.to_csv('crossfold_hits.csv', index=False)
u = h.drop_duplicates('uniprot_accession').merge(lab, on='uniprot_accession')
print(len(h), 'instances;', len(u), 'unique proteins'); print(u.group.value_counts())
