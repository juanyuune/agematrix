import re, subprocess, tempfile
import pandas as pd
from Bio import SeqIO
lab = pd.read_csv('by_label/labels_634.csv'); acc = set(lab.uniprot_accession)
seq = {}
for r in SeqIO.parse('by_label/labeled_634.fasta', 'fasta'):
    for t in re.split(r'[|\s]', r.id):
        if t in acc:
            seq[t] = str(r.seq); break
print('sequences matched', len(seq), 'of', len(acc))
fo = pd.read_csv('by_label/folds_5x10_long.csv')
def run(tr, te, d):
    for n, ids in (('tr', tr), ('te', te)):
        with open(f'{d}/{n}.fa', 'w') as fh:
            fh.write(''.join(f'>{i}\n{seq[i]}\n' for i in ids))
    subprocess.run(['cd-hit-2d', '-i', f'{d}/tr.fa', '-i2', f'{d}/te.fa', '-o', f'{d}/out',
                    '-c', '0.4', '-n', '2', '-d', '0', '-T', '2', '-M', '2000'], check=True, capture_output=True)
    return len(te) - sum(1 for l in open(f'{d}/out') if l[0] == '>')
res = []
with tempfile.TemporaryDirectory() as d:
    for (rep, f), g in fo.groupby(['repeat', 'fold']):
        te = [a for a in g.uniprot_accession if a in seq]
        tr = [a for a in fo[(fo.repeat == rep) & (fo.fold != f)].uniprot_accession if a in seq]
        res.append((rep, f, len(te), run(tr, te, d)))
r = pd.DataFrame(res, columns=['repeat', 'fold', 'n_test', 'n_hit'])
r.to_csv('crossfold_cdhit2d.csv', index=False)
print(r.groupby('repeat')[['n_test', 'n_hit']].sum()); print('total hits', r.n_hit.sum(), 'of', r.n_test.sum())
