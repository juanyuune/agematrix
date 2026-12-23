# a2 (post hoc): label transfer from the closest sequence relatives. Run from the fasta folder.
# Needs ../a2/phmmer.tbl (phmmer, HMMER 3.4, query and target both a2/lab634.fa = the 634 labeled sequences; command recorded in the
# table's own footer: phmmer --tblout phmmer.tbl --noali -E 1000 --cpu 4 lab634.fa lab634.fa, run in a2/) and folds_5x10.csv. Writes ../a2/oof_align.npz.
import os, sys, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
sys.path.insert(0, os.getcwd()); import pipeline as P
df, lab, y, grp = P.load(); y = np.asarray(y); n = len(y)
idx = {a: i for i, a in enumerate(lab.uniprot_accession)}
S = np.zeros((n, n))
for l in open('../a2/phmmer.tbl'):
    if l[0] == '#': continue
    t = l.split(); q, h, sc = idx[t[2]], idx[t[0]], float(t[5])
    if q != h: S[q, h] = max(S[q, h], sc)
fo = pd.read_csv('folds_5x10.csv').set_index('accession').loc[lab.uniprot_accession]
assert (fo.group.values == lab.group.values).all()
print('non-self hits', int((S > 0).sum()), '| proteins with any non-self hit', int((S.max(1) > 0).sum()), 'of', n)
def vote(k, f):
    Pm = np.zeros((n, 3)); nohit = 0
    for j in range(5):
        tr, te = np.where(f != j)[0], np.where(f == j)[0]
        prior = np.bincount(y[tr], minlength=3) / len(tr)
        for i in te:
            s = S[i, tr]; o = np.argsort(-s)[:k]; o = o[s[o] > 0]
            if len(o) == 0: Pm[i] = prior; nohit += 1; continue
            v = np.bincount(y[tr][o], weights=s[o], minlength=3); Pm[i] = v / v.sum()
    return Pm, nohit
res = {}
for k in (1, 3, 5):
    O, nh = zip(*[vote(k, fo[f'fold_seed{s}'].values) for s in range(10)])
    res[k] = np.array(O)
    m = np.mean([matthews_corrcoef(y, o.argmax(1)) for o in O])
    a = np.mean([np.mean([roc_auc_score(y == c, o[:, c]) for c in range(3)]) for o in O])
    b = np.mean([roc_auc_score(y == 1, o[:, 1]) for o in O])
    print('top-%d' % k, 'MCC', round(m, 3), 'macro AUC', round(a, 3), 'ClassB AUC', round(b, 3), '| no-hit test proteins per repeat', np.mean(nh))
np.savez('../a2/oof_align.npz', y=y, **{f'k{k}': v for k, v in res.items()})
