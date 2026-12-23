"""a4b: 95% cluster-bootstrap intervals (500 resamples, seed 0) for the three-class MCC of the baseline, ESM-2,
Pfam-only and combined models on the main grouped folds, and ESM-2 minus each Pfam model (Figure 3, Suppl. Table S7.1).
Run from the fasta folder. The paired differences reproduce Suppl. Table S7.2.
"""
import os, sys, warnings, numpy as np, pandas as pd
from sklearn.metrics import matthews_corrcoef as mcc
warnings.filterwarnings('ignore')
sys.path.insert(0, os.getcwd()); import pipeline as P
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
Xs, sp = P.seq_feats(lab); Xs = np.asarray(Xs, float)
z = np.load('esm2_650M_labeled.npz', allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
pf = pd.read_csv('../domains/uniprot_pfam.tsv', sep='\t'); pf.columns = ['Entry', 'Pfam']
dom = {e: set(str(s).replace(' ', '').split(';')) - {''} for e, s in zip(pf.Entry, pf.Pfam.fillna(''))}
pdm = [dom.get(c, dom.get(o, set())) for c, o in zip(lab.uniprot_current, lab.uniprot_accession)]
voc = sorted(set().union(*pdm)); col = {d: i for i, d in enumerate(voc)}
D = np.zeros((n, len(voc)))
for i, d in enumerate(pdm):
    for x in d: D[i, col[x]] = 1
feats = {'SP+len+comp': Xs, 'ESM-2': E, 'Pfam only': D, 'Combined': np.hstack([Xs, D])}
fl = list(P.make_folds(y, grp, range(10)).values()); R = len(fl)
def oof(X):
    out = []
    for f in fl:
        o = np.zeros((n, 3))
        for k in range(P.N_SPLITS): o[f == k] = P.clf().fit(X[f != k], y[f != k]).predict_proba(X[f == k])
        out.append(o)
    return out
O = {k: oof(X) for k, X in feats.items()}
cl = np.unique(grp); mem = {c: np.where(grp == c)[0] for c in cl}
def mm(o, i): return np.mean([mcc(y[i], o[r][i].argmax(1)) for r in range(R)])
pt = {k: mm(O[k], np.arange(n)) for k in O}; print('point MCC:', {k: round(v, 3) for k, v in pt.items()})
rs = np.random.RandomState(0); B = {k: [] for k in O}
for b in range(500):
    i = np.concatenate([mem[c] for c in rs.choice(cl, len(cl), replace=True)])
    for k in O: B[k].append(mm(O[k], i))
B = {k: np.array(v) for k, v in B.items()}; ci = lambda a: np.round(np.percentile(a, [2.5, 97.5]), 3)
for k in O: print(k, round(pt[k], 3), ci(B[k]))
for k in ['Pfam only', 'Combined']: print('ESM-2 minus', k, round(pt['ESM-2'] - pt[k], 3), ci(B['ESM-2'] - B[k]))
