"""exp17: does ESM-2 add information beyond Pfam domains? Same grouped folds and classifier as exp8.
Run from the fasta folder:  python ../code/exp17_esm_beyond_pfam.py"""
import os, sys, warnings, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
warnings.filterwarnings('ignore'); sys.path.insert(0, os.getcwd())
import pipeline as P
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
assert list(np.bincount(y)) == [498, 98, 38]
Xs, sp = P.seq_feats(lab); Xs = np.asarray(Xs, float)
z = np.load('esm2_650M_labeled.npz', allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
pf = pd.read_csv('../domains/uniprot_pfam.tsv', sep='\t'); pf.columns = ['Entry', 'Pfam']
dom = {e: set(str(s).replace(' ', '').split(';')) - {''} for e, s in zip(pf.Entry, pf.Pfam.fillna(''))}
prot_dom = [dom.get(c, dom.get(o, set())) for c, o in zip(lab.uniprot_current, lab.uniprot_accession)]
dvocab = sorted(set().union(*prot_dom)); col = {d: i for i, d in enumerate(dvocab)}
D = np.zeros((n, len(dvocab)))
for i, d in enumerate(prot_dom):
    for x in d: D[i, col[x]] = 1
feats = {'SPLC+Pfam': np.hstack([Xs, D]), 'SPLC+Pfam+ESM2': np.hstack([Xs, D, E])}
folds = P.make_folds(y, grp, range(P.N_REPEATS)); oof = {}
for name, X in feats.items():
    oof[name] = np.zeros((P.N_REPEATS, n, 3))
    for s, f in folds.items():
        for k in range(P.N_SPLITS):
            tr, te = np.where(f != k)[0], np.where(f == k)[0]
            oof[name][s][te] = P.clf().fit(X[tr], y[tr]).predict_proba(X[te])
    print(name, 'three-class MCC:', round(np.mean([matthews_corrcoef(y, o.argmax(1)) for o in oof[name]]), 3), flush=True)
np.savez('oof_esm_beyond_pfam.npz', y=y, grp=grp, **oof)
def metrics(idx, o):
    yy = y[idx]; r = []
    for p in o:
        q = p[idx]; a = [roc_auc_score(yy == c, q[:, c]) for c in range(3)]
        r.append([matthews_corrcoef(yy, q.argmax(1)), np.mean(a), a[1]])
    return np.mean(r, 0)
names = ['three-class MCC', 'macro AUC', 'Class B AUC']
A, B = oof['SPLC+Pfam'], oof['SPLC+Pfam+ESM2']; allx = np.arange(n)
rs = np.random.RandomState(0); cl = np.unique(grp); mem = {g: np.where(grp == g)[0] for g in cl}
bs = []
for b in range(1000):
    idx = np.concatenate([mem[g] for g in rs.choice(cl, len(cl))]); bs.append(metrics(idx, B) - metrics(idx, A))
bs = np.array(bs); pa, pb = metrics(allx, A), metrics(allx, B)
for i, m in enumerate(names):
    print(m, '| SPLC+Pfam', pa[i].round(3), '| +ESM-2', pb[i].round(3), '| diff', (pb[i] - pa[i]).round(3), np.percentile(bs[:, i], [2.5, 97.5]).round(3))
