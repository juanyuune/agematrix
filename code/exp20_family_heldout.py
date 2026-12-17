"""exp20: family-held-out evaluation. Families = Pfam-connected components (domains in >5 labeled proteins not used for linking) plus CD-HIT clusters. Run from the fasta folder."""
import os, sys, warnings, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
warnings.filterwarnings('ignore'); sys.path.insert(0, os.getcwd())
import pipeline as P
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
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
K = 5
cnt = pd.Series([d for s in prot_dom for d in s]).value_counts(); keep = set(cnt[cnt <= K].index)
par = list(range(n))
def f(a):
    while par[a] != a: par[a] = par[par[a]]; a = par[a]
    return a
first = {}
for i, s in enumerate(prot_dom):
    for key in [('d', d) for d in s if d in keep] + [('g', grp[i])]:
        if key in first: par[f(i)] = f(first[key])
        else: first[key] = i
fam = np.array([f(i) for i in range(n)]); print('families', len(np.unique(fam)))
folds = P.make_folds(y, fam, range(P.N_REPEATS))
cc = np.array([[np.bincount(y[fo == k], minlength=3) for k in range(P.N_SPLITS)] for fo in folds.values()])
print('test-fold class counts, min and max over folds and repeats (A, B, Overlap):', cc.min((0, 1)), cc.max((0, 1)))
feats = {'ESM': E, 'SPLC': Xs, 'PFAM': D, 'SPLC_PFAM': np.hstack([Xs, D]), 'SPLC_PFAM_ESM': np.hstack([Xs, D, E])}
oof = {}
for name, X in feats.items():
    oof[name] = np.zeros((P.N_REPEATS, n, 3))
    for s, fo in folds.items():
        for k in range(P.N_SPLITS):
            tr, te = np.where(fo != k)[0], np.where(fo == k)[0]
            oof[name][s][te] = P.clf().fit(X[tr], y[tr]).predict_proba(X[te])
    print(name, 'three-class MCC', round(np.mean([matthews_corrcoef(y, o.argmax(1)) for o in oof[name]]), 3), flush=True)
np.savez('oof_family_heldout.npz', y=y, fam=fam, **oof)
def metrics(idx, o):
    yy = y[idx]; r = []
    for p in o:
        q = p[idx]; a = [roc_auc_score(yy == c, q[:, c]) for c in range(3)]
        r.append([matthews_corrcoef(yy, q.argmax(1)), np.mean(a), a[1]])
    return np.mean(r, 0)
rs = np.random.RandomState(0); cl = np.unique(fam); mem = {g: np.where(fam == g)[0] for g in cl}
bs = {k: [] for k in oof}
for b in range(1000):
    idx = np.concatenate([mem[g] for g in rs.choice(cl, len(cl))])
    for k in oof: bs[k].append(metrics(idx, oof[k]))
bs = {k: np.array(v) for k, v in bs.items()}; allx = np.arange(n); pt = {k: metrics(allx, oof[k]) for k in oof}
names = ['three-class MCC', 'macro AUC', 'Class B AUC']
for k in oof: print(k, dict(zip(names, pt[k].round(3))))
for a, b in [('ESM', 'SPLC'), ('ESM', 'PFAM'), ('ESM', 'SPLC_PFAM'), ('SPLC_PFAM_ESM', 'SPLC_PFAM')]:
    for i, m in enumerate(names):
        print(f'{a} minus {b} | {m}: {pt[a][i]-pt[b][i]:.3f}', np.percentile(bs[a][:, i] - bs[b][:, i], [2.5, 97.5]).round(3))
