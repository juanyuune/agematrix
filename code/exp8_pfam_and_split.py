"""exp8: (1) Pfam-domain-only baselines on the main CD-HIT grouped folds,
(2) grouped vs random (cluster-ignoring) folds, same models, same classifier.
Run from the fasta folder:  python ../code/exp8_pfam_and_split.py
"""
import os, sys, argparse, warnings, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
from sklearn.model_selection import StratifiedKFold
warnings.filterwarnings('ignore')
sys.path.insert(0, os.getcwd())
import pipeline as P

ap = argparse.ArgumentParser()
ap.add_argument('--features', default='esm2_650M_labeled.npz')
ap.add_argument('--pfam', default='../domains/uniprot_pfam.tsv')
ap.add_argument('--out', default='exp8')
ap.add_argument('--repeats', type=int, default=10)
ap.add_argument('--boot', type=int, default=500)
a = ap.parse_args(); R = a.repeats
os.makedirs(a.out, exist_ok=True)

df, lab, y, grp = P.load()
y = np.asarray(y); grp = np.asarray(grp); n = len(y)
assert list(np.bincount(y)) == [498, 98, 38], 'class order differs from A, B, Overlap'
Xs, sp = P.seq_feats(lab); terms, vocab = P.loc_vocab(lab); Xa = P.ann_feats(lab, terms, vocab, sp)
z = np.load(a.features, allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
assert not np.isnan(E).any()

# Pfam multi-hot (same lookup as exp6_domain_strata.py)
pf = pd.read_csv(a.pfam, sep='\t'); pf.columns = ['Entry', 'Pfam']
dom = {e: set(str(s).replace(' ', '').split(';')) - {''} for e, s in zip(pf.Entry, pf.Pfam.fillna(''))}
prot_dom = [dom.get(c, dom.get(o, set())) for c, o in zip(lab.uniprot_current, lab.uniprot_accession)]
dvocab = sorted(set().union(*prot_dom)); col = {d: i for i, d in enumerate(dvocab)}
D = np.zeros((n, len(dvocab)))
for i, d in enumerate(prot_dom):
    for x in d: D[i, col[x]] = 1
print('Pfam domains in vocabulary:', len(dvocab), '| proteins with >=1 Pfam domain:', int((D.sum(1) > 0).sum()), 'of', n)

feats = {
    'SP+length+composition': np.asarray(Xs, float),
    'Annotation (UniProt location)': np.asarray(Xa, float),
    'ESM-2, linear classifier': E,
    'Pfam domains only': D,
    'SP+length+composition + Pfam': np.hstack([np.asarray(Xs, float), D]),
}
ESM = 'ESM-2, linear classifier'

# fold schemes
fl_g = list(P.make_folds(y, grp, range(R)).values())
fl_r = []
for r in range(R):
    f = np.zeros(n, int)
    for k, (tr, te) in enumerate(StratifiedKFold(P.N_SPLITS, shuffle=True, random_state=r).split(np.zeros(n), y)):
        f[te] = k
    fl_r.append(f)
schemes = {'grouped (CD-HIT 40%)': fl_g, 'random (ignores clusters)': fl_r}

def oof_all(X, fl):
    out = []
    for f in fl:
        o = np.zeros((n, 3))
        for k in range(P.N_SPLITS):
            tr, te = f != k, f == k
            o[te] = P.clf().fit(X[tr], y[tr]).predict_proba(X[te])
        out.append(o)
    return np.array(out)                       # (repeats, n, 3)

oof = {s: {m: oof_all(X, fl) for m, X in feats.items()} for s, fl in schemes.items()}

def per_repeat(o):
    mcc = np.array([matthews_corrcoef(y, p.argmax(1)) for p in o])
    auc = np.array([[roc_auc_score(y == c, p[:, c]) for c in range(3)] for p in o])
    return mcc, auc

rows = []
for s in schemes:
    for m in feats:
        mcc, auc = per_repeat(oof[s][m])
        rows.append(dict(scheme=s, model=m, MCC_mean=mcc.mean(), MCC_sd=mcc.std(ddof=1),
                         AUC_A=auc[:, 0].mean(), AUC_B=auc[:, 1].mean(), AUC_Overlap=auc[:, 2].mean()))
T = pd.DataFrame(rows).round(3); T.to_csv(f'{a.out}/exp8_scores.csv', index=False)
print('\n=== scores (mean over repeats; SD over repeats) ==='); print(T.to_string(index=False))

# leakage inflation: random minus grouped, same model
inf = []
for m in feats:
    mg = per_repeat(oof['grouped (CD-HIT 40%)'][m])[0]; mr = per_repeat(oof['random (ignores clusters)'][m])[0]
    inf.append(dict(model=m, MCC_grouped=mg.mean(), MCC_random=mr.mean(), inflation=mr.mean() - mg.mean()))
I = pd.DataFrame(inf).round(3); I.to_csv(f'{a.out}/exp8_inflation.csv', index=False)
print('\n=== inflation from ignoring clusters (random minus grouped, MCC) ==='); print(I.to_string(index=False))

# cluster bootstrap: ESM-2 minus each other model, MCC averaged over repeats
cl = np.unique(grp); members = {c: np.where(grp == c)[0] for c in cl}
def mean_mcc(o, idx): return np.mean([matthews_corrcoef(y[idx], o[r][idx].argmax(1)) for r in range(R)])
rs = np.random.RandomState(0); d_rows = []
for s in schemes:
    others = [m for m in feats if m != ESM]
    diffs = {m: [] for m in others}
    for b in range(a.boot):
        idx = np.concatenate([members[c] for c in rs.choice(cl, len(cl), replace=True)])
        e = mean_mcc(oof[s][ESM], idx)
        for m in others: diffs[m].append(e - mean_mcc(oof[s][m], idx))
    for m in others:
        pe = per_repeat(oof[s][ESM])[0].mean() - per_repeat(oof[s][m])[0].mean()
        lo, hi = np.percentile(diffs[m], [2.5, 97.5])
        d_rows.append(dict(scheme=s, comparison=f'ESM-2 minus {m}', MCC_diff=pe, CI_low=lo, CI_high=hi))
Dd = pd.DataFrame(d_rows).round(3); Dd.to_csv(f'{a.out}/exp8_differences.csv', index=False)
print('\n=== ESM-2 minus other model, MCC (95% cluster bootstrap) ==='); print(Dd.to_string(index=False))
print('\nwritten to', a.out)
