# a3 (post hoc): nested selection of the regularization strength C (grid 0.001 to 10, 3-fold grouped inner CV, MCC)
# inside the 5x10 outer folds, for AgeMatrix-LR and the baseline. Run from the fasta folder: python ../code/a3_nested10.py 10
# Needs folds_5x10.csv and oof_main_lr.npz (fixed-C out-of-fold probabilities, written by oof_main.py). Writes ../a2/oof_nestedC.npz.
import os, sys, numpy as np, pandas as pd
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import matthews_corrcoef
sys.path.insert(0, os.getcwd()); import pipeline as P
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
Xs, sp = P.seq_feats(lab); Xs = np.asarray(Xs, float)
z = np.load('esm2_650M_labeled.npz', allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
fo = pd.read_csv('folds_5x10.csv').set_index('accession').loc[lab.uniprot_accession]
GRID = [0.001, 0.01, 0.1, 1, 10]; R = int(sys.argv[1])
def mk(C): return make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=3000, class_weight='balanced'))
def run(X, s):
    f = fo[f'fold_seed{s}'].values; Pm = np.zeros((n, 3)); ch = []
    for k in range(5):
        tr, te = np.where(f != k)[0], np.where(f == k)[0]; sc = {C: [] for C in GRID}
        for a, b in StratifiedGroupKFold(3, shuffle=True, random_state=s).split(X[tr], y[tr], grp[tr]):
            for C in GRID: sc[C].append(matthews_corrcoef(y[tr][b], mk(C).fit(X[tr][a], y[tr][a]).predict(X[tr][b])))
        best = max(GRID, key=lambda C: np.mean(sc[C])); ch.append(best)
        Pm[te] = mk(best).fit(X[tr], y[tr]).predict_proba(X[te])
    return Pm, ch
m = np.load('oof_main_lr.npz', allow_pickle=True); out = {}
for nm, X, key in (('AgeMatrix-LR', E, 'ESM2'), ('SP+len+comp', Xs, 'SPLC')):
    r = [run(X, s) for s in range(R)]; out[key] = np.array([o[0] for o in r]); chosen = [c for o in r for c in o[1]]
    print(nm, 'nested MCC', round(np.mean([matthews_corrcoef(y, o.argmax(1)) for o in out[key]]), 3), '| fixed C=0.1', round(np.mean([matthews_corrcoef(y, m[key][s].argmax(1)) for s in range(R)]), 3), '| chosen C counts', pd.Series(chosen).value_counts().sort_index().to_dict(), flush=True)
np.savez('../a2/oof_nestedC.npz', y=y, grp=grp, **out)
cl = np.unique(grp); mem = {c: np.where(grp == c)[0] for c in cl}; rs = np.random.RandomState(0)
sM = lambda o, i: np.mean([matthews_corrcoef(y[i], o[r][i].argmax(1)) for r in range(R)])
cmp = [('nested LR - fixed LR', out['ESM2'], m['ESM2'][:R]), ('nested SPLC - fixed SPLC', out['SPLC'], m['SPLC'][:R]), ('nested LR - nested SPLC', out['ESM2'], out['SPLC'])]
D = {c[0]: [] for c in cmp}
for b in range(500):
    i = np.concatenate([mem[c] for c in rs.choice(cl, len(cl), replace=True)])
    for nm, u, v in cmp: D[nm].append(sM(u, i) - sM(v, i))
for nm, u, v in cmp: print(nm, 'MCC', round(sM(u, np.arange(n)) - sM(v, np.arange(n)), 3), np.round(np.percentile(D[nm], [2.5, 97.5]), 3))
