"""Experiment 7 (sensitivity): class sizes and the effect of the Overlap class on the linear-model comparison.

Run from the working folder (the one that holds pipeline.py, the dataset and by_label/):
    python ../code/exp7_sensitivity.py --features esm2_650M_labeled.npz --boot 500 --out exp7

Part 1: class and cluster counts, and cluster-bootstrap 95% intervals (whole CD-HIT clusters resampled with replacement, statistic = mean over the
10 repeats) for the 3-class MCC and the one-vs-rest AUC of each class, for the baselines and ESM-2 linear, on the main folds.
Part 2: Overlap proteins removed. Class A against Class B only (596 proteins), new cluster-grouped folds built on that subset with the same
seeds, same classifiers. Reports MCC and AUC (Class B as positive) with cluster-bootstrap intervals and the paired difference
of ESM-2 minus each baseline (the baselines differ in which metric they are best on, so both are shown).
The bootstrap and the interval method are the same as in exp1_exp5.py in spirit; this script is a separate, self-contained implementation.
Settings (500 draws, 10 repeats) are proposals, not tuned.
"""
import os, sys, argparse, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
sys.path.insert(0, os.getcwd())
import pipeline as P

ap = argparse.ArgumentParser()
ap.add_argument('--features', required=True); ap.add_argument('--boot', type=int, default=500); ap.add_argument('--out', default='exp7')
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
df, lab, y, grp = P.load()
Xs, sp = P.seq_feats(lab); terms, vocab = P.loc_vocab(lab); Xa = P.ann_feats(lab, terms, vocab, sp)
z = np.load(a.features, allow_pickle=False); E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
SETS = {'SP+length+composition': Xs, 'UniProt location': Xa, 'ESM-2 linear': E}
NAMES = ['Class A', 'Class B', 'Overlap']

# ---- Part 1: counts
cnt = pd.DataFrame({'proteins': np.bincount(y), 'clusters': [len(set(grp[y == c])) for c in range(3)]}, index=NAMES)
cnt.loc['All'] = [len(y), len(set(grp))]; print(cnt.to_string()); cnt.to_csv(f'{a.out}/class_counts.csv')

def oofs(X, yy, folds):
    out = []
    for s, f in folds.items():
        o = np.zeros((len(yy), len(np.unique(yy))))
        for k in range(P.N_SPLITS):
            tr, te = f != k, f == k; o[te] = P.clf().fit(X[tr], yy[tr]).predict_proba(X[te])
        out.append(o)
    return out

def boot_draws(g, n, seed=0):
    rs = np.random.RandomState(seed); u = np.unique(g); members = {c: np.where(g == c)[0] for c in u}
    return [np.concatenate([members[c] for c in rs.choice(u, len(u))]) for _ in range(n)]

def interval(v): return np.percentile(v, [2.5, 97.5])

# ---- Part 1: bootstrap intervals, 3 classes
folds = P.make_folds(y, grp, range(P.N_REPEATS)); draws = boot_draws(grp, a.boot)
O3 = {k: oofs(v, y, folds) for k, v in SETS.items()}
def stats3(idx, oo):
    m, auc = [], []
    for o in oo:
        m.append(matthews_corrcoef(y[idx], o[idx].argmax(1)))
        auc.append([roc_auc_score(y[idx] == c, o[idx][:, c]) for c in range(3)])
    return np.mean(m), np.mean(auc, 0)
rows = []
for k, oo in O3.items():
    pt = stats3(np.arange(len(y)), oo); bs = [stats3(i, oo) for i in draws]
    for name, p, b in [('3-class MCC', pt[0], [x[0] for x in bs])] + [(f'AUC {NAMES[c]}', pt[1][c], [x[1][c] for x in bs]) for c in range(3)]:
        lo, hi = interval(b); rows.append([k, name, round(p, 3), round(lo, 3), round(hi, 3)])
R1 = pd.DataFrame(rows, columns=['model', 'statistic', 'estimate', 'ci_low', 'ci_high']); print(R1.to_string(index=False)); R1.to_csv(f'{a.out}/three_class_intervals.csv', index=False)

# ---- Part 2: Overlap removed (Class A vs Class B)
keep = y != 2; y2, g2 = y[keep], grp[keep]; y2 = (y2 == 1).astype(int)
f2 = P.make_folds(y2, g2, range(P.N_REPEATS)); S2 = {k: v[keep] for k, v in SETS.items()}
O2 = {k: oofs(v, y2, f2) for k, v in S2.items()}; d2 = boot_draws(g2, a.boot, seed=1)
def stats2(idx, oo):
    return np.mean([matthews_corrcoef(y2[idx], o[idx].argmax(1)) for o in oo]), np.mean([roc_auc_score(y2[idx], o[idx][:, 1]) for o in oo])
pt = {k: stats2(np.arange(len(y2)), oo) for k, oo in O2.items()}; bs = {k: [stats2(i, oo) for i in d2] for k, oo in O2.items()}
rows = []
for k in O2:
    for j, nm in enumerate(['MCC', 'AUC (Class B positive)']):
        lo, hi = interval([b[j] for b in bs[k]]); rows.append([k, nm, round(pt[k][j], 3), round(lo, 3), round(hi, 3)])
for base in ['SP+length+composition', 'UniProt location']:
    for j, nm in enumerate(['MCC', 'AUC (Class B positive)']):
        diff = [e[j] - b[j] for e, b in zip(bs['ESM-2 linear'], bs[base])]; lo, hi = interval(diff)
        rows.append([f'ESM-2 linear minus {base}', nm, round(pt['ESM-2 linear'][j] - pt[base][j], 3), round(lo, 3), round(hi, 3)])
R2 = pd.DataFrame(rows, columns=['model', 'statistic', 'estimate', 'ci_low', 'ci_high'])
print(f'\nOverlap removed: {len(y2)} proteins (Class A {int((y2 == 0).sum())}, Class B {int((y2 == 1).sum())})')
print(R2.to_string(index=False)); R2.to_csv(f'{a.out}/overlap_removed.csv', index=False)
