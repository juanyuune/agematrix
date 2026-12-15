"""Paired cluster-bootstrap intervals for the nested-CV MCNN (post hoc; added after the main results).
Run from the Fibrosis/fasta folder, after code/mcnn_nested.py has written mcnn_nested/oof_repeat0..2.npy:
    python ../code/nested_paired.py --features esm2_650M_labeled.npz --nested mcnn_nested --boot 500
Compares the nested MCNN with the ESM-2 linear model and with the signal peptide, length and composition baseline on the same
repeats (default 3, the repeats the nested run used) and the same resampled CD-HIT clusters. The linear models are refit here
with the same folds as the main analysis. The statistic is the mean over the repeats, as in exp1_exp5.py.
Writes nested_paired.csv. It reads, and does not change, the saved predictions.
"""
import os, sys, argparse, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
sys.path.insert(0, os.getcwd())
import pipeline as P

ap = argparse.ArgumentParser()
ap.add_argument('--features', required=True); ap.add_argument('--nested', required=True)
ap.add_argument('--boot', type=int, default=500); ap.add_argument('--repeats', type=int, default=3)
a = ap.parse_args(); R = a.repeats
df, lab, y, grp = P.load()
Xs, sp = P.seq_feats(lab)
z = np.load(a.features, allow_pickle=False)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
assert not np.isnan(E).any()
folds = P.make_folds(y, grp, range(R))

def oof_all(X):
    out = []
    for s, f in folds.items():
        o = np.zeros((len(y), 3))
        for k in range(P.N_SPLITS):
            tr, te = f != k, f == k
            o[te] = P.clf().fit(X[tr], y[tr]).predict_proba(X[te])
        out.append(o)
    return np.array(out)

models = {'SP+length+composition': oof_all(Xs), 'ESM-2, linear classifier': oof_all(E),
          'ESM-2, MCNN (nested CV)': np.array([np.load(f'{a.nested}/oof_repeat{s}.npy') for s in range(R)])}
for n, m in models.items(): assert m.shape == (R, len(y), 3), (n, m.shape)
names = list(models)
STATS = ['3-class MCC', 'AUC Class A', 'AUC Class B', 'AUC Overlap', 'AUC macro']

def stats(idx):
    yy = y[idx]; out = np.zeros((len(names), len(STATS)))
    for m, n in enumerate(names):
        v = []
        for r in range(R):
            o = models[n][r][idx]; au = [roc_auc_score(yy == c, o[:, c]) for c in range(3)]
            v.append([matthews_corrcoef(yy, o.argmax(1))] + au + [np.mean(au)])
        out[m] = np.mean(v, 0)
    return out

def boot_indices(groups, B, seed):
    cl = np.unique(groups); members = {c: np.where(groups == c)[0] for c in cl}; rs = np.random.RandomState(seed)
    for _ in range(B): yield np.concatenate([members[c] for c in rs.choice(cl, len(cl))])

point = stats(np.arange(len(y)))
draws = np.array([stats(i) for i in boot_indices(grp, a.boot, 0)])
rows = []
for A_, B_ in [('ESM-2, MCNN (nested CV)', 'ESM-2, linear classifier'), ('ESM-2, MCNN (nested CV)', 'SP+length+composition'),
               ('ESM-2, linear classifier', 'SP+length+composition')]:
    ia, ib = names.index(A_), names.index(B_)
    d = draws[:, ia, :] - draws[:, ib, :]; dp = point[ia] - point[ib]
    for j, s in enumerate(STATS):
        l, h = np.percentile(d[:, j], [2.5, 97.5])
        rows.append([f'{A_} minus {B_}', s, round(dp[j], 3), f'[{l:.3f}, {h:.3f}]', 'excludes 0' if (l > 0 or h < 0) else 'includes 0'])
D = pd.DataFrame(rows, columns=['difference', 'statistic', 'estimate', '95% CI', 'zero?'])
pd.set_option('display.width', 220)
print(f'Repeats used: {R}; bootstrap draws: {a.boot}'); print(D.to_string(index=False)); D.to_csv('nested_paired.csv', index=False)
