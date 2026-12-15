"""exp16 (diagnostic): shuffled-label AUC over many permutations. Run from the fasta folder: python ../code/exp16_shuffle_check.py"""
import os, sys, numpy as np, warnings
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.getcwd()); import pipeline as P
warnings.filterwarnings('ignore')
df, lab, y, grp = P.load(); y = np.asarray(y); f = P.make_folds(y, grp, [0])[0]
Xs, sp = P.seq_feats(lab); sets = {'SP flag only': np.asarray(sp, float), 'SP+length+composition': np.asarray(Xs, float)}
for name, X in sets.items():
    res = []
    for p in range(100):
        yy = np.random.RandomState(1000 + p).permutation(y); o = np.zeros((len(y), 3))
        for k in range(P.N_SPLITS):
            tr, te = f != k, f == k; o[te] = P.clf().fit(X[tr], yy[tr]).predict_proba(X[te])
        res.append([roc_auc_score(y == c, o[:, c]) for c in range(3)])
    r = np.array(res); print(f'{name}: mean AUC A/B/O', r.mean(0).round(3), '| SD', r.std(0).round(3), '| range A', r[:, 0].min().round(3), r[:, 0].max().round(3), '| share of permutations below 0.5 (A)', (r[:, 0] < 0.5).mean())
