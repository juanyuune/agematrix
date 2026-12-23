# a2 (post hoc): paired cluster-bootstrap differences, phmmer label transfer against AgeMatrix-LR and the baseline.
# Run from the fasta folder. Needs oof_main_lr.npz (out-of-fold probabilities of the main models, keys y, grp, ESM2, SPLC)
# (written by oof_main.py) and ../a2/oof_align.npz from a2_align.py.
import os, sys, numpy as np
from sklearn.metrics import matthews_corrcoef as mcc, roc_auc_score as auc
m = np.load('oof_main_lr.npz', allow_pickle=True); a = np.load('../a2/oof_align.npz')
y, grp = m['y'], m['grp']; assert (a['y'] == y).all()
mods = {'AgeMatrix-LR': m['ESM2'], 'SP+len+comp': m['SPLC'], 'phmmer top-1': a['k1'], 'phmmer top-3': a['k3'], 'phmmer top-5': a['k5']}
R = 10; cl = np.unique(grp); mem = {c: np.where(grp == c)[0] for c in cl}; rs = np.random.RandomState(0)
def sM(o, i): return np.mean([mcc(y[i], o[r][i].argmax(1)) for r in range(R)])
def sA(o, i): return np.mean([np.mean([auc(y[i] == c, o[r][i][:, c]) for c in range(3)]) for r in range(R)])
pairs = [(p, q) for q in ('AgeMatrix-LR', 'SP+len+comp') for p in ('phmmer top-1', 'phmmer top-3', 'phmmer top-5')]
D = {(p, q, t): [] for p, q in pairs for t in 'MA'}
for b in range(500):
    i = np.concatenate([mem[c] for c in rs.choice(cl, len(cl), replace=True)])
    for p, q in pairs:
        D[(p, q, 'M')].append(sM(mods[p], i) - sM(mods[q], i)); D[(p, q, 'A')].append(sA(mods[p], i) - sA(mods[q], i))
al = np.arange(len(y))
for (p, q, t), v in D.items():
    f = sM if t == 'M' else sA
    print(p, 'minus', q, 'MCC' if t == 'M' else 'macro AUC', round(f(mods[p], al) - f(mods[q], al), 3), np.round(np.percentile(v, [2.5, 97.5]), 3))
