"""exp11 (post hoc): cluster-bootstrap intervals for (a) the increase in MCC when clusters are ignored
and (b) the internal ESM-2 minus Pfam AUC differences. Reuses exp8_pfam_and_split.py up to its own
bootstrap step (same folds, models, out-of-fold predictions). Run from the fasta folder:
  python ../code/exp11_intervals.py
"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.getcwd())
sys.argv = [sys.argv[0], '--out', 'exp11_base']
path = os.path.abspath('../code/exp8_pfam_and_split.py')
src = open(path).read().split('# cluster bootstrap')[0]
ns = {'__file__': path, '__name__': '__main__'}
exec(src, ns)
oof, feats, schemes, y, grp, R, ESM = (ns[k] for k in ['oof', 'feats', 'schemes', 'y', 'grp', 'R', 'ESM'])
matthews_corrcoef, roc_auc_score = ns['matthews_corrcoef'], ns['roc_auc_score']
G, RND = 'grouped (CD-HIT 40%)', 'random (ignores clusters)'
cl = np.unique(grp); members = {c: np.where(grp == c)[0] for c in cl}
B = 500
def mean_mcc(o, idx): return np.mean([matthews_corrcoef(y[idx], o[r][idx].argmax(1)) for r in range(R)])
def mean_auc(o, idx, c): return np.mean([roc_auc_score(y[idx] == c, o[r][idx][:, c]) for r in range(R)])
others = [m for m in feats if m != ESM]
pfam = [m for m in feats if 'Pfam' in m]
rs = np.random.RandomState(0)
infl = {m: [] for m in feats}; infl_d = {m: [] for m in others}; auc_d = {(m, c): [] for m in pfam for c in range(3)}
for b in range(B):
    idx = np.concatenate([members[c] for c in rs.choice(cl, len(cl), replace=True)])
    for m in feats: infl[m].append(mean_mcc(oof[RND][m], idx) - mean_mcc(oof[G][m], idx))
    for m in others: infl_d[m].append(infl[ESM][-1] - infl[m][-1])
    for m in pfam:
        for c in range(3): auc_d[(m, c)].append(mean_auc(oof[G][ESM], idx, c) - mean_auc(oof[G][m], idx, c))
def pt_mcc(s, m): return np.mean([matthews_corrcoef(y, p.argmax(1)) for p in oof[s][m]])
def pt_auc(s, m, c): return np.mean([roc_auc_score(y == c, p[:, c]) for p in oof[s][m]])
rows = []
for m in feats:
    pe = pt_mcc(RND, m) - pt_mcc(G, m); lo, hi = np.percentile(infl[m], [2.5, 97.5])
    rows.append(dict(quantity='inflation (random minus grouped MCC)', model=m, point=pe, lo=lo, hi=hi))
for m in others:
    pe = (pt_mcc(RND, ESM) - pt_mcc(G, ESM)) - (pt_mcc(RND, m) - pt_mcc(G, m)); lo, hi = np.percentile(infl_d[m], [2.5, 97.5])
    rows.append(dict(quantity='inflation of ESM-2 minus inflation of', model=m, point=pe, lo=lo, hi=hi))
for (m, c), v in auc_d.items():
    pe = pt_auc(G, ESM, c) - pt_auc(G, m, c); lo, hi = np.percentile(v, [2.5, 97.5])
    rows.append(dict(quantity=f'grouped AUC difference, class {["A","B","Overlap"][c]}: ESM-2 minus', model=m, point=pe, lo=lo, hi=hi))
D = pd.DataFrame(rows).round(3); os.makedirs('exp11', exist_ok=True); D.to_csv('exp11/exp11_intervals.csv', index=False)
pd.set_option('display.width', 200); print(D.to_string(index=False)); print('written to exp11/')
