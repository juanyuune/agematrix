"""exp13 (post hoc): 1-nearest-neighbour baselines on the main CD-HIT 40% grouped folds.
For each held-out protein, the score of class c is its highest similarity to any training protein of class c;
the predicted class is the class with the highest score. Similarity = cosine on ESM-2 embeddings, or Jaccard on
Pfam domain sets. Compared with the ESM-2 logistic regression. Run from the fasta folder:
  python ../code/exp13_nearest_neighbor.py --features esm2_650M_labeled.npz --pfam ../domains/uniprot_pfam.tsv
"""
import os, sys, re, argparse, warnings, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
sys.path.insert(0, os.getcwd())
import pipeline as P
warnings.filterwarnings('ignore')
ap = argparse.ArgumentParser()
ap.add_argument('--features', required=True); ap.add_argument('--pfam', required=True)
ap.add_argument('--out', default='exp13'); ap.add_argument('--boot', type=int, default=500)
a = ap.parse_args(); R = 10; os.makedirs(a.out, exist_ok=True)
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
assert list(np.bincount(y)) == [498, 98, 38]
z = np.load(a.features, allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values.astype(float)
assert not np.isnan(E).any()
pf = pd.read_csv(a.pfam, sep='\t')
print('Pfam file columns:', pf.columns.tolist()); print(pf.head(3).to_string())
dom = {e: set(t for t in re.split(r'[;,\s|]+', str(p)) if t.startswith('PF')) for e, p in zip(pf['Entry'], pf['Pfam'])}
D = [dom.get(acc, set()) for acc in lab.uniprot_accession]
nz = sum(len(d) > 0 for d in D)
print(f'labelled proteins with at least one Pfam domain: {nz} of {n}')
assert nz > 0, 'no Pfam tokens parsed: check the column format'
voc = sorted(set().union(*D)); ix = {d: i for i, d in enumerate(voc)}
M = np.zeros((n, len(voc)))
for i, d in enumerate(D):
    for t in d: M[i, ix[t]] = 1
inter = M @ M.T; sz = M.sum(1); un = sz[:, None] + sz[None, :] - inter
S_pf = np.divide(inter, un, out=np.zeros_like(inter), where=un > 0)
En = E / np.linalg.norm(E, axis=1, keepdims=True); S_es = En @ En.T
fl = list(P.make_folds(y, grp, range(R)).values())
def nn_oof(S):
    out = []
    for f in fl:
        o = np.zeros((n, 3))
        for k in range(P.N_SPLITS):
            tr = np.where(f != k)[0]; te = np.where(f == k)[0]
            for c in range(3):
                o[te, c] = S[np.ix_(te, tr[y[tr] == c])].max(1)
        out.append(o)
    return np.array(out)
def lr_oof(X):
    out = []
    for f in fl:
        o = np.zeros((n, 3))
        for k in range(P.N_SPLITS):
            tr = np.where(f != k)[0]; te = f == k
            o[te] = P.clf().fit(X[tr], y[tr]).predict_proba(X[te])
        out.append(o)
    return np.array(out)
O = {'LR': lr_oof(E), '1-NN ESM-2 cosine': nn_oof(S_es), '1-NN Pfam Jaccard': nn_oof(S_pf)}
cl = pd.factorize(grp)[0]; mem = [np.where(cl == c)[0] for c in range(cl.max() + 1)]
def mcc(o, idx): return np.mean([matthews_corrcoef(y[idx], p[idx].argmax(1)) for p in o])
def aucB(o, idx): return np.mean([roc_auc_score(y[idx] == 1, p[idx][:, 1]) for p in o])
allidx = np.arange(n); rng = np.random.RandomState(0)
draws = [np.concatenate([mem[c] for c in rng.randint(0, len(mem), len(mem))]) for _ in range(a.boot)]
rows = []
for nm, fn in (('3-class MCC', mcc), ('AUC Class B', aucB)):
    for m in ('1-NN ESM-2 cosine', '1-NN Pfam Jaccard'):
        pe = fn(O['LR'], allidx) - fn(O[m], allidx)
        bs = [fn(O['LR'], i) - fn(O[m], i) for i in draws]
        rows.append(dict(statistic=nm, other=m, ESM2_LR=fn(O['LR'], allidx), other_value=fn(O[m], allidx),
                         diff=pe, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
T = pd.DataFrame(rows).round(3); T.to_csv(f'{a.out}/exp13_nearest_neighbor.csv', index=False)
pd.set_option('display.width', 200); print(T.to_string(index=False)); print('written to', a.out)
