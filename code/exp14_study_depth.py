"""exp14 (post hoc): does performance track how well studied a protein is? Uses the number of PubMed IDs listed in UniProt
(from exp14_download_depth.py) on the main CD-HIT 40% grouped folds. Run from the fasta folder:
  python ../code/exp14_study_depth.py --features esm2_650M_labeled.npz --depth study_depth.tsv
"""
import os, sys, argparse, warnings, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import matthews_corrcoef
sys.path.insert(0, os.getcwd())
import pipeline as P
warnings.filterwarnings('ignore')
ap = argparse.ArgumentParser()
ap.add_argument('--features', required=True); ap.add_argument('--depth', required=True)
ap.add_argument('--out', default='exp14'); ap.add_argument('--boot', type=int, default=500)
a = ap.parse_args(); R = 10; os.makedirs(a.out, exist_ok=True)
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
assert list(np.bincount(y)) == [498, 98, 38]
Xs, sp = P.seq_feats(lab)
z = np.load(a.features, allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
assert not np.isnan(E).any()
t = pd.read_csv(a.depth, sep='\t'); t.columns = ['Entry', 'Annotation', 'PubMed']
t['npub'] = t.PubMed.fillna('').astype(str).apply(lambda s: len([x for x in s.split(';') if x.strip()]))
dd = dict(zip(t.Entry, zip(t.Annotation, t.npub)))
got = [dd.get(c, dd.get(o)) for c, o in zip(lab.uniprot_current, lab.uniprot_accession)]
print('proteins with a depth record:', sum(g is not None for g in got), 'of', n)
assert all(g is not None for g in got)
ann = np.array([g[0] for g in got], float); npub = np.array([g[1] for g in got], float)
names = ['Class A', 'Class B', 'Overlap']
print('\nstudy depth by class')
for c in range(3):
    m = y == c; print(f'{names[c]}: n={m.sum()}, median PubMed IDs={np.median(npub[m]):.0f}, median annotation score={np.median(ann[m]):.1f}')
print(pd.crosstab(np.array(names)[y], ann).to_string())
fl = list(P.make_folds(y, grp, range(R)).values())
def lr_oof(X):
    out = []
    for f in fl:
        o = np.zeros((n, 3))
        for k in range(P.N_SPLITS):
            tr = np.where(f != k)[0]; te = f == k
            o[te] = P.clf().fit(X[tr], y[tr]).predict_proba(X[te])
        out.append(o)
    return np.array(out)
O = {'BASE': lr_oof(np.asarray(Xs, float)), 'ESM2': lr_oof(E)}
q = pd.qcut(pd.Series(npub).rank(method='first'), 3, labels=False).values
cl = pd.factorize(grp)[0]; mem = [np.where(cl == c)[0] for c in range(cl.max() + 1)]
def mcc(o, idx): return np.mean([matthews_corrcoef(y[idx], p[idx].argmax(1)) for p in o])
def sub(o, idx, g): return mcc(o, idx[q[idx] == g])
allidx = np.arange(n); rng = np.random.RandomState(0)
draws = [np.concatenate([mem[c] for c in rng.randint(0, len(mem), len(mem))]) for _ in range(a.boot)]
rows = []
for g in range(3):
    e, b = sub(O['ESM2'], allidx, g), sub(O['BASE'], allidx, g)
    bs = [sub(O['ESM2'], i, g) - sub(O['BASE'], i, g) for i in draws]
    m = q == g
    rows.append(dict(tertile=g + 1, npub_min=int(npub[m].min()), npub_max=int(npub[m].max()), n=int(m.sum()), ESM2=e, BASE=b, diff=e - b,
                     lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
bs = [(sub(O['ESM2'], i, 2) - sub(O['BASE'], i, 2)) - (sub(O['ESM2'], i, 0) - sub(O['BASE'], i, 0)) for i in draws]
top = (sub(O['ESM2'], allidx, 2) - sub(O['BASE'], allidx, 2)) - (sub(O['ESM2'], allidx, 0) - sub(O['BASE'], allidx, 0))
T = pd.DataFrame(rows).round(3); T.to_csv(f'{a.out}/exp14_study_depth.csv', index=False)
pd.set_option('display.width', 200); print('\n=== three-class MCC by PubMed-count tertile ==='); print(T.to_string(index=False))
print(f'top minus bottom tertile, ESM-2 minus baseline: {top:.3f} (95% {np.percentile(bs, 2.5):.3f} to {np.percentile(bs, 97.5):.3f})')
for m in O:
    ok = np.mean([(p.argmax(1) == y) for p in O[m]], axis=0)
    r, pv = spearmanr(npub, ok); print(f'{m}: Spearman rho between PubMed count and per-protein correctness = {r:.3f} (P {pv:.3g})')
print('written to', a.out)
