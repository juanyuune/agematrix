"""exp12 (post hoc): does the ESM-2 advantage survive when the training folds hold fewer Class B proteins?
Keeps the main CD-HIT 40% grouped folds and the same test proteins; in each training set, Class B proteins are thinned
at random to a fraction of their number (Class A and Overlap unchanged). Run from the fasta folder:
  python ../code/exp12_classB_size.py --features esm2_650M_labeled.npz
"""
import os, sys, argparse, warnings, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
sys.path.insert(0, os.getcwd())
import pipeline as P
warnings.filterwarnings('ignore')
ap = argparse.ArgumentParser()
ap.add_argument('--features', required=True); ap.add_argument('--out', default='exp12')
ap.add_argument('--boot', type=int, default=500); ap.add_argument('--fracs', type=float, nargs='+', default=[1.0, 0.5, 0.27])
a = ap.parse_args(); R = 10; os.makedirs(a.out, exist_ok=True)
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
assert list(np.bincount(y)) == [498, 98, 38]
Xs, sp = P.seq_feats(lab)
z = np.load(a.features, allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
assert not np.isnan(E).any()
feats = {'BASE': np.asarray(Xs, float), 'ESM2': E}
fl = list(P.make_folds(y, grp, range(R)).values())
def oof(X, frac, seed0):
    out = []
    for r, f in enumerate(fl):
        o = np.zeros((n, 3)); rng = np.random.RandomState(seed0 + r)
        for k in range(P.N_SPLITS):
            tr = np.where(f != k)[0]; te = f == k
            if frac < 1.0:
                b = tr[y[tr] == 1]; keep = rng.choice(b, int(round(len(b) * frac)), replace=False)
                tr = np.concatenate([tr[y[tr] != 1], keep])
            o[te] = P.clf().fit(X[tr], y[tr]).predict_proba(X[te])
        out.append(o)
    return np.array(out)
O = {(fr, m): oof(X, fr, 1000) for fr in a.fracs for m, X in feats.items()}
for fr in a.fracs:      # the same thinned training sets are used for both models (same seed)
    nb = np.mean([int(round(len(np.where((f != k) & (y == 1))[0]) * fr)) for f in fl for k in range(P.N_SPLITS)])
    print(f'fraction {fr}: mean Class B training proteins per fold = {nb:.1f}')
cl = pd.factorize(grp)[0]; mem = [np.where(cl == c)[0] for c in range(cl.max() + 1)]
def mcc(o, idx): return np.mean([matthews_corrcoef(y[idx], p[idx].argmax(1)) for p in o])
def aucB(o, idx): return np.mean([roc_auc_score(y[idx] == 1, p[idx][:, 1]) for p in o])
allidx = np.arange(n); rng = np.random.RandomState(0); draws = [np.concatenate([mem[c] for c in rng.randint(0, len(mem), len(mem))]) for _ in range(a.boot)]
rows = []
for fr in a.fracs:
    for nm, fn in (('3-class MCC', mcc), ('AUC Class B', aucB)):
        pe = fn(O[(fr, 'ESM2')], allidx) - fn(O[(fr, 'BASE')], allidx)
        bs = [fn(O[(fr, 'ESM2')], i) - fn(O[(fr, 'BASE')], i) for i in draws]
        rows.append(dict(class_B_fraction=fr, statistic=nm, ESM2=fn(O[(fr, 'ESM2')], allidx), BASE=fn(O[(fr, 'BASE')], allidx),
                         diff=pe, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
D = pd.DataFrame(rows).round(3); D.to_csv(f'{a.out}/exp12_classB_size.csv', index=False)
pd.set_option('display.width', 200); print(D.to_string(index=False)); print('written to', a.out)
