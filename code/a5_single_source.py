# A5: refit AgeMatrix-LR and the signal peptide, length, composition baseline (SPLC) on Class A defined by ONE aging source at a time,
# against the unchanged Class B (ECM only, no aging evidence in any source). Two-class (A_s vs B), same C and CD-HIT grouped folds recipe.
# Needs esm2_650M_labeled.npz and pipeline.py in the working folder (run from the fasta folder). Writes a5_single_source.csv.
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, matthews_corrcoef
import pipeline as P
df, lab, y3, grp = P.load()
Xs, sp = P.seq_feats(lab)
z = np.load('esm2_650M_labeled.npz', allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
SRC = ['genage_human', 'sig_overexp', 'sig_underexp', 'senmayo', 'cellage_any', 'aging_all']
B = (lab.group == 'Class B').values
def run(keep, X, yy, g, seeds=range(P.N_REPEATS), nb=500):
    folds = P.make_folds(yy, g, seeds); oofs = []; aucs = []; mccs = []
    for s, f in folds.items():
        o = np.zeros(len(yy))
        for k in range(P.N_SPLITS):
            tr, te = f != k, f == k
            o[te] = P.clf().fit(X[tr], yy[tr]).predict_proba(X[te])[:, 1]
        oofs.append(o); aucs.append(roc_auc_score(yy, o)); mccs.append(matthews_corrcoef(yy, o > 0.5))
    return np.mean(oofs, 0), np.mean(aucs), np.mean(mccs)
rows = []; rng = np.random.RandomState(0)
for s in SRC:
    keep = B | (lab[s].astype(int).values == 1)          # Class A_s = any labeled protein with source s and no ECM, plus all Class B
    keep &= (lab.group.isin(['Class A', 'Class B'])).values
    yy = B[keep].astype(int); g = grp[keep]
    r = {}
    for name, X in [('ESM2', E), ('SPLC', Xs)]:
        r[name] = run(keep, X[keep], yy, g)
    cl = np.unique(g); idx = {c: np.where(g == c)[0] for c in cl}; d = []
    for _ in range(500):
        ii = np.concatenate([idx[c] for c in rng.choice(cl, len(cl))])
        if len(set(yy[ii])) == 2: d.append(roc_auc_score(yy[ii], r['ESM2'][0][ii]) - roc_auc_score(yy[ii], r['SPLC'][0][ii]))
    rows.append([s, int((yy == 0).sum()), int(yy.sum()), r['ESM2'][1], r['SPLC'][1], r['ESM2'][1] - r['SPLC'][1], *np.percentile(d, [2.5, 97.5]), r['ESM2'][2], r['SPLC'][2]])
out = pd.DataFrame(rows, columns=['source', 'n_A', 'n_B', 'AUC_ESM2', 'AUC_SPLC', 'dAUC', 'ci_lo', 'ci_hi', 'MCC_ESM2', 'MCC_SPLC']).round(3)
out.to_csv('a5_single_source.csv', index=False); print(out.to_string())
