# Writes oof_main_lr.npz: out-of-fold probabilities of the two main linear models (ESM2 = AgeMatrix-LR, SPLC = signal peptide, length,
# composition) over the 10 repeats of 5-fold CD-HIT grouped CV (C=0.1). Run from the fasta folder; read by a2_boot.py and a3_nested10.py.
import numpy as np, pandas as pd
from sklearn.metrics import matthews_corrcoef
import pipeline as P
df, lab, y, grp = P.load()
Xs, sp = P.seq_feats(lab)
z = np.load('esm2_650M_labeled.npz', allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
folds = P.make_folds(y, grp, range(P.N_REPEATS))
out = {}
for name, X in [('ESM2', E), ('SPLC', Xs)]:
    oof = np.zeros((P.N_REPEATS, len(y), 3))
    for s, f in folds.items():
        for k in range(P.N_SPLITS):
            tr, te = np.where(f != k)[0], np.where(f == k)[0]
            oof[s][te] = P.clf().fit(X[tr], y[tr]).predict_proba(X[te])
    out[name] = oof
    m = np.mean([matthews_corrcoef(y, o.argmax(1)) for o in oof])
    print(name, 'three-class MCC, mean over repeats:', round(m, 3))
np.savez('oof_main_lr.npz', y=y, grp=grp, acc=lab.uniprot_accession.values, **out)
