"""a1: leave-one-family-out check for the 15 most frequent ECM Pfam families (post hoc).
Run from the fasta folder (needs pipeline.py, esm2_650M_labeled.npz, ../domains/uniprot_pfam.tsv and
../code/a1_family_coverage.csv). Writes ../a2/lofo.csv.
"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.getcwd()); import pipeline as P
df, lab, y, grp = P.load(); y = np.asarray(y); n = len(y)
Xs, sp = P.seq_feats(lab); Xs = np.asarray(Xs, float)
z = np.load('esm2_650M_labeled.npz', allow_pickle=True)
E = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
pf = pd.read_csv('../domains/uniprot_pfam.tsv', sep='\t'); pf.columns = ['Entry', 'Pfam']
dom = {e: set(str(s).replace(' ', '').split(';')) - {''} for e, s in zip(pf.Entry, pf.Pfam.fillna(''))}
pdm = [dom.get(c, dom.get(o, set())) for c, o in zip(lab.uniprot_current, lab.uniprot_accession)]
fams = pd.read_csv('../code/a1_family_coverage.csv'); fams = fams[fams.group == 'ECM (B+Overlap)'].head(15).pfam.tolist()
voc = sorted(set().union(*pdm)); D = np.array([[v in s for v in voc] for s in pdm], float)
feats = {'ESM-2': E, 'SP+len+comp': Xs, 'Pfam only': D}; rows = []
for f in fams:
    te = np.array([f in s for s in pdm]); tr = ~te
    r = {'family': f, 'n_test': int(te.sum()), 'ECM_in_test': int((y[te] > 0).sum())}
    for nm, X in feats.items(): r[nm] = round((P.clf().fit(X[tr], y[tr]).predict(X[te]) == y[te]).mean(), 3)
    rows.append(r)
R = pd.DataFrame(rows); print(R.to_string()); R.to_csv('../a2/lofo.csv', index=False)
