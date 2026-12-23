"""a4: adds Pfam-only and combined (SP+length+composition+Pfam) rows to Table 3 (post hoc), computed with
pipeline.metrics_table on the same folds, for all 634 proteins and for the 337 secreted ones.
Run from the fasta folder. Writes ../a2/pfam_table3.csv and _sd.csv.
"""
import os, sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, os.getcwd()); import pipeline as P
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
assert list(np.bincount(y)) == [498, 98, 38]
Xs, sp = P.seq_feats(lab); Xs = np.asarray(Xs, float)
pf = pd.read_csv('../domains/uniprot_pfam.tsv', sep='\t'); pf.columns = ['Entry', 'Pfam']
dom = {e: set(str(s).replace(' ', '').split(';')) - {''} for e, s in zip(pf.Entry, pf.Pfam.fillna(''))}
pdm = [dom.get(c, dom.get(o, set())) for c, o in zip(lab.uniprot_current, lab.uniprot_accession)]
voc = sorted(set().union(*pdm)); col = {d: i for i, d in enumerate(voc)}
D = np.zeros((n, len(voc)))
for i, d in enumerate(pdm):
    for x in d: D[i, col[x]] = 1
print('Pfam vocabulary:', len(voc), '| with >=1 domain:', int((D.sum(1) > 0).sum()))
sets = {'SP+length+composition (check)': Xs, 'Pfam domains only': D, 'SP+length+composition + Pfam': np.hstack([Xs, D])}
folds = P.make_folds(y, grp, range(P.N_REPEATS))
m1, s1 = P.metrics_table(sets, y, folds, 'all 634')
spm = sp[:, 0] == 1; yS, gS = y[spm], grp[spm]; fS = P.make_folds(yS, gS, range(P.N_REPEATS))
m2, s2 = P.metrics_table({k: v[spm] for k, v in sets.items()}, yS, fS, 'secreted only')
M, SD = pd.concat([m1, m2]), pd.concat([s1, s2])
pd.set_option('display.width', 200); print(M.to_string())
M.to_csv('../a2/pfam_table3.csv'); SD.to_csv('../a2/pfam_table3_sd.csv')
print('saved ../a2/pfam_table3.csv and _sd.csv')
