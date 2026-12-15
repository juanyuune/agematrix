"""Random-pathway control on the external set (secondary analysis in docs/PROTOCOL_external_test.md).

Same logic as exp3_null.py, but each task is trained on the Olink panel and scored once on external proteins (no cross-validation):
  pathway task:  positives = proteins in the pathway, not ECM core, not aging (all 2,929 Olink proteins);
                 negatives = aging proteins that are not ECM core and not in the pathway.
  ECM reference: positives = ECM core and not aging; negatives = aging and not ECM core (Class B versus Class A).
External side: positives = external proteins in the pathway, not ECM core, not aging; negatives = external Class A (E_matched) proteins
not in the pathway (members of the pathway are removed from the negatives, as aging and not pathway is required). ECM reference external: E_matched Class B against E_matched Class A. Every external protein must pass a 40% CD-HIT-2D
filter against all 2,929 Olink proteins (--kept). Pathways are the 22 selected by exp3_null.py with seed 0 (pathways_selected.csv);
a pathway with fewer than 30 external positives after the filter is dropped and the number retained is reported.
Models: ESM-2 650M embedding and signal peptide + log length + composition, each standardize + logistic regression (C=0.1, balanced).
Statistics as in exp3_null.py: AUC and MCC (threshold 0.5), gains over the baseline, and the one-sided empirical P of the ECM value
among the pathway values, (1 + number of pathways at or above ECM) / (1 + number of pathways).
Prediction fixed in advance: ECM falls inside the pathway distribution (empirical P above 0.05), as in the Olink analysis.
"""
import argparse
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score, matthews_corrcoef

ap = argparse.ArgumentParser()
ap.add_argument('--data', default='model_ready_dataset_v6.csv')
ap.add_argument('--gmt', required=True); ap.add_argument('--hgnc', required=True)
ap.add_argument('--features_olink', required=True, help='npz with acc and X for all 2,929 Olink proteins')
ap.add_argument('--ext_features', nargs='+', required=True, help='one or more npz files with acc and X for external proteins')
ap.add_argument('--uniprot', required=True); ap.add_argument('--pathways', required=True)
ap.add_argument('--ext_members', required=True, help='accession, pathway, ecm_core, aging_all for every external protein in the selected pathways'); ap.add_argument('--ext_matched', required=True); ap.add_argument('--kept', required=True)
ap.add_argument('--min_pos', type=int, default=30); ap.add_argument('--out', required=True)
a = ap.parse_args()

CORE = ['EXTRACELLULAR_MATRIX_ORGANIZATION', 'COLLAGEN_FORMATION', 'DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX', 'COLLAGEN_DEGRADATION',
        'NON_INTEGRIN_MEMBRANE_ECM_INTERACTIONS', 'INTEGRIN_CELL_SURFACE_INTERACTIONS', 'ECM_PROTEOGLYCANS']
AA = 'ACDEFGHIKLMNPQRSTVWY'

d = pd.read_csv(a.data); d['acc'] = d.uniprot_accession
gs = {}
for l in open(a.gmt):
    p = l.rstrip('\n').split('\t'); gs[p[0]] = set(p[2:])
h = pd.read_csv(a.hgnc, sep='\t', low_memory=False); h = h[h['status'] == 'Approved'].dropna(subset=['uniprot_ids'])
sym2acc = {r.symbol: set(r.uniprot_ids.split('|')) for r in h.itertuples()}
cur = dict(zip(d.uniprot_current, d.acc)); have = set(d.acc)
def to_acc(genes):
    out = set()
    for g in genes:
        for u in sym2acc.get(g, ()):
            if u in have: out.add(u)
            elif u in cur: out.add(cur[u])
    return out
core_genes = set().union(*[gs['REACTOME_' + c] for c in CORE])
assert len(core_genes) == 321 and len(to_acc(core_genes)) == 136, 'does not reproduce the manuscript ECM counts'

def basefeat(seq, sp):
    c = np.array([seq.upper().count(x) for x in AA], float) / max(len(seq), 1)
    return np.r_[c, np.log(len(seq)), sp]
z = np.load(a.features_olink, allow_pickle=False)
Xo = dict(zip([str(x).split('|')[0] for x in z['acc']], z['X']))
E_tr = np.vstack([Xo[x] for x in d.acc]); assert not np.isnan(E_tr).any()
spo = (d.signal_peptide == 'Yes').astype(int).values
B_tr = np.vstack([basefeat(s, p) for s, p in zip(d.sequence, spo)])
aging = (d.aging_all == 1).values; isecm = (d.ecm_core == 1).values

# external data
u = pd.read_csv(a.uniprot, sep='\t').rename(columns={'Entry': 'uniprot_accession'}).set_index('uniprot_accession')
Xe = {}
for f in a.ext_features:
    ze = np.load(f, allow_pickle=False); Xe.update(dict(zip([str(x).split('|')[0] for x in ze['acc']], ze['X'])))
kept = {l[1:].split()[0].split('|')[0] for l in open(a.kept) if l.startswith('>')}
em = pd.read_csv(a.ext_matched); em = em[em.uniprot_accession.isin(kept)]
A_ext = em[em.group == 'Class A'].uniprot_accession.tolist(); B_ext = em[em.group == 'Class B'].uniprot_accession.tolist()
mem = pd.read_csv(a.ext_members)
pos_tab = mem[(mem.ecm_core == 0) & (mem.aging_all == 0) & mem.uniprot_accession.isin(kept)]
print(f'external after the filter against all Olink proteins: Class A {len(A_ext)}, Class B {len(B_ext)}, pathway-positive rows {len(pos_tab)}')

def ext_feats(accs):
    miss = [x for x in accs if x not in Xe]; assert not miss, f'no embedding for {len(miss)} external proteins, e.g. {miss[:3]}'
    sp = np.array([isinstance(u.loc[x, 'Signal peptide'], str) for x in accs], int)
    return np.vstack([Xe[x] for x in accs]), np.vstack([basefeat(u.loc[x, 'Sequence'], s) for x, s in zip(accs, sp)]), sp

def clf(): return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight='balanced', max_iter=2000))

def task(tr_pos, tr_neg, ext_pos, ext_neg, tag):
    idx = np.where(tr_pos | tr_neg)[0]; y = tr_pos[idx].astype(int)
    xe = ext_pos + ext_neg; ye = np.r_[np.ones(len(ext_pos)), np.zeros(len(ext_neg))].astype(int)
    Ee, Be, spe = ext_feats(xe)
    out = {'set': tag, 'n_train_pos': int(y.sum()), 'n_train_neg': int((1 - y).sum()), 'n_ext_pos': len(ext_pos), 'n_ext_neg': len(ext_neg),
           'sp_frac_ext_pos': spe[ye == 1].mean()}
    for name, Ftr, Fte in (('esm2', E_tr[idx], Ee), ('baseline', B_tr[idx], Be)):
        p = clf().fit(Ftr, y).predict_proba(Fte)[:, 1]
        out[name + '_AUC'] = roc_auc_score(ye, p); out[name + '_MCC'] = matthews_corrcoef(ye, (p >= 0.5).astype(int))
    out['AUC_gain'] = out['esm2_AUC'] - out['baseline_AUC']; out['MCC_gain'] = out['esm2_MCC'] - out['baseline_MCC']
    return out

ref = task(isecm & ~aging, aging & ~isecm, B_ext, A_ext, 'REAL_ECM')
sel = pd.read_csv(a.pathways).pathway.tolist(); rows = []; dropped = []
for p in sel:
    m = d.acc.isin(to_acc(gs[p])).values & ~isecm
    pos = pos_tab[pos_tab.pathway == p].uniprot_accession.tolist()
    inpath = set(mem[mem.pathway == p].uniprot_accession)
    negs = [x for x in A_ext if x not in inpath]
    if len(pos) < a.min_pos: dropped.append((p, len(pos))); continue
    rows.append(task(m & ~aging, aging & ~isecm & ~m, pos, negs, p.replace('REACTOME_', '')))
null = pd.DataFrame(rows); null.to_csv(a.out + '_pathway_null.csv', index=False)
print(f'pathways retained: {len(null)} of {len(sel)}; dropped (fewer than {a.min_pos} external positives): {dropped}')
def emp_p(col, val): return (1 + (null[col] >= val).sum()) / (1 + len(null))
S = pd.DataFrame([{'statistic': c, 'external ECM': ref[c], 'null median': null[c].median(), 'null 2.5%': null[c].quantile(.025),
                   'null 97.5%': null[c].quantile(.975), 'null max': null[c].max(), 'rank of ECM (1 = highest)': 1 + int((null[c] > ref[c]).sum()),
                   'empirical P (one-sided)': emp_p(c, ref[c])} for c in ['esm2_AUC', 'baseline_AUC', 'AUC_gain', 'esm2_MCC', 'MCC_gain']]).round(3)
S.to_csv(a.out + '_summary.csv', index=False)
pd.set_option('display.width', 220)
print('\nECM reference:', {k: (round(v, 3) if isinstance(v, float) else v) for k, v in ref.items()})
print('\nPathway tasks:\n', null.round(3).to_string(index=False))
print(f'\n=== External ECM contrast against {len(null)} pathway contrasts ===\n', S.to_string(index=False))
print('\nPrediction fixed in advance: ECM inside the pathway distribution (empirical P above 0.05).')
