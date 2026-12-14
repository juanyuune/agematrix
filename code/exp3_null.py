import argparse, re
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score, matthews_corrcoef, confusion_matrix

ap = argparse.ArgumentParser()
ap.add_argument('--data', default='model_ready_dataset_v6.csv')
ap.add_argument('--gmt', default='../msigdb/c2.cp.reactome.v2026.2.Hs.symbols.gmt')
ap.add_argument('--hgnc', required=True)
ap.add_argument('--features', required=True)
ap.add_argument('--clstr', required=True)
ap.add_argument('--draws', type=int, default=30)
ap.add_argument('--repeats', type=int, default=3)
ap.add_argument('--min_b', type=int, default=50)
ap.add_argument('--max_b', type=int, default=200)
ap.add_argument('--max_ecm_overlap', type=float, default=0.2)
ap.add_argument('--max_jaccard', type=float, default=0.5)
ap.add_argument('--seed', type=int, default=0)
ap.add_argument('--jobs', type=int, default=8)
ap.add_argument('--out', default='exp3')
a = ap.parse_args()

CORE = ['EXTRACELLULAR_MATRIX_ORGANIZATION', 'COLLAGEN_FORMATION', 'DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX',
        'COLLAGEN_DEGRADATION', 'NON_INTEGRIN_MEMBRANE_ECM_INTERACTIONS', 'INTEGRIN_CELL_SURFACE_INTERACTIONS',
        'ECM_PROTEOGLYCANS']
EXTRA = ['SIGNALING_BY_TGF_BETA_FAMILY_MEMBERS', 'ELASTIC_FIBRE_FORMATION', 'FIBRONECTIN_MATRIX_FORMATION']

d = pd.read_csv(a.data)
d['acc'] = d['uniprot_accession']
gs = {}
for l in open(a.gmt):
    p = l.rstrip('\n').split('\t'); gs[p[0]] = set(p[2:])
h = pd.read_csv(a.hgnc, sep='\t', low_memory=False)
h = h[h['status'] == 'Approved'].dropna(subset=['uniprot_ids'])
sym2acc = {r.symbol: set(r.uniprot_ids.split('|')) for r in h.itertuples()}
cur = dict(zip(d['uniprot_current'], d['acc']))
have = set(d['acc'])
def to_acc(genes):
    out = set()
    for g in genes:
        for u in sym2acc.get(g, ()):
            if u in have: out.add(u)
            elif u in cur: out.add(cur[u])
    return out
core_genes = set().union(*[gs['REACTOME_' + c] for c in CORE])
core_acc = to_acc(core_genes)
print(f'ECM core: {len(core_genes)} genes, {len(core_acc)} proteins (manuscript: 321 / 136)')
assert len(core_genes) == 321 and len(core_acc) == 136, 'does not reproduce the manuscript counts; stop and check'
assert core_acc == set(d.loc[d.ecm_core == 1, 'acc']), 'mapped ECM proteins differ from ecm_core column'

z = np.load(a.features, allow_pickle=False)
fa = [str(x).split('|')[0] for x in z['acc']]
X_all = dict(zip(fa, z['X']))
missing = have - set(X_all)
assert not missing, f'{len(missing)} proteins have no embedding, e.g. {list(missing)[:3]}'
clus = {}
cid = -1
for l in open(a.clstr):
    if l.startswith('>Cluster'): cid += 1
    else:
        m = re.search(r'>([^|\s.]+)', l)
        if m: clus[m.group(1)] = cid
assert not (have - set(clus)), 'some proteins missing from the .clstr (it must cover all 2,929)'

AA = 'ACDEFGHIKLMNPQRSTVWY'
def basefeat(s, sp):
    c = np.array([s.count(x) for x in AA], float) / max(len(s), 1)
    return np.r_[c, np.log(len(s)), sp]
d['sp'] = (d['signal_peptide'] == 'Yes').astype(int)
B_all = np.vstack([basefeat(s, sp) for s, sp in zip(d['sequence'], d['sp'])])
E_all = np.vstack([X_all[x] for x in d['acc']])
G_all = np.array([clus[x] for x in d['acc']])
aging = (d['aging_all'] == 1).values
isecm = (d['ecm_core'] == 1).values
sp = d['sp'].values

def run(pos_mask, neg_mask, tag):
    idx = np.where(pos_mask | neg_mask)[0]
    y = pos_mask[idx].astype(int); g = G_all[idx]
    res = {}
    for name, F in (('baseline', B_all[idx]), ('esm2', E_all[idx])):
        rows = []
        for s in range(a.repeats):
            oof = np.zeros(len(idx))
            for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=s).split(F, y, g):
                m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight='balanced', max_iter=2000))
                m.fit(F[tr], y[tr]); oof[te] = m.predict_proba(F[te])[:, 1]
            pr = (oof >= 0.5).astype(int)
            tn, fp, fn, tp = confusion_matrix(y, pr).ravel()
            rows.append([tp / (tp + fn), tn / (tn + fp), (tp + tn) / len(y), matthews_corrcoef(y, pr), roc_auc_score(y, oof)])
        res[name] = np.mean(rows, 0)
    out = {'set': tag, 'n_pos': int(y.sum()), 'n_neg': int((1 - y).sum()), 'sp_frac_pos': sp[idx][y == 1].mean()}
    for name in res:
        for k, v in zip(['Sens', 'Spec', 'ACC', 'MCC', 'AUC'], res[name]): out[f'{name}_{k}'] = v
    out['AUC_gain'] = out['esm2_AUC'] - out['baseline_AUC']
    out['MCC_gain'] = out['esm2_MCC'] - out['baseline_MCC']
    return out

ref = run(isecm & ~aging, aging & ~isecm, 'REAL_ECM')
print('\nReal ECM (B vs A) in this frame:', {k: round(v, 3) if isinstance(v, float) else v for k, v in ref.items()})

pool = ~isecm
rng = np.random.default_rng(a.seed)
cand = []
for name, genes in gs.items():
    short = name.replace('REACTOME_', '')
    if short in CORE or short in EXTRA: continue
    if len(genes & core_genes) / len(genes) > a.max_ecm_overlap: continue
    acc = to_acc(genes)
    m = d['acc'].isin(acc).values & pool
    nb = int((m & ~aging).sum())
    if a.min_b <= nb <= a.max_b: cand.append((name, m))
print(f'\neligible pathways (B size {a.min_b}-{a.max_b}, ECM overlap <= {a.max_ecm_overlap}): {len(cand)}')
order = rng.permutation(len(cand)); kept = []
for i in order:
    mi = cand[i][1]
    if all((mi & cand[j][1]).sum() / (mi | cand[j][1]).sum() < a.max_jaccard for j in kept): kept.append(i)
kept = kept[:a.draws]
print(f'after removing near-duplicate pathways (Jaccard >= {a.max_jaccard}) and capping at --draws: {len(kept)}')

def one(i):
    name, m = cand[i]
    return run(m & ~aging, aging & ~isecm & ~m, name)
null = pd.DataFrame(Parallel(n_jobs=a.jobs)(delayed(one)(i) for i in kept))
null.to_csv(f'{a.out}_pathway_null.csv', index=False)

def emp_p(col, val): return (1 + (null[col] >= val).sum()) / (1 + len(null))
rows = []
for col in ['esm2_AUC', 'baseline_AUC', 'AUC_gain', 'esm2_MCC', 'baseline_MCC', 'MCC_gain']:
    rows.append({'statistic': col, 'real ECM': ref[col], 'null median': null[col].median(),
                 'null 2.5%': null[col].quantile(.025), 'null 97.5%': null[col].quantile(.975),
                 'null max': null[col].max(), 'empirical P (one-sided)': emp_p(col, ref[col])})
S = pd.DataFrame(rows).round(3); S.to_csv(f'{a.out}_summary.csv', index=False)
print(f'\n=== Experiment 3: real ECM vs {len(null)} other Reactome pathways (same task, {a.repeats} repeats) ===')
print(S.to_string(index=False))
hi = null[null.sp_frac_pos >= 0.75]
print(f'\nSecreted-rich pathways only (>=75% of B-prime with a signal peptide; my cutoff, not a standard): n = {len(hi)}')
if len(hi): print(hi[['esm2_AUC', 'baseline_AUC', 'AUC_gain']].describe().loc[['count', '50%', 'min', 'max']].round(3).to_string())
print('\nfull ESM-2 five-metric table for the real ECM and null medians:')
cols = [f'esm2_{k}' for k in ['Sens', 'Spec', 'ACC', 'MCC', 'AUC']]
print(pd.DataFrame({'real ECM': [ref[c] for c in cols], 'null median': null[cols].median().values}, index=['Sens', 'Spec', 'ACC', 'MCC', 'AUC']).round(3).to_string())
