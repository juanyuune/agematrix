"""exp10 (post hoc): external comparison restricted to proteins that carry >=1 Pfam domain
from the training vocabulary. Tests whether the all-zero Pfam vectors of the other proteins
explain ESM-2's AUC edge over the Pfam models. Run from the fasta folder:
  python ../code/exp10_shared_domain.py
"""
import os, sys, argparse, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, os.getcwd())
import pipeline as P

ap = argparse.ArgumentParser()
ap.add_argument('--uniprot', default='external/human_reviewed.tsv')
ap.add_argument('--pfam_train', default='../domains/uniprot_pfam.tsv')
ap.add_argument('--pfam_ext', default='external/pfam_reviewed.tsv')
ap.add_argument('--sets', nargs='+', default=['E_matched', 'E_all'])
ap.add_argument('--boot', type=int, default=2000)
ap.add_argument('--out', default='external/exp10')
a = ap.parse_args()

path = os.path.abspath('../code/external_test.py')
src = open(path).read().split('\ndef main():')[0]
ns = {'__file__': path}
exec(src, ns)
evaluate, METRICS, CODE = ns['evaluate'], ns['METRICS'], ns['CODE']

df, lab, y, grp = P.load()
y = np.asarray(y)
assert list(np.bincount(y)) == [498, 98, 38]
Xs_tr, sp_tr = P.seq_feats(lab)

def pfam_dict(p):
    pf = pd.read_csv(p, sep='\t'); pf.columns = ['Entry', 'Pfam']
    return {e: set(str(s).replace(' ', '').split(';')) - {''} for e, s in zip(pf.Entry, pf.Pfam.fillna(''))}

dom_tr = pfam_dict(a.pfam_train)
prot_dom = [dom_tr.get(c, dom_tr.get(o, set())) for c, o in zip(lab.uniprot_current, lab.uniprot_accession)]
dvocab = sorted(set().union(*prot_dom)); col = {d: i for i, d in enumerate(dvocab)}

def multihot(doms):
    M = np.zeros((len(doms), len(dvocab)))
    for i, d in enumerate(doms):
        for x in d:
            if x in col: M[i, col[x]] = 1
    return M

D_tr = multihot(prot_dom)
feats_tr = {'PFAM': D_tr, 'SPLC_PFAM': np.hstack([np.asarray(Xs_tr, float), D_tr])}
m3 = {k: P.clf().fit(X, y) for k, X in feats_tr.items()}
ab = y < 2
m2 = {k: P.clf().fit(X[ab], y[ab]) for k, X in feats_tr.items()}

u = pd.read_csv(a.uniprot, sep='\t').rename(columns={'Entry': 'uniprot_accession'})
dom_ex = pfam_dict(a.pfam_ext)
pd.set_option('display.width', 220)
use = ['MCC3', 'AUC_A_vs_B', 'AUC_A', 'AUC_B']          # Overlap left out: too few proteins in the subset

for name in a.sets:
    s = pd.read_csv(f'external/{name}_clusters.csv').merge(
        u[['uniprot_accession', 'Sequence', 'Length', 'Subcellular location [CC]']], on='uniprot_accession', how='left')
    pr = pd.read_csv(f'external/result_{name}_predictions.csv')
    assert (s.uniprot_accession.values == pr.uniprot_accession.values).all()
    d = pd.DataFrame({'sequence': s.Sequence, 'length_aa': s.Length, 'signal_peptide': np.where(s.sp, 'Yes', 'No'),
                      'subcellular_location': s['Subcellular location [CC]'].fillna('')})
    Xs, sp = P.seq_feats(d)
    doms = [dom_ex.get(acc, set()) for acc in s.uniprot_accession]
    D = multihot(doms)
    shared = D.sum(1) > 0
    feats = {'PFAM': D, 'SPLC_PFAM': np.hstack([np.asarray(Xs, float), D])}
    preds = {k: pr[[f'{k}_p0', f'{k}_p1', f'{k}_p2']].values for k in ['ESM2', 'SPLC', 'LOC', 'ESM2_AB', 'SPLC_AB', 'LOC_AB']}
    for k in feats:
        preds[k] = m3[k].predict_proba(feats[k])
        p = m2[k].predict_proba(feats[k])[:, 1]
        preds[k + '_AB'] = np.column_stack([1 - p, p, np.zeros(len(p))])
    yy = s.group.map(CODE).values; cl = s.cluster.values
    sub = {k: v[shared] for k, v in preds.items()}
    ys, cs = yy[shared], cl[shared]
    n = {g: int(((s.group == g) & shared).sum()) for g in CODE}
    print(f'\n===== {name}, shared-domain subset: {int(shared.sum())} of {len(s)} proteins, {len(set(cs))} clusters, {n} =====')
    v1, d1 = evaluate(sub, ys, cs, 'ESM2', ['SPLC', 'LOC', 'PFAM', 'SPLC_PFAM'], use, a.boot)
    v2, d2 = evaluate(sub, ys, cs, 'ESM2_AB', ['SPLC_AB', 'LOC_AB', 'PFAM_AB', 'SPLC_PFAM_AB'], ['AUC_A_vs_B'], a.boot)
    V = pd.concat([v1, v2]); Dd = pd.concat([d1, d2])
    V.to_csv(f'{a.out}_{name}_values.csv', index=False); Dd.to_csv(f'{a.out}_{name}_differences.csv', index=False)
    print('--- values (95% cluster bootstrap) ---')
    print(V.round(3)[['metric', 'model', 'point', 'lo95', 'hi95']].to_string(index=False))
    print('--- ESM-2 minus each baseline; 97.5% interval = lo975/hi975 ---')
    print(Dd.round(3)[['metric', 'comparison', 'point', 'lo95', 'hi95', 'lo975', 'hi975']].to_string(index=False))
print('\nwritten to', a.out + '_*')
