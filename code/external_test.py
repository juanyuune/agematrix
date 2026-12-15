"""External test as pre-specified in docs/PROTOCOL_external_test.md (commit 1e183e8); sets built as in docs/EXTERNAL_SET_RECORD.md.

Run from the folder that holds model_ready_dataset_v6.csv and by_label/ (needs pipeline.py on the path; this file adds its own folder):
  python ../code/external_test.py --features esm2_650M_labeled.npz --ext_features external/esm2_650M_E_all.npz \
      --uniprot external/human_reviewed.tsv --sets external/E_matched_clusters.csv external/E_all_clusters.csv --boot 2000 --out external/result

What it does (nothing here is tuned on the external set):
- Trains once on the 634 labeled Olink proteins, with pipeline.clf() (standardize, logistic regression C=0.1, balanced weights):
  ESM2 (650M mean-pooled embedding), SPLC (signal peptide + log length + composition), LOC (UniProt location terms + signal peptide;
  vocabulary fixed on the 634). Also two-class versions trained on the 596 Class A and Class B proteins (suffix _AB), secondary only.
- Scores the external set. H1: three-class MCC of ESM2 minus the better baseline. H2: AUC for Class A versus Class B (Overlap excluded),
  score = P(B) / (P(A) + P(B)) from the three-class models trained once on all 634. The better baseline is the one with the higher point
  estimate on the unresampled set, fixed before the bootstrap.
- Cluster bootstrap (resampling the 40% clusters in the set, --boot draws, seed 0), paired differences on the same resamples. Decision
  intervals for H1 and H2 are the 1.25th to 98.75th percentiles (97.5%, two primary hypotheses); 95% intervals are reported as well.
- Size check: fewer than 50 Class B proteins in E_matched means H1 and H2 are declared uninformative. Overlap (fewer than 30) is not
  analysed as a class contrast; Overlap proteins stay in the three-class MCC and in the per-class AUC, reported without pass or fail.
"""
import os, sys, argparse
import numpy as np, pandas as pd
from sklearn.metrics import matthews_corrcoef, roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

CODE = {'Class A': 0, 'Class B': 1, 'Overlap': 2}


def mcc3(y, p): return matthews_corrcoef(y, p.argmax(1))


def auc_ab(y, p):
    m = y < 2
    t = y[m] == 1
    if t.all() or not t.any(): return np.nan
    return roc_auc_score(t, p[m, 1] / (p[m, 0] + p[m, 1]))


def auc_c(y, p, c):
    t = y == c
    if t.all() or not t.any(): return np.nan
    return roc_auc_score(t, p[:, c])


def auc_macro(y, p):
    v = [auc_c(y, p, c) for c in range(3)]
    return np.nan if np.all(np.isnan(v)) else float(np.nanmean(v))


METRICS = {'MCC3': mcc3, 'AUC_A_vs_B': auc_ab, 'AUC_macro': auc_macro,
           'AUC_A': lambda y, p: auc_c(y, p, 0), 'AUC_B': lambda y, p: auc_c(y, p, 1), 'AUC_Overlap': lambda y, p: auc_c(y, p, 2)}


def evaluate(preds, y, cluster, esm, bases, metrics, boot=2000, seed=0):
    """preds: name -> (n, 3) probabilities. Returns (long table of values, long table of paired differences)."""
    names = [esm] + list(bases)
    point = {n: {m: METRICS[m](y, preds[n]) for m in metrics} for n in names}
    better = {m: max(bases, key=lambda b: -np.inf if np.isnan(point[b][m]) else point[b][m]) for m in metrics}
    uc, inv = np.unique(cluster, return_inverse=True)
    members = [np.where(inv == i)[0] for i in range(len(uc))]
    rng = np.random.default_rng(seed)
    draws = {(n, m): np.full(boot, np.nan) for n in names for m in metrics}
    for b in range(boot):
        idx = np.concatenate([members[i] for i in rng.integers(0, len(uc), len(uc))])
        for n in names:
            for m in metrics:
                draws[(n, m)][b] = METRICS[m](y[idx], preds[n][idx])
    val, dif = [], []
    for m in metrics:
        for n in names:
            d = draws[(n, m)]; d = d[~np.isnan(d)]
            val.append(dict(metric=m, model=n, point=point[n][m], lo95=np.percentile(d, 2.5), hi95=np.percentile(d, 97.5), n_draws=len(d)))
        for b in bases:
            diff = draws[(esm, m)] - draws[(b, m)]; diff = diff[~np.isnan(diff)]
            dif.append(dict(metric=m, comparison=f'{esm} - {b}', is_better_baseline=(b == better[m]), point=point[esm][m] - point[b][m],
                            lo95=np.percentile(diff, 2.5), hi95=np.percentile(diff, 97.5),
                            lo975=np.percentile(diff, 1.25), hi975=np.percentile(diff, 98.75), n_draws=len(diff)))
    return pd.DataFrame(val), pd.DataFrame(dif)


def decide(dif, metric):
    r = dif[(dif.metric == metric) & dif.is_better_baseline].iloc[0]
    return ('PASS' if r.lo975 > 0 else 'NOT PASSED'), r


def main():
    import pipeline as P
    ap = argparse.ArgumentParser()
    ap.add_argument('--features', required=True); ap.add_argument('--ext_features', required=True)
    ap.add_argument('--uniprot', required=True); ap.add_argument('--sets', nargs='+', required=True)
    ap.add_argument('--boot', type=int, default=2000); ap.add_argument('--out', required=True)
    a = ap.parse_args()

    df, lab, y, grp = P.load()
    z = np.load(a.features, allow_pickle=False)
    E_tr = pd.DataFrame(z['X'], index=z['acc']).reindex(lab.uniprot_accession).values
    assert not np.isnan(E_tr).any()
    Xs_tr, sp_tr = P.seq_feats(lab); terms, vocab = P.loc_vocab(lab); Xa_tr = P.ann_feats(lab, terms, vocab, sp_tr)
    feats_tr = {'ESM2': E_tr, 'SPLC': Xs_tr, 'LOC': Xa_tr}
    m3 = {k: P.clf().fit(X, y) for k, X in feats_tr.items()}
    ab = y < 2
    m2 = {k: P.clf().fit(X[ab], y[ab]) for k, X in feats_tr.items()}

    u = pd.read_csv(a.uniprot, sep='\t').rename(columns={'Entry': 'uniprot_accession'})
    ze = np.load(a.ext_features, allow_pickle=False)
    Eext = pd.DataFrame(ze['X'], index=ze['acc'])
    summary = []
    for path in a.sets:
        name = os.path.basename(path).replace('_clusters.csv', '')
        s = pd.read_csv(path).merge(u[['uniprot_accession', 'Sequence', 'Length', 'Subcellular location [CC]']], on='uniprot_accession', how='left')
        assert s.Sequence.notna().all() and s.uniprot_accession.isin(Eext.index).all()
        d = pd.DataFrame({'sequence': s.Sequence, 'length_aa': s.Length, 'signal_peptide': np.where(s.sp, 'Yes', 'No'),
                          'subcellular_location': s['Subcellular location [CC]'].fillna('')})
        Xs, sp = P.seq_feats(d); Xa = P.ann_feats(d, terms, vocab, sp)
        feats = {'ESM2': Eext.loc[s.uniprot_accession].values, 'SPLC': Xs, 'LOC': Xa}
        yy = s.group.map(CODE).values; cl = s.cluster.values
        preds = {k: m3[k].predict_proba(feats[k]) for k in feats}
        for k in feats:
            p = m2[k].predict_proba(feats[k])[:, 1]
            preds[k + '_AB'] = np.column_stack([1 - p, p, np.zeros(len(p))])
        pd.DataFrame({'uniprot_accession': s.uniprot_accession, 'group': s.group, 'cluster': cl,
                      **{f'{k}_p{c}': v[:, c] for k, v in preds.items() for c in range(3)}}).to_csv(f'{a.out}_{name}_predictions.csv', index=False)
        n = {g: int((s.group == g).sum()) for g in CODE}
        print(f'\n===== {name}: {len(s)} proteins, {s.cluster.nunique()} clusters, {n} =====')
        v1, d1 = evaluate(preds, yy, cl, 'ESM2', ['SPLC', 'LOC'], list(METRICS), a.boot)
        v2, d2 = evaluate(preds, yy, cl, 'ESM2_AB', ['SPLC_AB', 'LOC_AB'], ['AUC_A_vs_B'], a.boot)
        V = pd.concat([v1, v2]); D = pd.concat([d1, d2])
        V.to_csv(f'{a.out}_{name}_values.csv', index=False); D.to_csv(f'{a.out}_{name}_differences.csv', index=False)
        pd.set_option('display.width', 200)
        print(V.round(3).to_string(index=False)); print(D.round(3).to_string(index=False))
        if name == 'E_matched':
            if n['Class B'] < 50:
                print('\nSIZE CHECK: fewer than 50 Class B proteins: H1 and H2 uninformative')
            else:
                for h, mt in (('H1', 'MCC3'), ('H2', 'AUC_A_vs_B')):
                    res, r = decide(d1, mt)
                    print(f'\n{h} ({mt}), ESM2 minus better baseline ({r.comparison}): difference {r["point"]:.3f}, '
                          f'97.5% interval [{r.lo975:.3f}, {r.hi975:.3f}] -> {res}')
            if n['Overlap'] < 30: print('Overlap fewer than 30: Overlap contrast not analysed (per-class Overlap AUC above is descriptive only)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
