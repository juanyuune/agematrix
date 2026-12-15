"""Exploratory, post hoc: does the external ESM-2 advantage depend on Pfam domains shared with the training set?
Defined on 15 December 2026, after the primary external result was known, and before this analysis was run. No pass or fail.

Uses the predictions that code/external_test.py already saved for E_matched (no model is refitted). Follows exp6_domain_strata.py:
a Pfam domain is retained when at most --max_domain_size of the 634 labeled Olink proteins carry it. For every external protein the
number of the 634 proteins that share at least one retained domain with it is counted, and external proteins are split into strata by
that number (--cuts 1 6 gives 0 / 1 to 5 / 6 or more). Inside each stratum the paired cluster bootstrap of external_test.evaluate
compares ESM-2 with the better baseline (three-class MCC and Class A versus Class B AUC). A stratum with fewer than --min_class proteins
in Class A or in Class B is reported as too small to interpret. The limits (20; cut-points 1 and 6; 20 proteins) are choices carried over
from exp6 or made here, and are arbitrary. Proteins with no Pfam entry fall in the first stratum, and their number is printed.

  python ../code/external_domain_strata.py --pred external/result_E_matched_predictions.csv --pfam external/pfam_reviewed.tsv \
      --dataset model_ready_dataset_v6.csv --boot 2000 --out external/domain
"""
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import external_test as E

ap = argparse.ArgumentParser()
ap.add_argument('--pred', required=True); ap.add_argument('--pfam', required=True); ap.add_argument('--dataset', required=True)
ap.add_argument('--max_domain_size', type=int, default=20); ap.add_argument('--cuts', type=int, nargs='+', default=[1, 6])
ap.add_argument('--min_class', type=int, default=20); ap.add_argument('--boot', type=int, default=2000); ap.add_argument('--out', required=True)
a = ap.parse_args()

pf = pd.read_csv(a.pfam, sep='\t'); pf.columns = ['Entry', 'Pfam']
dom = {e: set(str(s).replace(' ', '').split(';')) - {'', 'nan'} for e, s in zip(pf.Entry, pf.Pfam.fillna(''))}
ds = pd.read_csv(a.dataset); tr = ds[ds.group != 'Unlabeled'].uniprot_accession.tolist()
size = {}
for t in tr:
    for dd in dom.get(t, ()): size.setdefault(dd, set()).add(t)
retained = {dd: ts for dd, ts in size.items() if len(ts) <= a.max_domain_size}
print(f'training proteins {len(tr)}; Pfam domains in them {len(size)}; retained (carried by at most {a.max_domain_size}) {len(retained)}')

P = pd.read_csv(a.pred)
cnt = np.array([len(set().union(*[retained[dd] for dd in dom.get(x, ()) if dd in retained])) if any(dd in retained for dd in dom.get(x, ())) else 0
                for x in P.uniprot_accession])
nopfam = np.array([len(dom.get(x, ())) == 0 for x in P.uniprot_accession])
cuts = np.array(a.cuts); stratum = np.digitize(cnt, cuts)
labels = [f'0 relatives'] + [f'{cuts[i]} to {cuts[i + 1] - 1} relatives' for i in range(len(cuts) - 1)] + [f'{cuts[-1]} or more relatives']
print(f'external proteins {len(P)}; with no Pfam entry {int(nopfam.sum())}')
CODE = {'Class A': 0, 'Class B': 1, 'Overlap': 2}
y = P.group.map(CODE).values; cl = P.cluster.values
preds = {k: P[[f'{k}_p0', f'{k}_p1', f'{k}_p2']].values for k in ('ESM2', 'SPLC', 'LOC')}
rows = []
pd.set_option('display.width', 200)
for s in range(len(labels)):
    m = stratum == s; n = {g: int((P.group[m] == g).sum()) for g in CODE}
    print(f'\n== stratum {s}: {labels[s]} == n = {int(m.sum())} {n}; no Pfam entry: {int(nopfam[m].sum())}')
    if n['Class A'] < a.min_class or n['Class B'] < a.min_class:
        print('   too few Class A or Class B proteins to interpret'); rows.append(dict(stratum=labels[s], n=int(m.sum()), **{f'n_{k}': v for k, v in n.items()}, note='too small')); continue
    V, D = E.evaluate({k: v[m] for k, v in preds.items()}, y[m], cl[m], 'ESM2', ['SPLC', 'LOC'], ['MCC3', 'AUC_A_vs_B'], boot=a.boot)
    print(V.round(3).to_string(index=False)); print(D.round(3).to_string(index=False))
    for r in D[D.is_better_baseline].itertuples():
        rows.append(dict(stratum=labels[s], n=int(m.sum()), **{f'n_{k}': v for k, v in n.items()}, metric=r.metric, comparison=r.comparison,
                         diff=r.point, lo95=r.lo95, hi95=r.hi95, note=''))
pd.DataFrame(rows).to_csv(a.out + '_strata.csv', index=False)
