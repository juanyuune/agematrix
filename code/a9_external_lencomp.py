# A9: (1) length and composition of the three external classes in E_matched; (2) a Class A subset matched 1:1 to Class B on log length,
# written in the same format as E_matched_clusters.csv so external_test.py can score it unchanged. Run from the folder that holds external/.
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
AA = 'ACDEFGHIKLMNPQRSTVWY'
u = pd.read_csv('external/human_reviewed.tsv', sep='\t').rename(columns={'Entry': 'uniprot_accession'})
e = pd.read_csv('external/E_matched_clusters.csv').merge(u[['uniprot_accession', 'Sequence']], on='uniprot_accession')
assert len(e) == 432, len(e)
e['loglen'] = np.log(e.Sequence.str.len())
for a in AA: e[a] = e.Sequence.apply(lambda s: s.count(a) / len(s))
A, B = e[e.group == 'Class A'], e[e.group == 'Class B']
print(e.groupby('group').loglen.describe()[['count', 'mean', '50%']].round(3))
print('length A vs B Mann-Whitney P:', mannwhitneyu(A.loglen, B.loglen).pvalue)
p = {a: mannwhitneyu(A[a], B[a]).pvalue for a in AA}; print('composition: residues with P<0.05 (A vs B):', sorted(k for k, v in p.items() if v < 0.05), '| smallest P', round(min(p.values()), 4))
cuts = np.quantile(B.loglen, np.linspace(0, 1, 6)); cuts[0] -= 1; cuts[-1] += 1
rng = np.random.default_rng(0); keep = []
for lo, hi in zip(cuts[:-1], cuts[1:]):
    a = A[(A.loglen > lo) & (A.loglen <= hi)]; nb = ((B.loglen > lo) & (B.loglen <= hi)).sum()
    keep += list(a.sample(min(len(a), nb), random_state=int(rng.integers(1e6))).uniprot_accession)
m = e[e.group.ne('Class A') | e.uniprot_accession.isin(keep)]
print('length-matched set:', m.group.value_counts().to_dict(), '| A vs B length P after matching:',
      mannwhitneyu(m[m.group == 'Class A'].loglen, B.loglen).pvalue)
m[['uniprot_accession', 'group', 'sp', 'cluster']].to_csv('external/E_lenmatched_clusters.csv', index=False)
