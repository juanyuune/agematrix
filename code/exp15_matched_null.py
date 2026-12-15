"""exp15 (post hoc): ECM against secretion-matched pathways. Reads <out>_pathway_null.csv and <out>_summary.csv written by exp3_null.py.
  python ../code/exp15_matched_null.py exp3m"""
import sys, pandas as pd
from scipy.stats import spearmanr
out = sys.argv[1] if len(sys.argv) > 1 else 'exp3m'
N = pd.read_csv(f'{out}_pathway_null.csv'); R = pd.read_csv(f'{out}_summary.csv').set_index('statistic')['real ECM']
print(f'{len(N)} pathways; real ECM ESM-2 AUC {R.esm2_AUC}, baseline AUC {R.baseline_AUC}, gain {R.AUC_gain}; ECM signal peptide fraction 0.939')
for col in ['esm2_AUC', 'baseline_AUC', 'AUC_gain', 'esm2_MCC', 'MCC_gain']:
    r, p = spearmanr(N.sp_frac_pos, N[col]); print(f'all pathways: {col} vs signal peptide fraction, Spearman {r:.2f} (P {p:.3g})')
for cut in (0.75, 0.60):
    M = N[N.sp_frac_pos >= cut]; print(f'\n=== signal peptide fraction >= {cut}: {len(M)} pathways (median positives {M.n_pos.median():.0f}) ===')
    for col in ['esm2_AUC', 'baseline_AUC', 'AUC_gain', 'esm2_MCC', 'MCC_gain']:
        v = R[col]; rank = 1 + (M[col] > v).sum(); p = (1 + (M[col] >= v).sum()) / (1 + len(M))
        print(f'{col}: ECM {v:.3f}, matched median {M[col].median():.3f}, max {M[col].max():.3f}, rank {rank} of {len(M)+1}, empirical P {p:.3f}')
    print(M[['set', 'n_pos', 'sp_frac_pos', 'esm2_AUC', 'baseline_AUC', 'AUC_gain']].sort_values('esm2_AUC', ascending=False).round(3).to_string(index=False))
