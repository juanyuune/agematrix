import numpy as np, pandas as pd
from sklearn.metrics import matthews_corrcoef as mcc, roc_auc_score as auc
z = np.load('oof_main_lr.npz', allow_pickle=True); y = z['y'].astype(int); acc = z['acc']
h = pd.read_csv('crossfold_hits.csv'); idx = {a: i for i, a in enumerate(acc)}
reps = sorted(pd.read_csv('by_label/folds_5x10_long.csv').repeat.unique()); print('repeats', reps)
def run(name, mode):
    r = []
    for k, rep in enumerate(reps):
        keep = np.ones(len(y), bool)
        if mode == 'instances': keep[[idx[a] for a in h[h.repeat == rep].uniprot_accession]] = False
        if mode == 'proteins': keep[[idx[a] for a in h.uniprot_accession.unique()]] = False
        P, yy = z[name][k][keep], y[keep]
        r.append((mcc(yy, P.argmax(1)), np.mean([auc(yy == c, P[:, c]) for c in range(3)]), auc(yy == 1, P[:, 1])))
    return np.array(r).mean(0), keep.sum()
for mode in ('all', 'instances', 'proteins'):
    e, n = run('ESM2', mode); s, _ = run('SPLC', mode)
    print(f'{mode:10s} n~{n}  MCC {e[0]:.3f} vs {s[0]:.3f} (diff {e[0]-s[0]:.3f}) | macro AUC {e[1]:.3f} vs {s[1]:.3f} | ClassB AUC {e[2]:.3f} vs {s[2]:.3f}')
