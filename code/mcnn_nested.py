"""MCNN with nested cross-validation: the architecture is chosen INSIDE each outer training set, so the outer-fold scores are not
optimistic from tuning on the evaluation folds (the main MCNN result in the paper was tuned on the same folds it is scored on).

Run from the working folder (the one that holds pipeline.py, the dataset, by_label/ and the per-residue embeddings):
  python ../code/mcnn_nested.py --emb esm2_res_634 --repeats 3 --out mcnn_nested
  python ../code/mcnn_nested.py --emb esm2_res_634 --repeats 10 --out mcnn_nested_10      # 3x slower than 3 repeats

Outer folds: the same cluster-grouped folds as everywhere else (pipeline.make_folds, seeds 0 to repeats-1).
Inner selection: for every candidate configuration, 3-fold cluster-grouped cross-validation inside the outer training set
(StratifiedGroupKFold, seed 1000*repeat+outer fold); the configuration with the highest 3-class MCC on the pooled inner predictions is
refit on the whole outer training set and scored on the outer test fold. Ties go to the earlier candidate in the list.
Candidates: every combination of --windows (groups separated by ';', sizes by ',') and --filters, with --hidden fixed. Epochs, batch size,
dropout 0.7, L2 1e-3 on the last layer, Adam 1e-3 and class weights from the training data as in mcnn_grouped_torch.py.
Writes oof_repeat<s>.npy (same format as mcnn_grouped_torch.py), nested_metrics.csv (per repeat), nested_choices.csv (the configuration
chosen in each outer fold) and prints the mean and SD of the 3-class MCC over repeats.
Cost: (candidates x 3 + 1) trainings per outer fold, i.e. 19 for the default six candidates; 5 folds x repeats of those.
"""
import os, sys, argparse, itertools, numpy as np, pandas as pd, torch, torch.nn as nn, torch.nn.functional as F
sys.path.insert(0, os.getcwd())
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score, matthews_corrcoef, confusion_matrix
from sklearn.utils.class_weight import compute_class_weight
import pipeline as P

ap = argparse.ArgumentParser()
ap.add_argument('--emb', required=True); ap.add_argument('--out', required=True)
ap.add_argument('--repeats', type=int, default=3)
ap.add_argument('--windows', default='16;8,16;8,16,32'); ap.add_argument('--filters', type=int, nargs='+', default=[128, 256])
ap.add_argument('--hidden', type=int, default=500); ap.add_argument('--epochs', type=int, default=20); ap.add_argument('--batch_size', type=int, default=32)
ap.add_argument('--inner_splits', type=int, default=3)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
dev = torch.device('cuda' if torch.cuda.is_available() else 'cpu'); print('device', dev)
CANDS = [(tuple(int(w) for w in g.split(',')), nf) for g in a.windows.split(';') for nf in a.filters]
print('candidates (windows, filters):', CANDS)

df, lab, y, grp = P.load()
accs = open(a.emb + '_acc.txt').read().split(); idx = {k: i for i, k in enumerate(accs)}
X = np.load(a.emb + '.npy', mmap_mode='r'); X = np.asarray(X[np.array([idx[k] for k in lab.uniprot_accession])])
folds = P.make_folds(y, grp, range(a.repeats))
if os.path.exists('folds_5x10.csv'):
    ff = pd.read_csv('folds_5x10.csv').set_index('accession').reindex(lab.uniprot_accession)
    for s in range(a.repeats): assert (ff[f'fold_seed{s}'].values == folds[s]).all(), 'folds differ from folds_5x10.csv'
print('proteins', len(y), '| array', X.shape, '| class counts', np.bincount(y))
Xg = torch.from_numpy(X).to(dev); yg = torch.from_numpy(y).long().to(dev); D = X.shape[2]
NAMES = ['Class A', 'Class B', 'Overlap']; M = ['Sens', 'Spec', 'ACC', 'MCC', 'AUC']

class MCNN(nn.Module):
    def __init__(s, D, ws, nf, nh):
        super().__init__()
        s.convs = nn.ModuleList([nn.Conv1d(D, nf, w) for w in ws])
        s.fc1 = nn.Linear(nf * len(ws), nh); s.fc2 = nn.Linear(nh, 3); s.drop = nn.Dropout(0.7)
        for m in list(s.convs) + [s.fc1]: nn.init.xavier_uniform_(m.weight); nn.init.constant_(m.bias, 0.1)
        nn.init.xavier_uniform_(s.fc2.weight); nn.init.zeros_(s.fc2.bias)
    def forward(s, x):
        x = x.transpose(1, 2)
        h = torch.cat([F.relu(c(x)).amax(dim=2) for c in s.convs], dim=1)
        return s.fc2(F.relu(s.fc1(s.drop(h))))

def fit_predict(tr, te, ws, nf, seed):
    """Train on indices tr, return class probabilities for indices te."""
    ytr = y[tr]
    cw = torch.tensor(compute_class_weight('balanced', classes=np.array([0, 1, 2]), y=ytr), dtype=torch.float32, device=dev)
    torch.manual_seed(seed); rs = np.random.RandomState(seed)
    model = MCNN(D, ws, nf, a.hidden).to(dev); opt = torch.optim.Adam(model.parameters(), lr=1e-3, eps=1e-7)
    trt = torch.from_numpy(tr).to(dev); ytrt = torch.from_numpy(ytr).long().to(dev)
    for ep in range(a.epochs):
        model.train(); perm = rs.permutation(len(tr))
        for i in range(0, len(tr), a.batch_size):
            b = torch.from_numpy(perm[i:i + a.batch_size]).to(dev)
            xb = Xg[trt[b]].float(); yb = ytrt[b]
            loss = (cw[yb] * F.cross_entropy(model(xb), yb, reduction='none')).mean() + 1e-3 * model.fc2.weight.pow(2).sum()
            opt.zero_grad(); loss.backward(); opt.step()
    model.eval(); out = []; tet = torch.from_numpy(te).to(dev)
    with torch.no_grad():
        for i in range(0, len(te), a.batch_size): out.append(F.softmax(model(Xg[tet[i:i + a.batch_size]].float()), 1).cpu().numpy())
    del model, opt; torch.cuda.empty_cache()
    return np.vstack(out)

def five(yt, score, call):
    tn, fp, fn, tp = confusion_matrix(yt, call, labels=[False, True]).ravel()
    return [tp/(tp+fn), tn/(tn+fp), (tp+tn)/len(yt), matthews_corrcoef(yt, call), roc_auc_score(yt, score)]

rows, choices = [], []
for s, f in folds.items():
    oof = np.zeros((len(y), 3))
    for k in range(P.N_SPLITS):
        tr, te = np.where(f != k)[0], np.where(f == k)[0]
        inner = list(StratifiedGroupKFold(a.inner_splits, shuffle=True, random_state=1000 * s + k).split(np.zeros(len(tr)), y[tr], grp[tr]))
        scores = []
        for ci, (ws, nf) in enumerate(CANDS):
            pooled = np.zeros((len(tr), 3))
            for j, (itr, ite) in enumerate(inner):
                pooled[ite] = fit_predict(tr[itr], tr[ite], ws, nf, 7919 * s + 101 * k + 11 * j + ci)
            scores.append(matthews_corrcoef(y[tr], pooled.argmax(1)))
        best = int(np.argmax(scores)); ws, nf = CANDS[best]
        oof[te] = fit_predict(tr, te, ws, nf, 1000 * s + k)
        choices.append([s, k, ','.join(map(str, ws)), nf, round(scores[best], 3)] + [round(v, 3) for v in scores])
        print(f'repeat {s} outer fold {k}: chose windows {ws} filters {nf} (inner MCC {scores[best]:.3f})', flush=True)
    np.save(os.path.join(a.out, f'oof_repeat{s}.npy'), oof)
    pred = oof.argmax(1); per = []
    for c in range(3):
        per.append(five(y == c, oof[:, c], pred == c)); rows.append([NAMES[c], s] + per[-1])
    rows.append(['3-class (macro)', s, np.mean([q[0] for q in per]), np.mean([q[1] for q in per]), (pred == y).mean(),
                 matthews_corrcoef(y, pred), np.mean([q[4] for q in per])])
R = pd.DataFrame(rows, columns=['class', 'repeat'] + M); R.to_csv(os.path.join(a.out, 'nested_metrics.csv'), index=False)
pd.DataFrame(choices, columns=['repeat', 'outer_fold', 'windows', 'filters', 'inner_MCC'] + [f'cand{i}_{",".join(map(str, w))}x{n}' for i, (w, n) in enumerate(CANDS)]) \
  .to_csv(os.path.join(a.out, 'nested_choices.csv'), index=False)
t = R[R['class'] == '3-class (macro)']['MCC']
print(f'\nNested MCNN, 3-class MCC over {a.repeats} repeats: mean {t.mean():.3f}, SD {t.std():.3f}')
g = R.groupby('class', sort=False)[M]; print(g.mean().round(3).to_string())
