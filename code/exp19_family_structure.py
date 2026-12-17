import os, sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore'); sys.path.insert(0, os.getcwd())
import pipeline as P
df, lab, y, grp = P.load(); y = np.asarray(y); grp = np.asarray(grp); n = len(y)
pf = pd.read_csv('../domains/uniprot_pfam.tsv', sep='\t'); pf.columns = ['Entry', 'Pfam']
dom = {e: set(str(s).replace(' ', '').split(';')) - {''} for e, s in zip(pf.Entry, pf.Pfam.fillna(''))}
prot_dom = [dom.get(c, dom.get(o, set())) for c, o in zip(lab.uniprot_current, lab.uniprot_accession)]
cnt = pd.Series([d for s in prot_dom for d in s]).value_counts()
print('proteins with no Pfam domain:', sum(1 for s in prot_dom if not s))
def comps(k, use_grp):
    par = list(range(n))
    def f(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    keep = set(cnt.index) if k is None else set(cnt[cnt <= k].index); first = {}
    for i, s in enumerate(prot_dom):
        for key in [('d', d) for d in s if d in keep] + ([('g', grp[i])] if use_grp else []):
            if key in first: par[f(i)] = f(first[key])
            else: first[key] = i
    return np.array([f(i) for i in range(n)])
for k in (None, 20, 10, 5):
    for ug in (False, True):
        c = comps(k, ug); u, ct = np.unique(c, return_counts=True); m = c == u[ct.argmax()]
        print(f'cutoff {k}, with CD-HIT link {ug}: components {len(u)}, largest {m.sum()}, A/B/Overlap in largest {np.bincount(y[m], minlength=3).tolist()}, second largest {np.sort(ct)[-2]}')
