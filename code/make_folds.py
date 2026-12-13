import re, os
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

D = "/srv/jupyterlab/workspace/Fibrosis/fasta/by_label"
CLSTR = f"{D}/labeled_cdhit40%.clstr"
lab = pd.read_csv(f"{D}/labels_634.csv")

cl, cid = {}, -1
for line in open(CLSTR):
    if line.startswith(">Cluster"):
        cid += 1
    else:
        m = re.search(r">([^|]+)\|", line)
        if m:
            cl[m.group(1)] = cid
lab["cluster"] = lab["uniprot_accession"].map(cl)

print("clusters:", lab["cluster"].nunique(), "(expected 571)")
print("proteins without a cluster:", lab["cluster"].isna().sum(), "(expected 0)")
print("largest cluster:", lab["cluster"].value_counts().max(), "(expected 7)")
assert lab["cluster"].notna().all()

rows = []
for seed in range(10):
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    for fold, (tr, te) in enumerate(sgkf.split(lab, lab["group"], groups=lab["cluster"])):
        assert not set(lab.cluster.iloc[tr]) & set(lab.cluster.iloc[te]), "cluster leak"
        for i in te:
            rows.append((seed, fold, lab.uniprot_accession.iloc[i]))
folds = pd.DataFrame(rows, columns=["repeat", "fold", "uniprot_accession"])
folds.to_csv(f"{D}/folds_5x10.csv", index=False)

t = folds[folds.repeat == 0].merge(lab, on="uniprot_accession")
print(t.groupby(["fold", "group"]).size().unstack())
