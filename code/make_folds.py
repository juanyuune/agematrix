"""Rebuild the stratified, cluster-grouped folds (5 folds, 10 repeats, seeds 0 to 9) and write them in long format.

Usage:
    python code/make_folds.py --data data/model_ready_dataset_v6.csv --clstr data/by_label/labeled_cdhit40%.clstr --out folds_5x10_long.csv

The labeled proteins are taken from the dataset in file order, as in pipeline.py, and the folds are checked against
pipeline.make_folds so that both give the same assignment. (The MCNN scripts read the wide file folds_5x10.csv
that `pipeline.py baselines` writes.)
"""
import argparse
import os
import re
import sys

import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--data", default="data/model_ready_dataset_v6.csv")
ap.add_argument("--clstr", default="data/by_label/labeled_cdhit40%.clstr")
ap.add_argument("--out", default="folds_5x10_long.csv")
a = ap.parse_args()

df = pd.read_csv(a.data, keep_default_na=False)
lab = df[df["group"].isin(P.CLS)].reset_index(drop=True)

cl, cid = {}, -1
with open(a.clstr) as fh:
    for line in fh:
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

y = lab["group"].map(P.CLS).values
ref = P.make_folds(y, lab["cluster"].astype(int).values, range(10))
rows = []
for seed in range(10):
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    for fold, (tr, te) in enumerate(sgkf.split(lab, lab["group"], groups=lab["cluster"])):
        assert not set(lab.cluster.iloc[tr]) & set(lab.cluster.iloc[te]), "cluster leak"
        assert (ref[seed][te] == fold).all(), "folds differ from pipeline.make_folds"
        for i in te:
            rows.append((seed, fold, lab.uniprot_accession.iloc[i]))
folds = pd.DataFrame(rows, columns=["repeat", "fold", "uniprot_accession"])
folds.to_csv(a.out, index=False)

t = folds[folds.repeat == 0].merge(lab, on="uniprot_accession")
print(t.groupby(["fold", "group"]).size().unstack())
