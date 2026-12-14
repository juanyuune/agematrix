"""Checks on the CD-HIT cluster file and the cluster-grouped folds."""
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pipeline as P

ROOT = Path(__file__).resolve().parent.parent
CLSTR = ROOT / "data" / "by_label" / "labeled_cdhit40%.clstr"


def read_clusters():
    cl, cid = {}, -1
    for line in open(CLSTR):
        if line.startswith(">Cluster"):
            cid += 1
        else:
            m = re.search(r">([^|]+)\|(\w+)", line)
            cl[m.group(1)] = (cid, m.group(2))
    return cl


def test_cluster_file_matches_labeled_set():
    d = pd.read_csv(ROOT / "data" / "model_ready_dataset_v6.csv", dtype=str, keep_default_na=False)
    lab = d[d.group != "Unlabeled"]
    cl = read_clusters()
    assert set(cl) == set(lab.uniprot_accession) and len(cl) == 634
    sizes = Counter(c for c, _ in cl.values())
    assert len(sizes) == 571 and max(sizes.values()) == 7
    mixed = sum(1 for c in sizes if len({g for k, g in cl.values() if k == c}) > 1)
    assert mixed == 11


def test_folds_keep_clusters_together_in_every_repeat():
    P.CLSTR = str(CLSTR)
    P.DATA = str(ROOT / "data" / "model_ready_dataset_v6.csv")
    df, lab, y, grp = P.load()
    folds = P.make_folds(y, grp, range(10))
    for s, f in folds.items():
        assert set(np.unique(f)) == {0, 1, 2, 3, 4}
        for c in np.unique(grp):
            assert len(set(f[grp == c])) == 1, f"cluster {c} split in repeat {s}"
        counts = np.bincount(f)
        assert counts.min() >= 120 and counts.max() <= 135   # 634 proteins over 5 folds
