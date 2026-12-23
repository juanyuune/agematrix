# Cross-validation splits

`folds_5x10.csv` is the wide fold table the models read: one row for each of the 634 labeled proteins (UniProt
accession), its label group (Class A 498, Class B 98, Overlap 38), its CD-HIT cluster number, and the fold (0 to 4)
it was assigned in each of the ten repeats (`fold_seed0` to `fold_seed9`). All members of a cluster share one fold in
every repeat. It has the same columns as the file that `python code/pipeline.py baselines` writes. It contains no
sequences.

The cluster numbers come from the CD-HIT file `data/by_label/labeled_cdhit40%.clstr` (571 clusters, 40% identity;
command line in the main README). `code/make_folds.py` writes the same assignment in long format
(`folds_5x10_long.csv`).

Checked on 23 December 2026 against the cluster file in this repository: 634 unique accessions; the cluster
number of every protein matches its cluster in the .clstr file; no cluster is split across folds in any repeat. This
table was not regenerated from a clean checkout for this check.

Accessions are UniProt identifiers (CC BY 4.0, see ../../DATA_LICENSES.md).
