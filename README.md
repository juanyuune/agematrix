# Separating aging evidence from ECM annotation in the plasma proteome

Code for the study "Separating aging evidence from extracellular matrix annotation in the plasma proteome with sequence models under identity-grouped cross-validation".

This is an evaluation study, not a predictor. It asks whether protein sequence (ESM-2 embeddings, in a linear classifier and a multi-scale convolutional network) separates proteins with aging evidence only, ECM annotation only, or both, better than signal peptide, UniProt location, length and amino acid composition, when CD-HIT 40% clusters are kept together in cross-validation. Proteins with neither label (Unlabeled) are never used as negatives and are not scored. No ranking is published.

## Status of this repository

This is a first snapshot of the analysis scripts. It does **not** yet contain:

- the code that cleans the Olink assay list (Supplementary Table 2) and retrieves sequences from UniProt; `build_labels.py` starts from the cleaned list of 2,929 accessions;
- the CD-HIT cluster file, the Pfam table `domains/uniprot_pfam.tsv` and the saved folds; these will be added once their redistribution terms are confirmed. The dataset itself is in `data/` (see `data/DATA_SOURCES.md` for the sources and their licences).

The scripts have not been re-run from a clean checkout of this repository. They are copied as used on the analysis server and still contain its absolute paths (`/srv/jupyterlab/workspace/Fibrosis/...`) in `make_folds.py` and the `run_*.sh` files; change these before running elsewhere. `run_final_controls.sh` also waits for a process ID that only existed on that server. There is no script for stage 2 of the MCNN sweep (the window-size comparison was followed by stage 3 with the winner, windows 8, 16 and 32).

## Scripts (`code/`)

Run from the folder that holds the dataset (copy `data/model_ready_dataset_v6.csv` there; the scripts read `model_ready_dataset_v6.csv` and `by_label/labeled_cdhit40%.clstr` by relative path). The `../code/` paths in the script headers assume a sibling `fasta/` working folder.

| Script | Purpose |
|---|---|
| `esm2_embed_npz.py` | ESM-2 650M mean-pooled embeddings (layer 33; windows of 1,022 residues, stride 512, for longer proteins) |
| `esm2_residue_npy.py` | Per-residue ESM-2 embeddings for the convolutional network |
| `pipeline.py` | Baselines, grouped folds, linear models, metrics, secreted-only analysis |
| `shuffle_control_linear.py` | Shuffled-label control for the linear models |
| `mcnn_grouped_torch.py` | Multi-scale convolutional network (PyTorch) on the same folds |
| `gate_checks.py` | Cross-source transfer and similarity pruning |
| `exp1_exp5.py` | Class B against Overlap, and cluster-bootstrap confidence intervals with paired differences |
| `exp4_family.py`, `exp6_domain_strata.py` | Domain-grouped evaluation and domain strata (exploratory) |
| `exp3_null.py` | Random-pathway control (post hoc): ECM replaced by other Reactome pathways; needs the MSigDB Reactome gene-set file and an HGNC table as inputs |
| `build_labels.py` | Rebuilds the evidence flags (CellAge, replicative-senescence signatures, GenAge, SenMayo, Reactome ECM core and extended) and the four groups from the downloaded resources. Run on the same input files, it gave the same flags and groups as `model_ready_dataset_v6.csv` for all 2,929 proteins (498 Class A, 98 Class B, 38 Overlap, 2,295 Unlabeled; 0 differences). It was written after the analysis to document label construction; the labels used in the analysis came from the dataset file, not from this script |
| `make_folds.py` | Builds the stratified grouped folds (5 folds, 10 repeats, seeds 0 to 9) from the CD-HIT clusters |
| `run_stage1.sh`, `run_stage3.sh`, `run_stage4.sh`, `run_final_controls.sh` | MCNN settings sweeps (windows, filters, hidden units) and the final-configuration controls, all on the same folds as the evaluation |
| `fix_model_role.py` | Corrects a stale descriptive column in the dataset files; does not affect any result |

## Clustering

CD-HIT 4.8.1 at 40% sequence identity on the 634 labeled proteins, run as `cd-hit -c 0.4 -n 2 -g 1 -d 0`. This reproduces the saved cluster file exactly (571 clusters); the default mode (`-g 0`) does not.

## Environment

Python 3.11.15, scikit-learn 1.9.0, PyTorch 2.13.0 (CUDA 13.0 build), NumPy 2.0.2, pandas 2.3.3, SciPy 1.17.1.

## Caveats

- MCNN settings were chosen in stages on the same folds used for evaluation, so MCNN results are optimistic.
- Only one language model (ESM-2, 650M parameters) was evaluated.

## Licence

The code is released under the MIT licence (see `LICENSE`). The licence covers the scripts only. The data resources the labels and features come from keep their own terms, and the ESM-2 weights and the `fair-esm` package are distributed by their authors under their own licence.
