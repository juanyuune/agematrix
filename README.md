# Separating aging evidence from ECM annotation in the plasma proteome

Code for the study "Separating aging evidence from extracellular matrix annotation in the plasma proteome with sequence models under identity-grouped cross-validation".

This is an evaluation study, not a predictor. It asks whether protein sequence (ESM-2 embeddings, in a linear classifier and a multi-scale convolutional network) separates proteins with aging evidence only, ECM annotation only, or both, better than signal peptide, UniProt location, length and amino acid composition, when CD-HIT 40% clusters are kept together in cross-validation. Proteins with neither label (Unlabeled) are never used as negatives and are not scored. No ranking is published.

## Status of this repository

The dataset, the labeling script, the CD-HIT cluster file and the analysis scripts are here. Not included:

- the code that cleans the Olink assay list (Supplementary Table 2) and retrieves sequences from UniProt; `build_labels.py` starts from the cleaned list of 2,929 accessions;
- the saved external predictions, the ESM-2 embedding files, the UniProt downloads (`human_reviewed.tsv`, `pfam_reviewed.tsv`, `study_depth.tsv` written by `exp14_download_depth.py`) and the output files of the `exp3_null.py` rerun read by `exp15`. Released instead: the Pfam table (`data/domains/uniprot_pfam.tsv`), the external cluster and result tables (`data/external/`), the pathway-control result tables (`data/pathway_controls/`) and the wide fold table (`data/splits/folds_5x10.csv`). The scripts read these under the server layout (`../domains/`, `external/`), so copy them there or pass the paths;
- the scripts that produced the supplementary tables and Figures 1 to 5, and the per-fold predictions;
- the single-window MCNN sweep (stage 1 of Supplementary Table 11), which was run by hand. `code/run_single_windows_reconstructed.sh` is a reconstruction from the table note, not the original command.

The scripts were copied from the analysis server and the server paths have been replaced by arguments or by the `FASTA_DIR` variable. Labels, clusters and folds were re-checked from this repository (the tests below and `code/build_labels.py`); the full model runs were not repeated from a clean checkout, because they need the GPU server and ESM-2 weights.

## Workflow

```
pip install -r requirements.txt            # full set; requirements-test.txt is enough for the tests
python code/prepare_inputs.py --outdir work          # writes work/by_label/labeled_634.fasta and work/model_ready_sequences_v6.fasta
```

1. Clustering (needs CD-HIT 4.8.1): `cd-hit -i work/by_label/labeled_634.fasta -o work/by_label/labeled_cdhit40% -c 0.4 -n 2 -g 1 -d 0`. The cluster file used in the paper is `data/by_label/labeled_cdhit40%.clstr` (571 clusters; membership was reproduced with these options on the analysis server).
2. Folds: `python code/make_folds.py` checks the cluster file against the dataset and writes the long-format fold table; `python code/pipeline.py baselines` writes the wide `folds_5x10.csv` that the MCNN reads.
3. Embeddings (GPU advised): `esm2_embed_npz.py` for the linear models and `esm2_residue_npy.py` for the MCNN.
4. Models and controls: `pipeline.py`, `mcnn_grouped_torch.py`, the `run_*.sh` scripts and the `exp*.py` scripts, as in the table below. Scripts are written to run from a working folder (`FASTA_DIR`) that holds `pipeline.py`, the dataset, `by_label/` and the embeddings.
5. Labels only: `python code/build_labels.py --proteins <csv with uniprot_accession> --hgnc hgnc_complete_set.txt --cellage cellage3.tsv --signatures signatures1.csv --genage genage_human.csv --saul <Saul et al. 2022 supplementary workbook with a sheet named "human"> --reactome c2.cp.reactome.v2026.2.Hs.symbols.gmt --out labels.csv`. The workbook that worked was the Saul et al. 2022 supplementary file named MOESM4; the MOESM5 file has only a sheet called Sheet1 and does not work. Worth checking the supplement's current file names on the journal page. Source files and licences are in `data/DATA_SOURCES.md`; columns are in `data/DATA_DICTIONARY.md`.

Tests (no GPU, a few seconds): `python -m pytest -q`. They check the dataset's counts and label rules, the cluster file (634 proteins, 571 clusters, largest 7, 11 mixed-class) and that no cluster is split across folds in any of the 10 repeats. The same tests run on every push (`.github/workflows/tests.yml`).

## Scripts (`code/`)

| Script | Purpose |
|---|---|
| `esm2_embed_npz.py` | ESM-2 mean-pooled embeddings (650M, layer 33, by default; `--model` selects another fair-esm ESM-2 model; windows of 1,022 residues, stride 512, for longer proteins) |
| `esm2_residue_npy.py` | Per-residue ESM-2 embeddings for the convolutional network |
| `pipeline.py` | Baselines, grouped folds, linear models, metrics, secreted-only analysis |
| `shuffle_control_linear.py` | Shuffled-label control for the linear models |
| `mcnn_grouped_torch.py` | Multi-scale convolutional network (PyTorch) on the same folds |
| `gate_checks.py` | Cross-source transfer and similarity pruning |
| `exp1_exp5.py` | Class B against Overlap, and cluster-bootstrap confidence intervals with paired differences |
| `exp4_family.py`, `exp6_domain_strata.py` | Domain-grouped evaluation and domain strata (exploratory) |
| `exp3_null.py` | Random-pathway control (post hoc): ECM replaced by other Reactome pathways; needs the MSigDB Reactome gene-set file and an HGNC table as inputs |
| `build_labels.py` | Rebuilds the evidence flags (CellAge, replicative-senescence signatures, GenAge, SenMayo, Reactome ECM core and extended) and the four groups from the downloaded resources. Run on the same input files, it gave the same flags and groups as `model_ready_dataset_v6.csv` for all 2,929 proteins (498 Class A, 98 Class B, 38 Overlap, 2,295 Unlabeled; 0 differences). It was written after the analysis to document label construction; the labels used in the analysis came from the dataset file, not from this script |
| `prepare_inputs.py` | Writes the two FASTA files from the dataset (byte-identical to the files used on the server) |
| `make_folds.py` | Rebuilds the stratified grouped folds (5 folds, 10 repeats, seeds 0 to 9) from the CD-HIT clusters and checks them against `pipeline.make_folds` |
| `run_single_windows_reconstructed.sh`, `run_stage1.sh`, `run_stage3.sh`, `run_stage4.sh`, `run_final_controls.sh` | MCNN settings sweeps (single windows, window combinations, filters, hidden units) and the final-configuration controls, all on the same folds as the evaluation. The first is a reconstruction (see above) |
| `mcnn_nested.py` | MCNN with nested cross-validation (architecture chosen inside each outer training set), so the outer scores are not optimistic from tuning on the evaluation folds |
| `exp7_sensitivity.py` | Class and cluster counts, cluster-bootstrap intervals per class, and the linear-model comparison with the Overlap proteins removed |
| `exp8_pfam_and_split.py` | Pfam-domain-only baselines, and grouped against random (cluster-ignoring) folds with the same models (post hoc); also the base for `exp11` |
| `exp9_external_pfam.py`, `exp10_shared_domain.py` | Pfam baselines on the external test, and the same comparison restricted to external proteins that share a domain with the training vocabulary (post hoc; they reuse `evaluate()` from `external_test.py` and the saved external predictions) |
| `exp11_intervals.py` | Cluster-bootstrap intervals for the increase in MCC when clusters are ignored and for the internal ESM-2 minus Pfam AUC differences (post hoc; reuses `exp8`) |
| `exp12_classB_size.py` | Thins the Class B proteins in each training set to 100%, 50% and 27% in the main grouped folds (post hoc) |
| `exp13_nearest_neighbor.py` | 1-nearest-neighbour baselines on ESM-2 cosine and Pfam Jaccard similarity (post hoc) |
| `exp14_download_depth.py`, `exp14_study_depth.py` | Study-depth check (post hoc): downloads the number of PubMed IDs per protein from UniProt, then compares ESM-2 with the baseline within tertiles of that count |
| `exp15_matched_null.py` | ECM core against pathways matched for signal peptide fraction (post hoc); reads the output of `exp3_null.py` run with `--min_b 30 --draws 1000 --out exp3m` |
| `exp16_shuffle_check.py` | Diagnostic: shuffled-label AUC of the signal peptide baselines over 100 label permutations |
| `nested_paired.py` | Paired cluster-bootstrap intervals comparing the nested-CV MCNN with the ESM-2 linear model and the baseline (post hoc; needs the saved `mcnn_nested/oof_repeat*.npy`) |
| `fix_model_role.py` | Corrects a stale descriptive column in the dataset files; does not affect any result |
| `oof_main.py` | Writes `oof_main_lr.npz`, the out-of-fold probabilities of the ESM-2 linear model and the signal peptide, length and composition baseline (10 repeats); read by `a2_boot.py` and `a3_nested10.py` (post hoc support script) |
| `a1_family_coverage.py`, `a1_lofo.py` | Greedy Pfam family cover of each label group, and leave-one-family-out check for the 15 most frequent ECM families (post hoc) |
| `a2_align.py`, `a2_boot.py` | Label transfer from the closest sequence relatives (phmmer) and paired cluster-bootstrap differences against the ESM-2 linear model and the baseline (post hoc; needs `a2/phmmer.tbl`, made with `phmmer --tblout phmmer.tbl --noali -E 1000 --cpu 4 lab634.fa lab634.fa` (HMMER 3.4, as recorded in the table's footer); the table itself is not in the repository) |
| `a3_nested10.py` | Nested selection of the regularization strength C inside the 5 x 10 outer folds (post hoc) |
| `a7_mde.py` | Minimum detectable AUC for Class B against Overlap (98 versus 38 proteins) at 80% power; needs no data files (post hoc) |
| `a4_pfam_table3.py`, `a4b_pfam_boot.py` | Pfam-only and combined baselines added to Table 3, and their cluster-bootstrap intervals for Figure 3 (post hoc) |
| `a5_single_source.py` | Class A against Class B refitted for one aging source at a time (GenAge, the two signature directions, SenMayo, CellAge) and for all sources; AUC and MCC of the ESM-2 linear model and the baseline with cluster-bootstrap intervals; writes `a5_single_source.csv` (post hoc; run from the folder that holds `pipeline.py`, with `PYTHONPATH=.`) |
| `a9_external_lencomp.py` | Length and composition of the external Class A, Class B and Overlap proteins, and a Class A subset matched to Class B on length; writes `external/E_lenmatched_clusters.csv`, which `external_test.py` and `exp9_external_pfam.py` then score (post hoc) |

## Clustering

CD-HIT 4.8.1 at 40% sequence identity on the 634 labeled proteins, run as `cd-hit -c 0.4 -n 2 -g 1 -d 0`. This reproduces the saved cluster file exactly (571 clusters); the default mode (`-g 0`) does not.

## Environment

Python 3.11.15, scikit-learn 1.9.0, PyTorch 2.13.0 (CUDA 13.0 build), NumPy 2.0.2, pandas 2.3.3, SciPy 1.17.1 on the analysis server. Versions of `fair-esm`, `joblib` and `openpyxl` were not recorded. The tests also ran on newer versions of these libraries (Python 3.13, pandas 3, NumPy 2.5).

## Caveats

- MCNN settings were chosen in stages on the same folds used for evaluation, so MCNN results are optimistic.
- Only one language model (ESM-2, 650M parameters) was evaluated.

## Use of AI assistance

An AI model (Claude, Anthropic) was used to help with code, checking and manuscript drafting. The author reviewed the outputs and takes responsibility for them. The wording of the manuscript's AI-use statement is authoritative.

## Citation

See `CITATION.cff` (GitHub's "Cite this repository" button reads it). Cite the paper once it is published; no DOI has been issued for this repository.

## Licence

The code is released under the MIT licence (see `LICENSE`). The licence covers the scripts only. The data resources the labels and features come from keep their own terms, and the ESM-2 weights and the `fair-esm` package are distributed by their authors under their own licence.
