# External set, cluster tables and result tables

Built as described in `docs/EXTERNAL_SET_RECORD.md` (15 December 2026): reviewed human UniProt proteins with
the same label rules, after CD-HIT-2D at 40% identity against the 634 training proteins. No accession in these
tables is in the 634 (checked against `data/splits/folds_5x10.csv`: 0 shared).

| File | Contents |
|---|---|
| `E_all_clusters.csv` | 1,740 proteins (Class A 1,595; Class B 121; Overlap 24): accession, group, signal peptide flag, cluster number. |
| `E_matched_clusters.csv` | 432 proteins (Class A 287; Class B 121; Overlap 24) with the Class A subsample drawn with seed 0. |
| `E_lenmatched_clusters.csv` | 260 proteins (Class A 115; Class B 121; Overlap 24): the length-matched external set of the single-source and length-matched analyses (Supplementary S10.5), a subset of `E_matched_clusters.csv` with the same accession, group, signal peptide flag and cluster columns. Written by `code/a9_external_lencomp.py`. |
| `ctrl_pathway_null.csv` | The 22 control pathways scored on the external set (AgeMatrix-LR and baseline AUC and MCC). |
| `ctrl_summary.csv` | The external ECM result against the control-pathway distribution: null median, 2.5% and 97.5%, rank and empirical P. |
| `domain_strata.csv` | Post hoc strata by the number of training proteins sharing a Pfam domain: differences with 95% intervals. |

SHA-256 of the two cluster tables, as recorded when they were made:
E_matched `2ae339165ecc642c71a2c71ac671009558b018b42166e6dd58e386aec4099eb0`;
E_all `7a5c4af90d7b3b785f16a3cc34a3712f0636f0e7e36300db49a4dde0f58eb965`.
The copies here match both. SHA-256 of `E_lenmatched_clusters.csv`: `ff3c70f26c085668178eeabe7ab94b9f0a7f15749c05fb88b3e7b338f6aaea23`. Its 260 accessions are all in `E_matched_clusters.csv` with identical group, flag and cluster values, and none is in the 634.

Not released: the ESM-2 embedding files, the saved external predictions, and the UniProt download that the
accessions were taken from. Accessions, group labels and the signal-peptide flag derive from UniProtKB
(CC BY 4.0 for the copyrightable parts; credit The UniProt Consortium, https://www.uniprot.org/).
