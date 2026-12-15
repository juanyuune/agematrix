# Record of external-set construction (15 December 2026)

Made after `docs/PROTOCOL_external_test.md` (commit 1e183e8) and before any model was run on an external protein.
No model result, score or prediction for any external protein exists at the time of writing.

## Inputs
- UniProt reviewed human proteome, release 2026_04 (4 November 2026), downloaded 15 December 2026: 20,429 entries.
  SHA-256 of `human_reviewed.tsv`: ad83edf46792b0814ad5faee935cb10c8af0960872e1b35ffbe8805c5878d278.
- All 2,929 Olink accessions were found in it; the remaining 17,500 form the external pool.
- Labels: `code/build_labels.py`, unchanged, with the resource files of the main analysis. Run on the Olink list with the same files it gave
  498 / 98 / 38 / 2,295 with 0 differences from `model_ready_dataset_v6.csv`.

## Counts
| Step | Class A | Class B | Overlap | Unlabeled |
|---|---|---|---|---|
| External pool labeled (17,500) | 1,636 | 155 | 31 | 15,678 (not used) |
| After CD-HIT-2D at 40% against the 634 (1,822 to 1,740) | 1,595 | 121 | 24 | - |
| E_matched (Class A subsampled, seed 0) | 287 | 121 | 24 | - |

E_matched: 432 proteins in 387 clusters at 40% (Class A 278, Class B 96, Overlap 22 clusters).
E_all: 1,740 proteins in 1,559 clusters (Class A 1,451, Class B 96, Overlap 22).
SHA-256 of the cluster tables: E_matched 2ae339165ecc642c71a2c71ac671009558b018b42166e6dd58e386aec4099eb0;
E_all 7a5c4af90d7b3b785f16a3cc34a3712f0636f0e7e36300db49a4dde0f58eb965.

## Pre-specified outcomes
- Class B has 121 proteins (at least 50 needed): H1 and H2 are testable.
- Overlap has 24 proteins (fewer than 30): the Overlap versus Class B analysis is not run on the external set, as the protocol states.

## Observations made while building (not model results)
- Signal-peptide fraction in the external Class A set was 0.075 before matching, against 0.418 in the training Class A. Matching kept all
  signal-peptide proteins and subsampled the others, so most external Class A proteins (1,308 of 1,595) are not in E_matched.
- External Class B has a signal-peptide fraction of 0.711 and Overlap 0.875, against 0.939 and 0.974 in the training set. Class B and Overlap
  are used unmatched, as the protocol states, so the signal-peptide contrast between Class A and Class B is weaker externally than in training.
  This is a distribution shift to report, not a reason to change the protocol.
- Signal-peptide calls derived from the download agreed with `signal_peptide` in the dataset for all 2,928 rows that merged on
  `uniprot_accession` (one Olink row matches only through `uniprot_current`).

No deviation from the protocol occurred. Code as run: `code/external_matched_set.py`.
