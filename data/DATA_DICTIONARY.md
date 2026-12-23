# Data dictionary for `model_ready_dataset_v6.csv`

2,929 rows (one per Olink Explore 3072 protein, no duplicate accessions) and 25 columns. All values are stored as text in the file; flags are `0` or `1`. Label columns are rebuilt by `code/build_labels.py` (see the README).

| Column | Meaning | Values |
|---|---|---|
| `uniprot_accession` | UniProt accession used throughout the analysis (key) | text |
| `uniprot_current` | Accession after UniProt's own merging; differs from `uniprot_accession` in one row (Q8IXS6, now Q9Y2D5) | text |
| `entry_name` | UniProt entry name | text |
| `gene_names` | UniProt gene names, space-separated | text |
| `protein_name` | UniProt recommended name with synonyms in brackets | text |
| `length_aa` | Sequence length in residues | integer |
| `signal_peptide` | UniProt signal peptide annotation | `Yes`, `No` |
| `subcellular_location` | UniProt subcellular-location text (contains evidence codes); empty for 180 proteins | text |
| `sequence` | Amino acid sequence from UniProt | letters |
| `has_selenocysteine` | Sequence contains selenocysteine (2 proteins) | `Yes`, `No` |
| `genage_human` | Gene is in GenAge (human) | 0/1 |
| `sig_overexp` | Over-expressed in replicative-senescence signatures and not under-expressed | 0/1 |
| `sig_underexp` | Under-expressed in replicative-senescence signatures and not over-expressed | 0/1 |
| `senmayo` | Gene is in the SenMayo set (Saul et al. 2022) | 0/1 |
| `ecm_core` | Gene is in one of seven Reactome ECM pathways (`CORE` in `build_labels.py`) | 0/1 |
| `ecm_extended` | `ecm_core` or one of three further pathways (`EXTRA`) | 0/1 |
| `sig_any` | `sig_overexp` or `sig_underexp` | 0/1 |
| `cellage_induces` | CellAge records for the gene all say senescence is induced | 0/1 |
| `cellage_inhibits` | CellAge records all say senescence is inhibited | 0/1 |
| `cellage_unclear` | CellAge records for the gene are unclear (no gene in CellAge Build 3 has both Induces and Inhibits records) | 0/1 |
| `cellage_any` | any of the three CellAge columns | 0/1 |
| `aging_all` | `genage_human`, `sig_any`, `senmayo` or `cellage_any` | 0/1 |
| `group` | Analysis group: Class A = `aging_all` and not `ecm_core`; Class B = `ecm_core` and not `aging_all`; Overlap = both; Unlabeled = neither | `Class A` (498), `Class B` (98), `Overlap` (38), `Unlabeled` (2,295) |
| `class_label` | Earlier two-class label: `A` for Class A (498), `B` for Class B (98), empty for Overlap and Unlabeled. Not used by the three-class analysis, which reads `group` | `A`, `B`, empty |
| `model_role` | How the protein is used: labeled proteins are trained and tested on; Unlabeled proteins are locked, never used as negatives and not scored | text |

The analysis uses only `group` and the sequence-derived or UniProt-derived features (`signal_peptide`, `subcellular_location`, `length_aa`, `sequence`). Identifier and name columns are for reference.

Two columns of Supplementary Data 1 are left out of this public copy because Olink's terms for its panel list could not be found: the Explore 384 sub-panel and the Olink assay identifiers (which are the accessions, sometimes with an isoform suffix or several identifiers joined together).
