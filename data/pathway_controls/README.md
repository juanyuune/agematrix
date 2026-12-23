# Random-pathway control, result tables

Result tables of the pathway controls reported in Supplement S9. They hold pathway names and summary metrics
only, no sequences.

- `exp3_pathway_null.csv`: the 22 Reactome pathways used as the null set (S9.2). One row per pathway:
  number of positives and negatives, signal-peptide fraction among positives, and sensitivity, specificity,
  accuracy, MCC and AUC for the signal-peptide, length and composition baseline and for AgeMatrix-LR, with the
  AUC and MCC gains.
- `exp3m_pathway_null.csv`: the 45 pathways of the secretion-matched comparison (S9.3), same columns.

Pathway names follow the Reactome collection of MSigDB (release 2026.2 file names). The ECM core reference row
of S9.2 is computed separately and is not in these files. Pathway definitions are not redistributed here.
