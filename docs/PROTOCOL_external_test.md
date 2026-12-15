# Pre-specified protocol: external test on proteins outside the Olink Explore 3072 panel

Status: committed before any external analysis; the commit time is its date.
Written on 15 December 2026, after the Olink analysis was complete, so the hypotheses were chosen knowing those results.
It is pre-specified only with respect to the external set: no model has been run on, and no label counts have been inspected for,
any external protein at the time of writing.

## Question
Do the sequence signals learned on the 634 labeled Olink proteins carry over to different human proteins, once relatives of the
training proteins are removed? This tests transfer to other proteins. It is not experimental validation, and the external labels
come from the same annotation resources, so they are not independent in kind.

## External pool and labels
1. Pool: UniProtKB/Swiss-Prot reviewed human proteins (canonical sequences) minus the 2,929 Olink Explore 3072 accessions.
   Use UniProt release 2026_04, the release of the main analysis; if it cannot be obtained, record the release used.
2. Labels: `code/build_labels.py` unchanged, with the pool as `--proteins` and the same resource versions as the main analysis
   (UniProtKB 2026_04; CellAge Build 3 and GenAge human Build 21; MSigDB v2026.2.Hs for SenMayo and Reactome; HGNC complete set;
   CellAge replicative-senescence signatures). Groups: Class A, Class B, Overlap, Unlabeled. Unlabeled proteins are never used.
3. Homology filter: CD-HIT-2D at 40% (`-c 0.4 -n 2 -g 1`), external labeled proteins against the 634 training proteins.
   Any external protein with a hit is removed. Counts before and after are reported per class.
4. Resampling units: the remaining external proteins are clustered with CD-HIT at 40% (same options); clusters are the bootstrap units.

## Matching to the Olink population (decided because of a biological confound)
Olink proteins are chosen for plasma detectability. A whole-proteome external set would mostly contrast secreted matrix proteins
with intracellular aging proteins, which a signal-peptide or location baseline separates trivially. Two external sets are therefore
defined before any model is run:
- E-matched (primary): all external Class B and Overlap proteins are kept. In the 634 training proteins the signal-peptide fraction is
  0.418 for Class A, 0.939 for Class B and 0.974 for Overlap (computed from `data/model_ready_dataset_v6.csv`, training data only).
  External Class A proteins are subsampled without replacement (numpy `default_rng(0)`) so that their signal-peptide fraction equals
  0.418: if the external fraction is below 0.418, all signal-peptide proteins are kept and the others are subsampled; if above, the reverse.
  The largest set that meets the target is kept. The rule is applied after the homology filter and before any model is run.
- E-all (secondary): all external labeled proteins after the homology filter.
Both are reported. Within E-matched the signal-peptide baseline keeps its Olink strength by construction, so the better baseline in a hypothesis is the better of the two baselines as in the main analysis.

## Size check (before any model is run, reported either way)
Fewer than 50 Class B proteins in E-matched: both primary hypotheses are declared uninformative. Fewer than 30 Overlap proteins:
the Overlap analysis is not run. The cut-offs are my choice; a simulation (binormal scores, 15 December 2026) gave, for 30 versus 50
proteins, a 95% lower bound above 0.5 in about 69% of draws when the true AUC is 0.65 and about 98% when it is 0.75
(standard error about 0.06). That is, an Overlap effect of about 0.65 or smaller would often be missed.

## Models (no change, no tuning on the external set)
- Baselines: signal peptide + log length + amino acid composition; UniProt subcellular-location terms (vocabulary fixed on the 634).
- ESM-2 650M (esm2_t33_650M_UR50D, layer 33, mean-pooled; sequences over 1,022 residues in overlapping 1,022-residue windows,
  stride 512, as in `esm2_embed_npz.py`) with standardized inputs and multinomial logistic regression, C = 0.1, balanced class weights
  (as `pipeline.py`).
- Each model is trained once on all 634 Olink labeled proteins and scored on the external set.
- Secondary only: the MCNN in its final configuration, 10 seeds.

## Primary hypotheses
Intervals: cluster bootstrap of the external clusters, 2,000 draws, paired differences on the same resampled clusters. Two primary
hypotheses, so decisions use 97.5% intervals (Bonferroni); 2,000 draws is a choice for stable tail percentiles, not a standard.
- H1 (transfer, three-class): ESM-2 three-class MCC exceeds that of the better baseline; passes if the paired interval is above 0.
- H2 (ECM versus aging, Class A versus Class B, Overlap excluded): ESM-2 AUC exceeds that of the better baseline; passes if the paired
  AUC-difference interval is above 0. This is the contrast behind the paper's main claim.
Both are evaluated on E-matched.

## Secondary, reported without pass or fail
- Class B versus Overlap AUC (score = P(Overlap) / (P(Overlap) + P(Class B))); the main analysis found Overlap hard to identify, so a
  null result is the expected outcome here.
- Random-pathway control repeated externally: the ECM contrast ranked against the other pathways from `exp3_null.py` (same eligibility
  rules: 50 to 200 positives, at most 20% ECM overlap, Jaccard below 0.5). Prediction stated now: ECM again falls inside the pathway
  distribution (empirical P above 0.05), as in the Olink analysis (rank 3 of 23, P 0.130). Pathways with too few external positives are
  dropped and the number retained is reported.
- Macro and per-class AUC; the same analyses on E-all; the reverse direction (train on the external set, test on the 634 after the
  same 40% filter); the MCNN.

## Reporting
Everything is reported whatever the outcome, with counts at each filtering step. A null or negative result is reported as such.
Earlier controls remain labeled post hoc.

## Rules during the analysis
No model, setting, metric, filter or cut-off changes after the first external result. Any necessary change is a dated amendment below,
with the reason, written before the analysis continues. The external set is not used for tuning, feature choice or model selection.

## Known limits
- External labels come from the same resources and rules, so this tests different proteins, not different kinds of evidence.
- The resources are gene-centric and biased toward well-studied genes; no correction is planned.
- Matching on signal peptide only approximates the Olink population; Class B and Overlap are used unmatched, and they are almost all signal-peptide proteins.
- No experimental validation is provided.

## Amendments
(no change to hypotheses, models, filters or cut-offs)

Clarifications, 15 December 2026, written after the external set was built and before any model was run on it:
1. H1's three-class MCC is computed on all three classes in E_matched, so the 24 Overlap proteins are scored as a class there. The
   Overlap contrast (Class B versus Overlap) is not analysed, because Overlap has fewer than 30 proteins.
2. H2 uses the three-class models trained once on all 634 proteins, with score P(B) / (P(A) + P(B)) on external Class A and Class B
   proteins. Two-class models trained on the 596 Class A and Class B proteins are reported as a secondary analysis.
3. "The better baseline" is the baseline with the higher point estimate of the same metric on the unresampled set, fixed before the
   bootstrap. Decisions use the 1.25th to 98.75th percentiles of the paired difference, as above.
The analysis code is `code/external_test.py`, committed before it is run on the external embeddings.

Clarifications for the secondary random-pathway control, 15 December 2026, written before any pathway model was run on external proteins
(the primary test above had already been run, with both hypotheses passing; this is stated so the order is clear):
4. The control uses the 22 pathways that the seeded selection in `exp3_null.py` gives on the Olink data (`data/pathways_selected.csv`).
5. Each task is trained once on the Olink panel as in `exp3_null.py` (pathway positives: in the pathway, not ECM core, not aging; negatives:
   aging, not ECM core, not in the pathway) and scored once on external proteins: positives are external proteins in the pathway, not ECM core,
   not aging; negatives are E_matched Class A proteins not in the pathway. The ECM reference is E_matched Class B against Class A.
6. All external proteins in this control are filtered at 40% (CD-HIT-2D) against all 2,929 Olink proteins, not only the 634, because the
   pathway tasks train on the whole panel. A pathway with fewer than 30 external positives after the filter is dropped.
7. Statistics: AUC, MCC at 0.5 and the gain over the signal-peptide + length + composition baseline; the empirical P of the ECM value among
   the pathway values is (1 + number at or above ECM) / (1 + number of pathways). The prediction (ECM inside the pathway distribution,
   P above 0.05) applies to ESM-2 AUC and to the AUC gain; both are reported. Most external pathway positives are intracellular, so ESM-2 AUC
   alone is confounded with secretion; the AUC gain over the baseline is the more informative of the two.
Code: `code/external_pathway_members.py`, `code/external_pathway_control.py`.

Post hoc exploratory analysis, 15 December 2026, defined after the primary result was known (H1 and H2 passed) and before it was run:
8. `code/external_domain_strata.py` stratifies the E_matched proteins by the number of the 634 training proteins that share a retained Pfam
   domain (domain carried by at most 20 of the 634; strata 0, 1 to 5, 6 or more, as in `exp6_domain_strata.py`) and compares ESM-2 with the
   better baseline inside each stratum, using the saved predictions (no refit). A stratum with fewer than 20 Class A or fewer than 20 Class B
   proteins is not interpreted. It has no pass or fail and is labeled post hoc wherever it is reported.
