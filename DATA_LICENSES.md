# Data sources and licences

This file records the licence of each external resource behind the released tables. It was written on
23 December 2026 from the resources' own statements as read at that time; check the linked pages before reuse.

| Resource | Used for | Licence as stated | Status |
|---|---|---|---|
| UniProtKB/Swiss-Prot (release 2026_04) | sequences, signal peptide, location, Pfam cross-references | CC BY 4.0 for the copyrightable parts (UniProt Consortium) | Credit UniProt and state changes. Read from the UniProt FTP README and the UniProt papers; confirm at https://www.uniprot.org/help/license |
| InterPro / Pfam | domain families | CC0 1.0 | Found in an earlier check; not re-read for the 2026 release |
| CellAge, GenAge, SenMayo (MSigDB), Reactome | label sources | each source's own terms | Derived label columns are released; for CellAge the unchanged Build 3 table is also included in `data/sources/` under the HAGR terms (CC BY 3.0 as stated on the HAGR legal page). Check each source's terms |
| Olink Explore 3072 assay list (pQTLdata repository) | protein panel | not verified | The panel list itself is not redistributed here beyond UniProt accessions. Licence of the source repository still to be checked |

Derived tables in this repository (labels, folds, cluster identifiers, the UniProt Pfam cross-reference table `data/domains/uniprot_pfam.tsv`, the external cluster tables in `data/external/`, result tables including the pathway controls in `data/pathway_controls/`) are
our own work built on the resources above. UniProt-derived columns carry the CC BY 4.0 attribution:
The UniProt Consortium, UniProt: the Universal Protein Knowledgebase (https://www.uniprot.org/).

The pathway-control tables hold Reactome pathway names (as in MSigDB 2026.2) with our metrics, not the gene sets. The licence of MSigDB and of the Reactome collection inside it was not re-read for this release; check it before reuse.
