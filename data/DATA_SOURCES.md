# Data file and its sources

`model_ready_dataset_v6.csv` has one row per Olink Explore 3072 protein (2,929 rows, 25 columns): UniProt sequence and annotation, the label columns built from the published resources, and the group assignment (Class A 498, Class B 98, Overlap 38, Unlabeled 2,295). It is the dataset described as Supplementary Data 1 in the manuscript. `code/build_labels.py` rebuilds the label columns from the source files listed below.

Unlabeled proteins are not used for training and are not negatives.

## Sources and licences (read from each provider's own page on 14 December 2026; check the pages again before reuse)

| Source | Used for | Licence as stated by the provider |
|---|---|---|
| UniProtKB, release 2026_04 | sequences, names, signal peptide, subcellular location | CC BY 4.0 |
| Human Ageing Genomic Resources (CellAge Build 3, GenAge human Build 21) | aging evidence flags | the HAGR legal page states Creative Commons Attribution 3.0 Unported for its data sheets and asks users to cite the HAGR papers; the Build 3 table used here is included unchanged as `data/sources/cellage3.tsv` |
| MSigDB v2026.2.Hs (SenMayo set, Reactome sets) | SenMayo flag, ECM annotation flags | CC BY 4.0 with extra terms for some collections (KEGG, BioCarta), which are not used here. Reactome states CC0 for its annotation files |
| HGNC complete set | identifier mapping only, not redistributed | CC0 |
| pQTLdata (Olink Explore 3072 assay list, commit 327ceaef) | assay identifiers (UniProt accessions) | the R package is listed as MIT. Olink's own terms for its panel list were not found (a search on 14 December 2026 found only the statement "For Research Use Only" on its product pages and a non-commercial licence line on some other panel documents). The Explore 384 sub-panel column and the Olink assay identifier column are left out of this public copy for that reason; both are in Supplementary Data 1 |
| Replicative-senescence signatures distributed with CellAge (Chatsirisupachai et al. 2019) | over- and under-expressed signature flags | the file is distributed on the HAGR CellAge pages (genomics.senescence.info/cells/signatures.php). Whether the HAGR statement above (CC BY 3.0 for its data sheets) covers this particular file was not confirmed, and the paper's own licence was not checked; read both before reuse |

Please cite the original resources (see the manuscript reference list) when you use these columns.
