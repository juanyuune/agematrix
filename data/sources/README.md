# Source tables included unchanged

| File | Source | Notes |
|---|---|---|
| `cellage3.tsv` | CellAge Build 3, Human Ageing Genomic Resources (https://genomics.senescence.info/cells/), tab-separated, columns Entrez ID, Gene symbol, Gene name, Cancer Cell, Type of senescence, Senescence Effect, Reference | Unmodified copy of the file that `code/build_labels.py --cellage` reads. 949 records for 866 distinct Entrez IDs. By record: 417 Induces, 510 Inhibits, 22 Unclear. After collapsing by Entrez ID: 370 Induces, 475 Inhibits, 21 Unclear; no gene has both Induces and Inhibits records. SHA-256 `856dd87f201d8ddad363482ee1d5a374f9d8b0c1662410e60af3298721fa96f7`. |

The HAGR legal page states Creative Commons Attribution 3.0 Unported for its data sheets (read on 23 December 2026; check the
page before reuse). Credit the Human Ageing Genomic Resources and cite the CellAge paper named on the HAGR CellAge pages.
