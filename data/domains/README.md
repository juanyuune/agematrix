# Pfam cross-references

`uniprot_pfam.tsv` lists, for each UniProt entry it covers, its Pfam accessions as given in UniProtKB
(two columns, `Entry` and `Pfam`; the Pfam column is a semicolon-separated list that ends with a semicolon).
It has 20,429 entries and a header line. It holds no sequences. It is read by `a1_family_coverage.py`,
`a1_lofo.py`, `a4_pfam_table3.py`, `a4b_pfam_boot.py` and the `exp4`, `exp6` and `exp8` to `exp13` scripts.

Source: UniProtKB/Swiss-Prot cross-references (The UniProt Consortium, https://www.uniprot.org/). UniProt
states CC BY 4.0 for the copyrightable parts; see `DATA_LICENSES.md`. The UniProt release is not recorded in the
file itself (see `DATA_LICENSES.md` for the release the study states).
