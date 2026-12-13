"""Rebuild the evidence flags and the four groups (Class A, Class B, Overlap, Unlabeled)
from the published resources.

Inputs (paths are arguments; see README for where each file comes from):
  --proteins   CSV with a column uniprot_accession: the cleaned list of 2,929 Olink Explore 3072 accessions
  --hgnc       hgnc_complete_set.txt (approved records only are used)
  --cellage    CellAge Build 3 download (cellage3.tsv; columns Entrez ID, Senescence Effect)
  --signatures replicative-senescence signatures (signatures1.csv; ';'-separated)
  --genage     GenAge human download (genage_human.csv)
  --saul       supplement of Saul et al. 2022 (Supplementary Data, human sheet; the SenMayo symbols)
  --reactome   MSigDB c2.cp.reactome.<version>.Hs.symbols.gmt
  --out        output CSV
"""
import argparse
import pandas as pd

CORE = ["REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "REACTOME_COLLAGEN_FORMATION",
        "REACTOME_DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX", "REACTOME_COLLAGEN_DEGRADATION",
        "REACTOME_NON_INTEGRIN_MEMBRANE_ECM_INTERACTIONS", "REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS",
        "REACTOME_ECM_PROTEOGLYCANS"]
EXTRA = ["REACTOME_SIGNALING_BY_TGFB_FAMILY_MEMBERS", "REACTOME_ELASTIC_FIBRE_FORMATION",
         "REACTOME_FIBRONECTIN_MATRIX_FORMATION"]


def main():
    ap = argparse.ArgumentParser()
    for a in ("proteins", "hgnc", "cellage", "signatures", "genage", "saul", "reactome", "out"):
        ap.add_argument("--" + a, required=True)
    a = ap.parse_args()

    prot = pd.read_csv(a.proteins)["uniprot_accession"].drop_duplicates().tolist()
    pset = set(prot)

    # HGNC: approved gene records only; gene -> UniProt accessions in the protein list
    h = pd.read_csv(a.hgnc, sep="\t", low_memory=False)
    h = h[h["status"] == "Approved"].dropna(subset=["uniprot_ids"])
    by_entrez, by_symbol = {}, {}
    for r in h.itertuples():
        accs = {x for x in str(r.uniprot_ids).split("|") if x in pset}
        if not accs:
            continue
        if pd.notna(r.entrez_id):
            by_entrez.setdefault(int(r.entrez_id), set()).update(accs)
        by_symbol.setdefault(r.symbol, set()).update(accs)

    def flag_entrez(ids):
        out = set()
        for e in ids:
            out |= by_entrez.get(int(e), set())
        return out

    def flag_symbol(symbols):
        out = set()
        for s in symbols:
            out |= by_symbol.get(s, set())
        return out

    # CellAge: collapse records by Entrez ID
    c = pd.read_csv(a.cellage, sep="\t")
    eff = c.groupby("Entrez ID")["Senescence Effect"].agg(lambda s: set(s))
    ind = eff[eff.apply(lambda s: s == {"Induces"})].index
    inh = eff[eff.apply(lambda s: s == {"Inhibits"})].index
    unc = eff[~eff.index.isin(ind.union(inh))].index

    # replicative-senescence signatures
    s = pd.read_csv(a.signatures, sep=";")
    over = s[(s["ovevrexp"] > 0) & (s["underexp"] == 0)]["entrez_id"]
    under = s[(s["underexp"] > 0) & (s["ovevrexp"] == 0)]["entrez_id"]

    # GenAge
    g = pd.read_csv(a.genage)["entrez gene id"].dropna().astype(int)

    # SenMayo symbols from the supplement of Saul et al.
    sm = pd.read_excel(a.saul, sheet_name="human", header=0).iloc[:, 0].dropna().astype(str)

    # Reactome pathways
    paths = {}
    for line in open(a.reactome):
        f = line.rstrip("\n").split("\t")
        paths[f[0]] = f[2:]
    core = {x for p in CORE for x in paths[p]}
    ext = core | {x for p in EXTRA for x in paths[p]}

    cols = {
        "genage_human": flag_entrez(g), "sig_overexp": flag_entrez(over), "sig_underexp": flag_entrez(under),
        "senmayo": flag_symbol(sm), "ecm_core": flag_symbol(core), "ecm_extended": flag_symbol(ext),
        "cellage_induces": flag_entrez(ind), "cellage_inhibits": flag_entrez(inh), "cellage_unclear": flag_entrez(unc),
    }
    d = pd.DataFrame({"uniprot_accession": prot})
    for k, v in cols.items():
        d[k] = d["uniprot_accession"].isin(v).astype(int)
    d["sig_any"] = ((d.sig_overexp + d.sig_underexp) > 0).astype(int)
    d["cellage_any"] = ((d.cellage_induces + d.cellage_inhibits + d.cellage_unclear) > 0).astype(int)
    d["aging_all"] = ((d.genage_human + d.sig_any + d.senmayo + d.cellage_any) > 0).astype(int)
    d["group"] = "Unlabeled"
    d.loc[(d.aging_all == 1) & (d.ecm_core == 0), "group"] = "Class A"
    d.loc[(d.aging_all == 0) & (d.ecm_core == 1), "group"] = "Class B"
    d.loc[(d.aging_all == 1) & (d.ecm_core == 1), "group"] = "Overlap"
    d.to_csv(a.out, index=False)
    print(d.drop(columns=["uniprot_accession", "group"]).sum().to_string())
    print(d["group"].value_counts().to_string())


if __name__ == "__main__":
    main()
