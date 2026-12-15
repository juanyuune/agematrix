"""Membership table for the external pathway control (see code/external_pathway_control.py).
Run as: python external_pathway_members.py --gmt c2.cp.reactome.v2026.2.Hs.symbols.gmt --hgnc hgnc_complete_set.txt \
   --labels external_labels.csv --pathways ../data/pathways_selected.csv --out control_pathway_members.csv
--labels is the build_labels.py output for the external pool. The 22 pathways in data/pathways_selected.csv are the ones that the seeded
selection of exp3_null.py (seed 0, defaults) gives on the Olink data; they were reproduced on 15 December 2026 (22 pathways, ECM core of
321 genes and 136 proteins as in the manuscript)."""
import argparse, pandas as pd
ap = argparse.ArgumentParser()
for k in ('gmt', 'hgnc', 'labels', 'pathways', 'out'): ap.add_argument('--' + k, required=True)
a = ap.parse_args()
gs = {}
for l in open(a.gmt):
    p = l.rstrip('\n').split('\t'); gs[p[0]] = set(p[2:])
h = pd.read_csv(a.hgnc, sep='\t', low_memory=False); h = h[h.status == 'Approved'].dropna(subset=['uniprot_ids'])
sym2acc = {r.symbol: set(r.uniprot_ids.split('|')) for r in h.itertuples()}
ext = pd.read_csv(a.labels).set_index('uniprot_accession'); have = set(ext.index)
rows = []
for p in pd.read_csv(a.pathways).pathway:
    acc = {u for g in gs[p] for u in sym2acc.get(g, ()) if u in have}
    rows += [(x, p, int(ext.ecm_core[x]), int(ext.aging_all[x])) for x in sorted(acc)]
pd.DataFrame(rows, columns=['uniprot_accession', 'pathway', 'ecm_core', 'aging_all']).to_csv(a.out, index=False)
