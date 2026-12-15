"""Download UniProt annotation score and PubMed IDs for the 634 labeled proteins (accessions as in the dataset)."""
import os, sys, subprocess
sys.path.insert(0, os.getcwd())
import pipeline as P
df, lab, y, grp = P.load()
acc = sorted(set(lab.uniprot_current.astype(str)))
cmd = ['curl', '-s', '-G', 'https://rest.uniprot.org/uniprotkb/accessions', '--data-urlencode', 'accessions=' + ','.join(acc),
       '--data-urlencode', 'fields=accession,annotation_score,lit_pubmed_id', '--data-urlencode', 'format=tsv']
out = subprocess.run(cmd, capture_output=True, text=True).stdout
open('study_depth.tsv', 'w').write(out)
print(len(acc), 'accessions;', out.count('\n') - 1, 'rows written to study_depth.tsv')
