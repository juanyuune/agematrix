"""Write the FASTA files that the embedding and clustering steps read, from the dataset file.

Usage:
    python code/prepare_inputs.py --data data/model_ready_dataset_v6.csv --outdir work

Writes
    work/model_ready_sequences_v6.fasta   all 2,929 proteins, header >ACCESSION|Class_A, Class_B, Overlap or Unlabeled
    work/by_label/labeled_634.fasta       the 634 labeled proteins (Class A, Class B, Overlap), header >ACCESSION|A, B or O

Clustering command (CD-HIT 4.8.1, run on the 634 labeled proteins; -g 1 is needed to reproduce the cluster file):
    cd-hit -i work/by_label/labeled_634.fasta -o work/by_label/labeled_cdhit40% -c 0.4 -n 2 -g 1 -d 0
"""
import argparse
import os

import pandas as pd

LETTER = {"Class A": "A", "Class B": "B", "Overlap": "O"}
NAME = {"Class A": "Class_A", "Class B": "Class_B", "Overlap": "Overlap", "Unlabeled": "Unlabeled"}

ap = argparse.ArgumentParser()
ap.add_argument("--data", default="data/model_ready_dataset_v6.csv")
ap.add_argument("--outdir", default="work")
a = ap.parse_args()

df = pd.read_csv(a.data, keep_default_na=False)
os.makedirs(os.path.join(a.outdir, "by_label"), exist_ok=True)


def write(path, d, label):
    with open(path, "w") as fh:
        for acc, g, s in zip(d.uniprot_accession, d.group, d.sequence):
            fh.write(f">{acc}|{label(g)}\n{s}\n")
    print(path, len(d), "proteins")


write(os.path.join(a.outdir, "model_ready_sequences_v6.fasta"), df, NAME.get)
write(os.path.join(a.outdir, "by_label", "labeled_634.fasta"), df[df.group != "Unlabeled"], LETTER.get)
