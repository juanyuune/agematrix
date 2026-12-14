#!/bin/bash
# RECONSTRUCTED, not the original script. The single-window runs (stage 1 of Supplementary Table 11) were run by hand on the
# analysis server and the command was not saved. This loop uses the settings stated in the note to Supplementary Table 9
# (1,024 filters, 500 hidden units, 3 repeats) with the epochs and batch size of the other sweeps. Output names are new.
# Run with FASTA_DIR set to the working folder that holds pipeline.py, the dataset, folds_5x10.csv and esm2_res_634.*
cd "${FASTA_DIR:-.}" || exit 1
for W in 8 16 32 48 64; do
  python ../code/mcnn_grouped_torch.py --emb esm2_res_634 --window_sizes $W \
    --filters 1024 --hidden 500 --epochs 20 --batch_size 32 --repeats 3 \
    --out mcnn_single_$W
done
