#!/bin/bash
# Window combinations (stage 2 of Supplementary Table 11), 1,024 filters, 3 repeats.
# Run with FASTA_DIR set to the working folder that holds pipeline.py, the dataset, folds_5x10.csv and esm2_res_634.*
cd "${FASTA_DIR:-.}" || exit 1
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
for ws in "8 16" "16 32" "8 16 32" "32 48 64" "8 16 32 48 64"; do
  tag=$(echo $ws | tr ' ' '_')
  python ../code/mcnn_grouped_torch.py --emb esm2_res_634 --filters 1024 --hidden 500 --epochs 20 --batch_size 32 --repeats 3 --window_sizes $ws --out mcnn_multi_$tag
done
