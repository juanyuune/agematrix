#!/bin/bash
# Run with FASTA_DIR set to the working folder that holds pipeline.py, the dataset, folds_5x10.csv and esm2_res_634.*
cd "${FASTA_DIR:-.}" || exit 1
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
BASE="python ../code/mcnn_grouped_torch.py --emb esm2_res_634 --window_sizes 8 16 32 --filters 128 --hidden 500 --epochs 20 --batch_size 32 --repeats 10"
$BASE --secreted_only --out mcnn_final_secreted
$BASE --shuffle_labels --out mcnn_final_shuffled
