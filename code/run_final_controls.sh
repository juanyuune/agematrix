#!/bin/bash
cd /srv/jupyterlab/workspace/Fibrosis/fasta
while kill -0 9407 2>/dev/null; do sleep 30; done
BASE="python ../code/mcnn_grouped_torch.py --emb esm2_res_634 --window_sizes 8 16 32 --filters 128 --hidden 500 --epochs 20 --batch_size 32 --repeats 10"
$BASE --secreted_only --out mcnn_final_secreted
$BASE --shuffle_labels --out mcnn_final_shuffled
