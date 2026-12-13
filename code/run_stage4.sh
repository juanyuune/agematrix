#!/bin/bash
cd /srv/jupyterlab/workspace/Fibrosis/fasta
for H in 1000 1500; do
  python ../code/mcnn_grouped_torch.py --emb esm2_res_634 --window_sizes 8 16 32 \
    --filters 128 --hidden $H --epochs 20 --batch_size 32 --repeats 3 \
    --out mcnn_hid_$H
done
