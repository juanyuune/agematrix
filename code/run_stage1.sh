#!/bin/bash
cd /srv/jupyterlab/workspace/Fibrosis/fasta
for ws in "8 16" "16 32" "8 16 32" "32 48 64" "8 16 32 48 64"; do
  tag=$(echo $ws | tr ' ' '_')
  python ../code/mcnn_grouped_torch.py --emb esm2_res_634 --filters 1024 --hidden 500 --epochs 20 --batch_size 32 --repeats 3 --window_sizes $ws --out mcnn_multi_$tag
done
