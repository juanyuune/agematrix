#!/bin/bash
# Stage 3: filter counts with the stage-2 winner (windows 8 16 32); 1024 reuses mcnn_multi_8_16_32
cd /srv/jupyterlab/workspace/Fibrosis/fasta
for F in 1024 512 256 128 64; do
  python ../code/mcnn_grouped_torch.py --emb esm2_res_634 --window_sizes 8 16 32 \
    --filters $F --hidden 500 --epochs 20 --batch_size 32 --repeats 3 \
    --out mcnn_filt_$F
done
