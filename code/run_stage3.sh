#!/bin/bash
# Stage 3: filter counts with the stage-2 winner (windows 8 16 32); 1024 reuses mcnn_multi_8_16_32
# Run with FASTA_DIR set to the working folder that holds pipeline.py, the dataset, folds_5x10.csv and esm2_res_634.*
cd "${FASTA_DIR:-.}" || exit 1
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
for F in 1024 512 256 128 64; do
  python ../code/mcnn_grouped_torch.py --emb esm2_res_634 --window_sizes 8 16 32 \
    --filters $F --hidden 500 --epochs 20 --batch_size 32 --repeats 3 \
    --out mcnn_filt_$F
done
