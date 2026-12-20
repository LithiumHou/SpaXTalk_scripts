#!/bin/bash
# P1 cancer binned outputs (3.0.0, same release as P2 / P5 and the author metadata), 8 um part extracted.
D=${SPAX_WORK:-/datadrive/ssd1/zhouyu/work_1108}/data/visiumhd_crc; mkdir -p $D/P1bins; cd $D/P1bins
s=Visium_HD_Human_Colon_Cancer_P1
for i in 1 2 3 4 5 6; do curl -sSL -C - --retry 5 -o binned_outputs.tar.gz https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/$s/${s}_binned_outputs.tar.gz && break; sleep 30; done
tar -xzf binned_outputs.tar.gz --wildcards "*square_008um/filtered_feature_bc_matrix.h5" "*square_008um/spatial/*" && echo extracted P1
echo P1_DONE
