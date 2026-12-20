#!/bin/bash
# P2CRC / P5CRC binned outputs (8 um part extracted) + author labels.
D=${SPAX_WORK:-/datadrive/ssd1/zhouyu/work_1108}/data/visiumhd_crc; cd $D
G=https://raw.githubusercontent.com/10XGenomics/HumanColonCancer_VisiumHD/main/MetaData
for p in P2 P5; do
  curl -sSL -o ${p}CRC_Metadata.parquet $G/${p}CRC_Metadata.parquet
  mkdir -p $p; u=https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Human_Colon_Cancer_$p/Visium_HD_Human_Colon_Cancer_${p}_binned_outputs.tar.gz
  for i in 1 2 3 4 5; do curl -sSL -C - --retry 5 -o $p/binned_outputs.tar.gz $u && break; sleep 10; done
  (cd $p && tar -xzf binned_outputs.tar.gz --wildcards "*square_008um/filtered_feature_bc_matrix.h5" "*square_008um/spatial/scalefactors_json.json" && echo "extracted $p")
done
echo CRC_DONE
