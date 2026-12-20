#!/bin/bash
D=${SPAX_WORK:-/datadrive/ssd1/zhouyu/work_1108}/data/visiumhd_crc; cd $D
for p in P2 P5; do (cd $p && tar -xzf binned_outputs.tar.gz --wildcards "*square_016um/filtered_feature_bc_matrix.h5" "*square_016um/spatial/tissue_positions.parquet" "*square_008um/spatial/tissue_positions.parquet" && echo "extracted16 $p"); done
mkdir -p P1seg; cd P1seg; B=https://cf.10xgenomics.com/samples/spatial-exp/4.0.1/Visium_HD_Human_Colon_Cancer
for f in barcode_mappings.parquet segmented_outputs.tar.gz; do for i in 1 2 3 4 5; do curl -sSL -C - --retry 5 -o $f $B/Visium_HD_Human_Colon_Cancer_$f && break; sleep 10; done; done
tar -tzf segmented_outputs.tar.gz | head -40 > seg_listing.txt
tar -xzf segmented_outputs.tar.gz --wildcards "*filtered_feature_cell_matrix.h5" "*cell_segmentations.geojson" 2>/dev/null; echo P1SEG_DONE
