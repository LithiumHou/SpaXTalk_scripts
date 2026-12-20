#!/bin/bash
# CRC 16 um bins: export with aggregated author labels, then CCC (radius 35, decay 16 um) and interaction (Tumor, Epithelium).
W=${SPAX_WORK:-/datadrive/ssd1/zhouyu/work_1108}; H=$(cd "$(dirname "$0")" && pwd); export PATH=$W/env/spax-run/bin:$PATH; cd $W
for p in P1 P2 P5; do
  s=${p}CRC; E=data/visiumhd_crc/export16_$s
  until [ -f data/visiumhd_crc/$p/binned_outputs/square_016um/filtered_feature_bc_matrix.h5 ] && { [ $p = P1 ] || grep -q "extracted16 $p" logs/crc_extra.log; }; do sleep 30; done
  [ -f $E/qc.json ] || python $H/02_prep_bin16.py data/visiumhd_crc/$p $E $s data/visiumhd_crc/${s}_Metadata.parquet
  R_LIBS=$W/rlib Rscript -e "library(SpaXTalk); a <- commandArgs(TRUE); e <- a[1]; root <- file.path(\"results/visiumhd_crc_b16\", a[2])
    g <- readLines(file.path(e, \"genes.txt\")); cl <- readLines(file.path(e, \"cells.txt\"))
    m <- methods::as(Matrix::readMM(file.path(e, \"exp_data.mtx\")), \"CsparseMatrix\"); dimnames(m) <- list(g, cl)
    me <- utils::read.csv(file.path(e, \"meta.csv\")); ct <- utils::read.csv(file.path(e, \"celltypes.csv\"))
    inp <- spax_prepare(list(exp_data = m, meta = data.frame(x = me\$x, y = me\$y, celltype = ct\$celltype0, row.names = cl)), file.path(root, \"inputs\"), source_unit_um = 1, bin_um = 0, annotation = \"celltype\")
    cc <- spax_ccc(inp, file.path(root, \"core\"), radius_um = 35, decay_scale_um = 16, engine = \"$W/engine/release\", threads = 24)
    spax_interaction(cc, cell_types = c(\"Tumor\", \"Epithelium\"), sample = a[2], condition = \"CRC\"); message(\"done \", a[2])" $E $s
done
echo B16_DONE
