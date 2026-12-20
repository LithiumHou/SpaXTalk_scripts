#!/bin/bash
# Export one or more MOSTA stages and run prepare + ccc (core) on nie4.
W=${SPAX_WORK:-/datadrive/ssd1/zhouyu/work_1108}; E=$W/env/spax-run; export PATH=$E/bin:$PATH
H=$(cd "$(dirname "$0")" && pwd); cd $W
for s in "$@"; do
  n=${s}_E1S1
  [ -f data/mosta/export/$n/qc.json ] || python $H/02_prep_mosta.py data/mosta/$n.MOSTA.h5ad data/mosta/export/$n $n
  R_LIBS=$W/rlib Rscript $H/03_run_spaxtalk.R data/mosta/export results/mosta engine/release 48 core $n
done
echo CORE_DONE "$@"
