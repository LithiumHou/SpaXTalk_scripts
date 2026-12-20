# MOSTA mouse embryo (Stereo-seq bin50, 25 um spots): SpaXTalk per stage, then cohort across stages.
# Mouse databases: data/mouse_db (LRDB/RTDB from SpaXTalk *_mouse.rda; TFs = MGI orthologs of the human list).
# Usage: Rscript run_mosta.R EXPORT_ROOT RESULTS_ROOT ENGINE_DIR THREADS STAGE_MODE [CELL_TYPES] SAMPLE ...
#   STAGE_MODE = "core" (prepare + ccc only) or "full" (interaction, cohort, effects; CELL_TYPES comma-separated)
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
library(SpaXTalk)
a <- commandArgs(TRUE); exp_root <- normalizePath(a[1]); results <- a[2]; engine <- normalizePath(a[3])
threads <- as.integer(a[4]); mode <- a[5]
if (mode == "full") { cell_types <- strsplit(a[6], ",")[[1]]; samples <- a[-(1:6)] } else samples <- a[-(1:5)]
db_dir <- file.path(SPAX_WORK, "data/mouse_db")
db <- list(lr = file.path(db_dir, "LRDB.tsv"), rt = file.path(db_dir, "RTDB.tsv"), tf = file.path(db_dir, "TF_names.txt"))
dir.create(results, recursive = TRUE, showWarnings = FALSE); results <- normalizePath(results)
read_export <- function(dir) {
  genes <- readLines(file.path(dir, "genes.txt")); cells <- readLines(file.path(dir, "cells.txt"))
  m <- methods::as(Matrix::readMM(file.path(dir, "exp_data.mtx")), "CsparseMatrix"); dimnames(m) <- list(genes, cells)
  meta <- utils::read.csv(file.path(dir, "meta.csv"), stringsAsFactors = FALSE)
  ct <- utils::read.csv(file.path(dir, "celltypes.csv"), stringsAsFactors = FALSE)
  stopifnot(identical(meta$cell, cells), identical(ct$cell, cells))
  list(exp_data = m, meta = data.frame(x = meta$x, y = meta$y, celltype = ct$celltype0, row.names = cells))
}
states <- list()
for (s in samples) {
  root <- file.path(results, s); dir.create(root, showWarnings = FALSE)
  message(format(Sys.time()), " ", s)
  input <- if (file.exists(file.path(root, "inputs", "input.rds"))) readRDS(file.path(root, "inputs", "input.rds")) else
    spax_prepare(read_export(file.path(exp_root, s)), file.path(root, "inputs"), source_unit_um = 1, bin_um = 0,
                 annotation = "celltype", database = db)
  # 25 um spots: first ring at 25 um, second at ~50 um -> 50 um radius, 25 um decay.
  ccc <- if (file.exists(file.path(root, "core", "state.rds"))) readRDS(file.path(root, "core", "state.rds")) else
    spax_ccc(input, file.path(root, "core"), radius_um = 50, decay_scale_um = 25, engine = engine, threads = threads)
  if (mode != "full") next
  states[[s]] <- if (file.exists(file.path(root, "interaction", "state.rds"))) readRDS(file.path(root, "interaction", "state.rds")) else
    spax_interaction(ccc, cell_types = intersect(cell_types, unique(utils::read.csv(file.path(input$inputs, "meta.csv"))$annotation)), sample = s, condition = sub("_.*", "", s))
}
if (mode == "full") {
  cohort_dir <- file.path(results, "cohort")
  if (dir.exists(cohort_dir)) cohort_dir <- paste0(cohort_dir, "_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  L3 <- spax_cohort(states, cohort_dir); message("cohort: ", nrow(L3), " hypotheses")
  for (s in samples) if (!dir.exists(file.path(states[[s]]$root, "interaction_effects"))) spax_effects(states[[s]], cohort = L3)
}
message(format(Sys.time()), " done")
