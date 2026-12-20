# New calculations for the MOSTA Figure 5 / S5 / S6 plan, run on nie4 with SpaXTalk (package code unchanged).
# Inputs are the report runs (results/mosta/<section>, bin50, radius 50 um, decay 25 um); outputs go to mosta1110/.
# Usage: Rscript run_mosta1110.R effects|export|grn|norm
#   effects : spax_effects with the named hypotheses forced in (cohort table with q_all = 0), all 15 sections; per-bin effects
#   export  : per-bin CCC of named LR pairs, marker counts, and refit inputs (Brain Sox2 / Tcf7l2), all 15 sections
#   grn     : spax_ccc (same input and settings) -> spax_grn -> spax_paths for E12.5_E1S1
#   norm    : 10,000-normalized input -> spax_ccc; column means of CCC per receiving domain (raw and normalized), 15 sections
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
library(SpaXTalk)
W <- SPAX_WORK; X <- file.path(W, "mosta1110"); engine <- file.path(W, "engine", "release")
R0 <- file.path(W, "results", "mosta"); mode <- commandArgs(TRUE)[1]; threads <- 48L
S <- c(paste0("E", c(9.5, 10.5, 11.5, 12.5, 13.5, 14.5, 15.5, 16.5), "_E1S1"), "E10.5_E2S1", "E11.5_E1S4", "E12.5_E2S1", "E13.5_E1S4", "E14.5_E2S1", "E15.5_E2S1", "E16.5_E2S1")
dir.create(file.path(X, "tables"), recursive = TRUE, showWarnings = FALSE)
pairkey <- function(a, b) ifelse(a < b, paste(a, b), paste(b, a))
named <- data.frame(cell_type = c("Brain", "Brain", "Brain", "Brain", "Brain", "Connective tissue", "Brain", "Brain", "Brain"),
  tf = c("Sox2", "Tcf7l2", "Hes5", "Hes5", "Hes6", "Pitx2", "Sox2", "Tcf7l2", "Hes5"),
  lr1 = c("Fgf3=Fgfr2", "Wnt7b=Fzd1", "Dlk1=Notch1", "Dlk1=Notch1", "Dll1=Notch4", "Bmp5=Acvr1", "Fgf15=Fgfr2", "Fgf3=Fgfr2", "Dll1=Notch1"),
  lr2 = c("Fgf15=Fgfr2", "Wnt5b=Fzd1", "Dll1=Notch1", "Cntn1=Notch1", "Dll3=Notch4", "Bmp7=Acvr1", "Wnt7b=Fzd1", "Wnt5b=Fzd1", "Jag1=Notch2"),
  id = c("FGF", "WNT", "Dlk1_Dll1", "Dlk1_Cntn1", "Dll1_Dll3_Hes6", "BMP", "cross_Fgf15_Wnt7b_Sox2", "cross_Fgf3_Wnt5b_Tcf7l2", "Dll1_Jag1"))
named_lr <- unique(c(named$lr1, named$lr2, "Cntn1=Notch1", "Jag1=Notch1", "Dll3=Notch1"))
ccc_cols <- function(st, lr) {
  cells <- readLines(file.path(st$inputs, "cells.txt")); all <- readLines(file.path(st$core, "ccc_names_lr.txt"))
  lr <- intersect(lr, all); k <- match(lr, all)
  m <- SpaXTalk:::.ccc_columns(file.path(st$core, "ccc_values.f64"), length(cells), length(all), k)
  colnames(m) <- lr; rownames(m) <- cells; m
}
read_export <- function(dir, drop_zero = FALSE) {
  genes <- readLines(file.path(dir, "genes.txt")); cells <- readLines(file.path(dir, "cells.txt"))
  m <- methods::as(Matrix::readMM(file.path(dir, "exp_data.mtx")), "CsparseMatrix"); dimnames(m) <- list(genes, cells)
  meta <- utils::read.csv(file.path(dir, "meta.csv")); ct <- utils::read.csv(file.path(dir, "celltypes.csv"))
  keep <- if (drop_zero) Matrix::colSums(m) > 0 else rep(TRUE, ncol(m))
  list(exp_data = m[, keep, drop = FALSE], meta = data.frame(x = meta$x[keep], y = meta$y[keep], celltype = ct$celltype0[keep], row.names = cells[keep]))
}

if (mode == "effects") {
  for (s in S) {
    st <- readRDS(file.path(R0, s, "interaction", "state.rds")); out <- file.path(X, "results", "effects", s)
    r <- read.csv(file.path(st$interaction, "interaction_results.csv"))
    hk <- do.call(rbind, lapply(seq_len(nrow(named)), function(i) { z <- r[r$cell_type == named$cell_type[i] & r$tf == named$tf[i] &
      pairkey(r$lr1, r$lr2) == pairkey(named$lr1[i], named$lr2[i]) & !r$is_duplicate & !r$unstable, ]
      if (nrow(z)) data.frame(id = named$id[i], hypothesis = z$hypothesis[1]) else NULL }))
    if (is.null(hk)) { message(s, ": no named hypothesis testable"); next }
    sp <- strsplit(hk$hypothesis, "|", fixed = TRUE)
    coh <- data.frame(cell_type = sapply(sp, `[`, 1), tf = sapply(sp, `[`, 2), receptors = sapply(sp, `[`, 3), ligands = sapply(sp, `[`, 4), q_all = 0)
    if (!file.exists(file.path(out, "state.rds"))) spax_effects(st, out = out, cohort = coh)
    e <- read.csv(file.path(out, "effects.csv")); e <- merge(e, hk, by = "hypothesis")
    ec <- read.csv(file.path(out, "effect_cells.csv")); ec <- merge(ec, e[, c("cell_type", "tf", "lr1", "lr2", "hypothesis", "id")])
    write.csv(e, file.path(X, "tables", paste0("effects_named_", s, ".csv")), row.names = FALSE)
    write.csv(ec, file.path(X, "tables", paste0("effect_cells_named_", s, ".csv")), row.names = FALSE)
    message(format(Sys.time()), " effects ", s, ": ", nrow(e), " named fits")
  }
  message("EFFECTS_DONE")
}

if (mode == "export") {
  for (s in S) {
    st <- readRDS(file.path(R0, s, "interaction", "state.rds")); meta <- spax_meta(st)
    genes <- readLines(file.path(st$inputs, "genes.txt")); cells <- readLines(file.path(st$inputs, "cells.txt"))
    Xm <- methods::as(Matrix::readMM(file.path(st$inputs, "exp_data.mtx")), "CsparseMatrix"); tot <- Matrix::colSums(Xm)
    g6 <- intersect(c("Sox2", "Tcf7l2", "Neurog2", "Tubb3", "Hes5", "Hes6", "Pax6", "Nes", "Fgfr2", "Fzd1", "Fgf3", "Fgf15", "Wnt7b", "Wnt5b", "Pitx2", "Lrp6"), genes)
    G <- as.matrix(Matrix::t(Xm[match(g6, genes), , drop = FALSE])); colnames(G) <- paste0("n_", g6)
    cc <- ccc_cols(st, named_lr)
    d <- data.frame(cell = cells, x = meta[cells, "x"], y = meta[cells, "y"], annotation = meta[cells, "annotation"], total = tot, G, cc, check.names = FALSE)
    saveRDS(d, file.path(X, "tables", paste0("bins_", s, ".rds")))
    edges <- read.csv(file.path(st$interaction, "edges_used.csv")); all <- readLines(file.path(st$core, "ccc_names_lr.txt"))
    ref <- lapply(c("Sox2", "Tcf7l2"), function(tf) {
      recs <- unique(edges$From[edges$cell_type == "Brain" & edges$To == tf]); if (!length(recs)) return(NULL)
      ch <- unique(all[sub(".*=", "", all) %in% recs & sub("=.*", "", all) != sub(".*=", "", all)])
      i <- which(meta[cells, "annotation"] == "Brain" & tot > 0)
      list(tf = tf, cells = cells[i], xy = as.matrix(meta[cells[i], c("x", "y")]), y = as.numeric(Xm[match(tf, genes), i]),
           total = tot[i], ccc = ccc_cols(st, ch)[cells[i], , drop = FALSE], receptors = recs) })
    names(ref) <- c("Sox2", "Tcf7l2"); saveRDS(ref, file.path(X, "tables", paste0("refit_", s, ".rds")))
    message(format(Sys.time()), " export ", s)
  }
  message("EXPORT_DONE")
}

if (mode == "grn") {
  s <- "E12.5_E1S1"; root <- file.path(X, "results", "grn", s)
  input <- readRDS(file.path(R0, s, "inputs", "input.rds"))
  ccc <- if (file.exists(file.path(root, "core", "state.rds"))) readRDS(file.path(root, "core", "state.rds")) else
    spax_ccc(input, file.path(root, "core"), radius_um = 50, decay_scale_um = 25, engine = engine, threads = threads)
  grn <- if (file.exists(file.path(root, "core", "grn_names_edge.txt"))) readRDS(file.path(root, "core", "state.rds")) else spax_grn(ccc)
  if (!dir.exists(file.path(root, "paths"))) spax_paths(grn)
  message(format(Sys.time()), " GRN_DONE")
}

if (mode == "norm") {
  out <- list(); db_dir <- file.path(W, "data", "mouse_db")
  db <- list(lr = file.path(db_dir, "LRDB.tsv"), rt = file.path(db_dir, "RTDB.tsv"), tf = file.path(db_dir, "TF_names.txt"))
  for (s in S) {
    root <- file.path(X, "results", "norm", s)
    input <- if (file.exists(file.path(root, "inputs", "input.rds"))) readRDS(file.path(root, "inputs", "input.rds")) else
      spax_prepare(read_export(file.path(W, "data", "mosta", "export", s), drop_zero = TRUE), file.path(root, "inputs"),
                   source_unit_um = 1, bin_um = 0, mode = "normalized", annotation = "celltype", database = db)
    ccc <- if (file.exists(file.path(root, "core", "state.rds"))) readRDS(file.path(root, "core", "state.rds")) else
      spax_ccc(input, file.path(root, "core"), radius_um = 50, decay_scale_um = 25, engine = engine, threads = threads)
    raw <- readRDS(file.path(R0, s, "core", "state.rds"))
    for (k in c("raw", "normalized")) {
      st <- if (k == "raw") raw else ccc; ann <- spax_meta(st)
      cc <- spax_read_matrix(st, "ccc"); a <- ann[rownames(cc), "annotation"]; i <- a == "Brain"
      out[[paste(s, k)]] <- data.frame(sample = s, input = k, cell_type = "Brain", n_bins = sum(i), lr = colnames(cc), mean_ccc = colMeans(cc[i, , drop = FALSE]))
      rm(cc); gc()
    }
    write.csv(do.call(rbind, out), file.path(X, "tables", "norm_ccc_colmeans_brain.csv"), row.names = FALSE)
    message(format(Sys.time()), " norm ", s)
  }
  message("NORM_DONE")
}
