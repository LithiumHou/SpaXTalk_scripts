# New calculations for the CRC Figure 6 / S7 / S8 plan, run on nie4 with SpaXTalk (package code unchanged).
# Inputs are the report runs (results/visiumhd_crc_b16/<patient>, 16 um bins, radius 35 um, decay 16 um); all outputs go to crc1110/.
# Usage: Rscript run_crc1110.R effects|export|senders|grn|norm|sens
#   effects : spax_effects with the named EGFR/GUCY2C hypotheses forced in (cohort table, q_all = 0), per patient;
#             per-bin effects of the named hypotheses (effect_cells.csv)
#   export  : per-bin CCC columns of named LR pairs (all bins), and refit inputs for the EGR1 model (Tumor, Epithelium)
#   senders : spax_sender_ccc for AREG=EGFR / BTC=EGFR into Tumor and Epithelium bins, summed by sender annotation
#   grn     : spax_ccc (same input and settings) -> spax_grn -> spax_paths for P1CRC
#   norm    : 10,000-normalized input -> spax_ccc; column means of CCC per receiving annotation
#   sens    : P1CRC neighbourhood settings -> spax_interaction (Tumor, Epithelium) -> spax_effects (AREG/BTC -> EGR1)
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
library(SpaXTalk)
W <- SPAX_WORK; X <- file.path(W, "crc1110"); engine <- file.path(W, "engine", "release")
B16 <- file.path(W, "results", "visiumhd_crc_b16"); mode <- commandArgs(TRUE)[1]; threads <- 48L
P <- c("P1CRC", "P2CRC", "P5CRC"); dir.create(file.path(X, "tables"), showWarnings = FALSE, recursive = TRUE)
hyp <- rbind(
  data.frame(cell_type = rep(c("Tumor", "Epithelium"), each = 3), tf = "EGR1", receptors = "EGFR",
             ligands = rep(c("AREG + BTC", "BTC + EREG", "AREG + TGFA"), 2)),
  data.frame(cell_type = "Epithelium", tf = "NME2", receptors = "GUCY2C", ligands = "GUCA2A + GUCA2B"))
hyp$q_all <- 0
named_lr <- c(paste0(c("AREG", "BTC", "EREG", "TGFA", "HBEGF", "EGF", "EPGN"), "=EGFR"), "GUCA2A=GUCY2C", "GUCA2B=GUCY2C",
              "MDK=ITGA6", "LAMB2=ITGA6", "LAMB3=ITGA6", "SPP1=CD44", "CXCL12=CXCR4", "TGFB1=TGFBR2", "PDGFB=PDGFRA", "PDGFB=PDGFRB")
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
  for (s in P) {
    st <- readRDS(file.path(B16, s, "interaction", "state.rds")); out <- file.path(X, "results", "effects16", s)
    eff <- if (file.exists(file.path(out, "state.rds"))) readRDS(file.path(out, "state.rds")) else spax_effects(st, out = out, cohort = hyp)
    # per-bin effects of the named hypotheses from effect_cells.csv (log_effect = g_graded * s1 * s2 in coactive bins);
    # graded scores are recomputed locally with the spax_effect_map_data rule (that helper is slow on this matrix size)
    e <- read.csv(file.path(out, "effects.csv")); e <- e[e$hypothesis %in% paste(hyp$cell_type, hyp$tf, hyp$receptors, hyp$ligands, sep = "|"), ]
    ec <- read.csv(file.path(out, "effect_cells.csv")); ec <- merge(ec, e[, c("cell_type", "tf", "lr1", "lr2", "hypothesis")])
    write.csv(e, file.path(X, "tables", paste0("effects16_named_", s, ".csv")), row.names = FALSE)
    write.csv(ec, file.path(X, "tables", paste0("effect_cells16_named_", s, ".csv")), row.names = FALSE)
    message(format(Sys.time()), " effects ", s, ": ", nrow(e), " named fits")
  }
  message("EFFECTS_DONE")
}

if (mode == "export") {
  for (s in P) {
    st <- readRDS(file.path(B16, s, "interaction", "state.rds")); meta <- spax_meta(st)
    genes <- readLines(file.path(st$inputs, "genes.txt")); cells <- readLines(file.path(st$inputs, "cells.txt"))
    Xm <- methods::as(Matrix::readMM(file.path(st$inputs, "exp_data.mtx")), "CsparseMatrix"); tot <- Matrix::colSums(Xm)
    cc <- ccc_cols(st, named_lr)
    g6 <- c("EGR1", "EGFR", "AREG", "BTC", "EREG", "TGFA", "HBEGF", "EPCAM", "CEACAM5", "VIM", "COL1A1", "PTPRC", "CD68", "MYB", "NME2", "GUCY2C")
    G <- as.matrix(Matrix::t(Xm[match(intersect(g6, genes), genes), , drop = FALSE])); colnames(G) <- paste0("n_", intersect(g6, genes))
    d <- data.frame(cell = cells, x = meta[cells, "x"], y = meta[cells, "y"], annotation = meta[cells, "annotation"], total = tot, G, cc, check.names = FALSE)
    saveRDS(d, file.path(X, "tables", paste0("bins16_", s, ".rds")))
    # refit inputs (EGR1, Tumor / Epithelium): CCC of every channel whose receptor has a KEGG edge to EGR1 in that type
    edges <- read.csv(file.path(st$interaction, "edges_used.csv"))
    all <- readLines(file.path(st$core, "ccc_names_lr.txt"))
    ref <- lapply(c("Tumor", "Epithelium"), function(t) {
      recs <- unique(edges$From[edges$cell_type == t & edges$To == "EGR1"])
      ch <- unique(all[sub(".*=", "", all) %in% recs & sub("=.*", "", all) != sub(".*=", "", all)])
      i <- which(meta[cells, "annotation"] == t & tot > 0)
      list(type = t, cells = cells[i], xy = as.matrix(meta[cells[i], c("x", "y")]), y = as.numeric(Xm[match("EGR1", genes), i]),
           total = tot[i], ccc = ccc_cols(st, ch)[cells[i], , drop = FALSE], receptors = recs)
    })
    names(ref) <- c("Tumor", "Epithelium"); saveRDS(ref, file.path(X, "tables", paste0("refit_EGR1_", s, ".rds")))
    message(format(Sys.time()), " export ", s)
  }
  message("EXPORT_DONE")
}

if (mode == "senders") {
  out <- list()
  for (s in P) {
    st <- readRDS(file.path(B16, s, "core", "state.rds")); meta <- spax_meta(st)
    rcv <- rownames(meta)[meta$annotation %in% c("Tumor", "Epithelium")]
    snd <- spax_sender_ccc(st, lr = c("AREG=EGFR", "BTC=EGFR", "EREG=EGFR", "TGFA=EGFR"), receivers = rcv)
    snd$receiver_type <- meta[snd$receiver, "annotation"]; snd$sender_type <- meta[snd$sender, "annotation"]
    a <- aggregate(value ~ lr + receiver_type + sender_type, snd, sum); a$sample <- s; out[[s]] <- a
    # check: sender contributions sum to the stored CCC
    cc <- ccc_cols(st, c("AREG=EGFR", "BTC=EGFR"))[rcv, ]
    chk <- tapply(snd$value[snd$lr %in% colnames(cc)], list(snd$receiver[snd$lr %in% colnames(cc)], snd$lr[snd$lr %in% colnames(cc)]), sum)
    chk[is.na(chk)] <- 0; message(s, " max |sum(sender) - CCC| = ", signif(max(abs(chk - cc[rownames(chk), colnames(chk)])), 3))
    rm(snd); gc()
  }
  write.csv(do.call(rbind, out), file.path(X, "tables", "sender_ccc_by_type.csv"), row.names = FALSE)
  message("SENDERS_DONE")
}

if (mode == "grn") {
  s <- "P1CRC"; root <- file.path(X, "results", "grn", s)
  input <- readRDS(file.path(B16, s, "inputs", "input.rds"))
  ccc <- if (file.exists(file.path(root, "core", "state.rds"))) readRDS(file.path(root, "core", "state.rds")) else
    spax_ccc(input, file.path(root, "core"), radius_um = 35, decay_scale_um = 16, engine = engine, threads = threads)
  grn <- if (file.exists(file.path(root, "core", "grn_names_edge.txt"))) readRDS(file.path(root, "core", "state.rds")) else spax_grn(ccc)
  if (!dir.exists(file.path(root, "paths"))) spax_paths(grn)
  message(format(Sys.time()), " GRN_DONE")
}

if (mode == "norm") {
  out <- list()
  for (s in P) {
    root <- file.path(X, "results", "norm", s)
    input <- if (file.exists(file.path(root, "inputs", "input.rds"))) readRDS(file.path(root, "inputs", "input.rds")) else
      spax_prepare(read_export(file.path(W, "data", "visiumhd_crc", paste0("export16_", s)), drop_zero = TRUE), file.path(root, "inputs"),
                   source_unit_um = 1, bin_um = 0, mode = "normalized", annotation = "celltype")
    ccc <- if (file.exists(file.path(root, "core", "state.rds"))) readRDS(file.path(root, "core", "state.rds")) else
      spax_ccc(input, file.path(root, "core"), radius_um = 35, decay_scale_um = 16, engine = engine, threads = threads)
    raw <- readRDS(file.path(B16, s, "core", "state.rds"))
    for (k in c("raw", "normalized")) {
      st <- if (k == "raw") raw else ccc; ann <- spax_meta(st); cc <- ccc_cols(st, named_lr)
      ann <- ann[rownames(cc), "annotation"]
      out[[paste(s, k)]] <- do.call(rbind, lapply(c("Tumor", "Epithelium"), function(t) { i <- ann == t
        data.frame(sample = s, input = k, cell_type = t, n_bins = sum(i), lr = colnames(cc), mean_ccc = colMeans(cc[i, , drop = FALSE])) }))
    }
    write.csv(do.call(rbind, out), file.path(X, "tables", "norm_ccc_colmeans.csv"), row.names = FALSE)
  }
  message(format(Sys.time()), " NORM_DONE")
}

if (mode == "sens") {
  s <- "P1CRC"; base <- readRDS(file.path(B16, s, "inputs", "input.rds"))
  h <- hyp[hyp$ligands == "AREG + BTC", ]
  sets <- list(r25_d16 = c(25, 16, 0), r50_d16 = c(50, 16, 0), r35_d8 = c(35, 8, 0), r35_d32 = c(35, 32, 0), r35_d16_self = c(35, 16, 1))
  for (k in names(sets)) {
    root <- file.path(X, "results", "sens", k); p <- sets[[k]]; message(format(Sys.time()), " ", k)
    ccc <- if (file.exists(file.path(root, "core", "state.rds"))) readRDS(file.path(root, "core", "state.rds")) else
      spax_ccc(base, file.path(root, "core"), radius_um = p[1], decay_scale_um = p[2], self_neighbor = p[3] == 1, engine = engine, threads = threads)
    st <- if (file.exists(file.path(root, "interaction", "state.rds"))) readRDS(file.path(root, "interaction", "state.rds")) else
      spax_interaction(ccc, cell_types = c("Tumor", "Epithelium"), sample = paste(s, k, sep = "_"), condition = "CRC")
    if (!dir.exists(file.path(root, "interaction_effects"))) spax_effects(st, cohort = h)
  }
  message(format(Sys.time()), " SENS_DONE")
}
