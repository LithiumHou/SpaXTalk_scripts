# Section-level and pooled tables used by Figures 3-4 and S3-S4 (reads existing SpaXTalk outputs; writes data/).
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
suppressPackageStartupMessages(library(SpaXTalk))
RES <- file.path(SPAX_RESULTS, "xenium5k"); OUT <- file.path(SPAX_DOWNSTREAM, "data")
samples <- read.csv(file.path(RES, "cohort", "samples.csv"), stringsAsFactors = FALSE)[, c("sample", "condition")]
L3 <- read.csv(file.path(RES, "cohort", "layer3.csv"), stringsAsFactors = FALSE, check.names = FALSE)
key3 <- function(d) paste(d$cell_type, d$tf, d$receptors, d$ligands, sep = "|")
pooled <- L3[is.finite(L3$q_all) & L3$q_all < 0.05, ]
maf <- "Macrophages|MAF|CD4|HLA-DRA + IL16"
hyps <- unique(c(key3(pooled), maf))
write.csv(L3[key3(L3) %in% hyps, ], file.path(OUT, "layer3_selected.csv"), row.names = FALSE)

# per-section status of each selected hypothesis
status <- do.call(rbind, lapply(samples$sample, function(s) {
  r <- read.csv(file.path(RES, s, "interaction", "interaction_results.csv"), stringsAsFactors = FALSE)
  u <- read.csv(file.path(RES, s, "interaction", "untested.csv"), stringsAsFactors = FALSE)
  ty <- read.csv(file.path(RES, s, "interaction", "types.csv"), stringsAsFactors = FALSE)
  do.call(rbind, lapply(hyps, function(h) {
    p <- strsplit(h, "|", fixed = TRUE)[[1]]
    x <- r[r$hypothesis == h & !r$is_duplicate, ]
    n_rec <- if (p[1] %in% ty$cell_type) ty$n_units[ty$cell_type == p[1]] else 0
    if (nrow(x)) {
      st <- if (x$unstable) "unstable" else if (x$significant) "significant" else "nonsignificant"
      data.frame(sample = s, hypothesis = h, cell_type = p[1], tf = p[2], label = x$label, status = st, reason = "",
                 n_receivers = n_rec, coactive = x$coactive, g = x$g_mle, se = x$se_mle, p = x$p_lrt, q = x$q_lrt, infl_top1 = x$infl_top1)
    } else {
      uu <- u[u$cell_type == p[1] & u$tf == p[2], ]
      why <- if (n_rec < 500) "fewer than 500 receivers" else if (nrow(uu)) uu$reason[1] else "pair below 100 coactive cells"
      data.frame(sample = s, hypothesis = h, cell_type = p[1], tf = p[2], label = NA, status = "untested", reason = why,
                 n_receivers = n_rec, coactive = NA, g = NA, se = NA, p = NA, q = NA, infl_top1 = NA)
    }
  }))
}))
status <- merge(status, samples, by = "sample")
lab <- setNames(L3$label[match(hyps, key3(L3))], hyps); status$label <- lab[status$hypothesis]
write.csv(status, file.path(OUT, "hypothesis_sections.csv"), row.names = FALSE)

# DerSimonian-Laird over all valid sections; check against spax_cohort, and leave-one-section-out
dl <- function(g, se) {
  w <- 1 / se^2; k <- length(g); gf <- sum(w * g) / sum(w); Q <- sum(w * (g - gf)^2)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  ws <- 1 / (se^2 + tau2); gr <- sum(ws * g) / sum(ws); c(g = gr, se = sqrt(1 / sum(ws)), k = k)
}
valid <- status[status$status %in% c("significant", "nonsignificant"), ]
chk <- do.call(rbind, lapply(hyps, function(h) { d <- valid[valid$hypothesis == h, ]; x <- dl(d$g, d$se)
  data.frame(hypothesis = h, g_dl = x[["g"]], g_cohort = L3$all_g[key3(L3) == h], k = x[["k"]], k_cohort = L3$n_samples[key3(L3) == h]) }))
print(chk, digits = 3)
loo <- do.call(rbind, lapply(hyps, function(h) {
  d <- valid[valid$hypothesis == h, ]
  do.call(rbind, lapply(seq_len(nrow(d)), function(i) { x <- dl(d$g[-i], d$se[-i])
    data.frame(hypothesis = h, omitted = d$sample[i], condition = d$condition[i], g = x[["g"]], se = x[["se"]], k = x[["k"]]) }))
}))
write.csv(loo, file.path(OUT, "leave_one_out.csv"), row.names = FALSE)

# raw-count CCC: column means over macrophages and epithelial cells in each section
if (!file.exists(file.path(OUT, "raw_ccc_colmeans.csv"))) {
  rows <- list()
  for (s in samples$sample) {
    st <- readRDS(file.path(RES, s, "core", "state.rds")); cc <- spax_read_matrix(st, "ccc"); ann <- spax_meta(st)$annotation
    for (t in intersect(c("Macrophages", "Epithelium"), unique(ann))) { i <- ann == t
      rows[[paste(s, t)]] <- data.frame(sample = s, cell_type = t, n_cells = sum(i), lr = colnames(cc), mean_ccc = colMeans(cc[i, , drop = FALSE])) }
    rm(cc); gc(); message(s)
  }
  write.csv(do.call(rbind, rows), file.path(OUT, "raw_ccc_colmeans.csv"), row.names = FALSE)
}
