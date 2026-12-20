# Spatial source tables for 6A, 6E-6H, S7B, S7E, S8F (16 um bins), from the nie4 exports (bins16_<patient>.rds,
# maps16_<patient>.rds) and the geometry of 01_geometry.py. Writes data/spatial16_<patient>.rds and data/neigh_*.csv.
# Activity and graded scores follow spax_effect_map_data: within a receiving annotation, bins with total count > 0;
# active = CCC > 0 and >= 1% of the 95th percentile; score = rank among active bins / number of active bins.
# Neighbourhood composition (6H): annotation fractions of the bins within 50 um of each receiver (focal bin excluded,
# 'Unassigned' kept in the denominator), averaged over receivers of a group; enrichment = log2((f_coactive + 1e-4) /
# (f_noncoactive + 1e-4)) against non-coactive receivers of the same annotation and region; 95% intervals from a
# 250 um square-block bootstrap (500 draws).
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
suppressPackageStartupMessages(library(Matrix))
D0 <- file.path(SPAX_DOWNSTREAM, "CRC_Fig6"); OUT <- file.path(D0, "data"); NT <- file.path(D0, "nie4", "tables")
geo <- read.csv(gzfile(file.path(OUT, "geometry16.csv.gz")), stringsAsFactors = FALSE)
for (k in names(geo)) if (is.character(geo[[k]]) && all(geo[[k]] %in% c("True", "False"))) geo[[k]] <- geo[[k]] == "True"
ch <- c("AREG=EGFR", "BTC=EGFR"); set.seed(7)
score_of <- function(v) { a <- v > 0 & v >= 0.01 * stats::quantile(v, 0.95, names = FALSE); s <- numeric(length(v)); s[a] <- rank(v[a]) / sum(a); s }
region_of <- function(d) {
  r <- rep(NA_character_, nrow(d)); t <- d$annotation == "Tumor"; e <- d$annotation == "Epithelium"; ok <- !is.na(d$dist_main) & !d$edge
  r[t & ok] <- ifelse(!d$mass_main[t & ok], "outside mass", ifelse(d$dist_main[t & ok] <= 100, "edge 0-100 um", ifelse(d$dist_main[t & ok] <= 300, "interior 100-300 um", "core >300 um")))
  r[e & ok] <- ifelse(d$periph50[e & ok], "adjacent (50 um periphery)", "other epithelium"); r
}
ANN <- c("Tumor", "Epithelium", "Fibroblasts", "Macrophages", "Endothelial", "SmoothMuscle", "T_NK", "B_Plasma", "Myeloid_other", "Glia", "Adipocyte", "Unassigned")
neighbour_frac <- function(d, r = 50, step = 16) {     # n x annotation matrix of neighbour fractions on the lattice
  key <- paste(round(d$x / step), round(d$y / step)); id <- setNames(seq_len(nrow(d)), key)
  off <- expand.grid(dx = -3:3, dy = -3:3); off <- off[(off$dx^2 + off$dy^2) * step^2 <= r^2 & !(off$dx == 0 & off$dy == 0), ]
  A <- factor(d$annotation, levels = ANN); M <- matrix(0, nrow(d), length(ANN), dimnames = list(NULL, ANN))
  for (o in seq_len(nrow(off))) { j <- id[paste(round(d$x / step) + off$dx[o], round(d$y / step) + off$dy[o])]; ok <- !is.na(j)
    M[cbind(which(ok), as.integer(A[j[ok]]))] <- M[cbind(which(ok), as.integer(A[j[ok]]))] + 1 }
  M / pmax(rowSums(M), 1)
}
for (s in c("P1CRC", "P2CRC", "P5CRC")) {
  f <- file.path(NT, paste0("bins16_", s, ".rds")); if (!file.exists(f)) { message("missing ", f); next }
  d <- readRDS(f); g <- geo[geo$sample == s, ]; d <- cbind(d, g[match(d$cell, g$cell), setdiff(names(g), c("sample", "cell"))])
  d$edge[is.na(d$edge)] <- TRUE
  for (k in 1:2) { d[[paste0("score", k)]] <- 0
    for (t in c("Tumor", "Epithelium")) { i <- d$annotation == t & d$total > 0; d[[paste0("score", k)]][i] <- score_of(d[[ch[k]]][i]) } }
  d$coactive <- d$score1 > 0 & d$score2 > 0; d$region <- region_of(d)
  ef <- file.path(NT, paste0("effects16_named_", s, ".csv")); d$l2 <- NA_real_; gfit <- c(Tumor = NA, Epithelium = NA)
  if (file.exists(ef)) { E <- read.csv(ef, stringsAsFactors = FALSE); EC <- read.csv(file.path(NT, paste0("effect_cells16_named_", s, ".csv")), stringsAsFactors = FALSE)
    for (t in c("Tumor", "Epithelium")) { h <- paste0(t, "|EGR1|EGFR|AREG + BTC"); if (!h %in% E$hypothesis) next
      gfit[t] <- E$g_graded[E$hypothesis == h]; m <- EC[EC$hypothesis == h, ]
      flip <- E$lr1[E$hypothesis == h] != ch[1]            # s1/s2 follow the effect's lr1/lr2 order
      i <- match(m$cell, d$cell); d$l2[i] <- m$log_effect / log(2)
      chk <- max(abs(d$score1[i] - (if (flip) m$s2 else m$s1)), abs(d$score2[i] - (if (flip) m$s1 else m$s2)))
      message(s, " ", t, ": ", nrow(m), " coactive bins in effect_cells; max score difference vs local scores ", signif(chk, 3),
              "; coactive (local) ", sum(d$coactive & d$annotation == t & d$total > 0)) } }
  attr(d, "g_graded") <- gfit
  saveRDS(d, file.path(OUT, paste0("spatial16_", s, ".rds")))
  # 6H neighbourhood composition (P1 main; all patients written)
  NF <- neighbour_frac(d)
  grp <- ifelse(d$annotation == "Tumor" & d$region %in% c("edge 0-100 um"), "Tumor edge", ifelse(d$annotation == "Tumor" & d$region == "core >300 um", "Tumor core",
          ifelse(d$annotation == "Epithelium" & d$region == "adjacent (50 um periphery)", "Adjacent epithelium", NA)))
  grp[d$total == 0] <- NA
  blk <- paste(floor(d$x / 250), floor(d$y / 250))
  res <- list()
  for (G in c("Tumor edge", "Tumor core", "Adjacent epithelium")) {
    i1 <- which(grp == G & d$coactive); i0 <- which(grp == G & !d$coactive)
    if (length(i1) < 10 || length(i0) < 10) { res[[G]] <- data.frame(group = G, neighbour = ANN, f_co = NA, f_non = NA, enr = NA, lo = NA, hi = NA, n_co = length(i1), n_non = length(i0)); next }
    f1 <- colMeans(NF[i1, , drop = FALSE]); f0 <- colMeans(NF[i0, , drop = FALSE]); en <- log2((f1 + 1e-4) / (f0 + 1e-4))
    b1 <- split(i1, blk[i1]); b0 <- split(i0, blk[i0]); bl <- union(names(b1), names(b0))
    bt <- replicate(500, { pick <- sample(bl, length(bl), replace = TRUE); j1 <- unlist(b1[pick]); j0 <- unlist(b0[pick])
      if (length(j1) < 2 || length(j0) < 2) return(rep(NA, length(ANN))); log2((colMeans(NF[j1, , drop = FALSE]) + 1e-4) / (colMeans(NF[j0, , drop = FALSE]) + 1e-4)) })
    res[[G]] <- data.frame(group = G, neighbour = ANN, f_co = f1, f_non = f0, enr = en, lo = apply(bt, 1, quantile, 0.025, na.rm = TRUE),
                           hi = apply(bt, 1, quantile, 0.975, na.rm = TRUE), n_co = length(i1), n_non = length(i0))
  }
  nb <- do.call(rbind, res); nb$sample <- s; write.csv(nb, file.path(OUT, paste0("neigh_", s, ".csv")), row.names = FALSE)
  # regional coactivity / effect summaries with block-bootstrap intervals (6G dots, S7E, S8F)
  cats <- d[!is.na(d$region) & d$total > 0, ]
  geoms <- c("main", "r100_f50", "r200_f50", "r150_f30", "r150_f70")
  rs <- do.call(rbind, lapply(geoms, function(gm) {
    dd <- d[d$total > 0 & d$annotation == "Tumor" & !d$edge & !is.na(d[[paste0("dist_", gm)]]), ]
    dd$reg <- ifelse(!dd[[paste0("mass_", gm)]], "outside mass", ifelse(dd[[paste0("dist_", gm)]] <= 100, "edge 0-100 um",
                ifelse(dd[[paste0("dist_", gm)]] <= 300, "interior 100-300 um", "core >300 um")))
    if (gm == "main") { ee <- d[d$total > 0 & d$annotation == "Epithelium" & !is.na(d$region), ]; ee$reg <- ee$region; dd <- rbind(dd, ee) }
    bk <- paste(floor(dd$x / 250), floor(dd$y / 250)); ub <- unique(bk); idx <- split(seq_len(nrow(dd)), bk)
    stat <- function(j) { x <- dd[j, ]; c(tapply(x$coactive, factor(x$reg, levels = REG), mean), tapply(x$l2, factor(x$reg, levels = REG), mean, na.rm = TRUE)) }
    REG <- c("edge 0-100 um", "interior 100-300 um", "core >300 um", "outside mass", "adjacent (50 um periphery)", "other epithelium")
    est <- stat(seq_len(nrow(dd))); bt <- replicate(500, stat(unlist(idx[sample(ub, length(ub), replace = TRUE)])))
    data.frame(sample = s, geometry = gm, region = REG, n_bins = as.numeric(table(factor(dd$reg, levels = REG))),
               n_coactive = as.numeric(tapply(dd$coactive, factor(dd$reg, levels = REG), sum)),
               frac = est[1:6], frac_lo = apply(bt[1:6, ], 1, quantile, 0.025, na.rm = TRUE), frac_hi = apply(bt[1:6, ], 1, quantile, 0.975, na.rm = TRUE),
               mean_l2 = est[7:12], l2_lo = apply(bt[7:12, ], 1, quantile, 0.025, na.rm = TRUE), l2_hi = apply(bt[7:12, ], 1, quantile, 0.975, na.rm = TRUE))
  }))
  write.csv(rs, file.path(OUT, paste0("regions_", s, ".csv")), row.names = FALSE)
  message("done ", s); print(rs[rs$geometry == "main", ])
}
