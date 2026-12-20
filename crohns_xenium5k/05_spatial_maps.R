# Spatial inputs for Figures 3-4 / S3-S4 from existing SpaXTalk outputs (no package code changed). Writes data/*.rds.
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
suppressPackageStartupMessages({ library(SpaXTalk); library(Matrix) })
RES <- file.path(SPAX_RESULTS, "xenium5k"); OUT <- file.path(SPAX_DOWNSTREAM, "data")
ann <- read.csv(gzfile(file.path(OUT, "cell_annotations.csv.gz")), stringsAsFactors = FALSE)
map <- function(s, ct, tf, lr1, lr2) {
  eff <- readRDS(file.path(RES, s, "interaction_effects", "state.rds"))
  d <- spax_effect_map_data(eff, ct, tf, lr1, lr2); attr(d, "sample") <- s; d
}
expr_of <- function(s, genes_wanted, cells) {          # log1p counts per 10,000, per cell
  st <- readRDS(file.path(RES, s, "core", "state.rds")); g <- readLines(file.path(st$inputs, "genes.txt"))
  cl <- readLines(file.path(st$inputs, "cells.txt"))
  X <- methods::as(Matrix::readMM(file.path(st$inputs, "exp_data.mtx")), "CsparseMatrix"); tot <- Matrix::colSums(X)
  miss <- setdiff(genes_wanted, g); if (length(miss)) message("not in panel: ", paste(miss, collapse = ", "))
  genes_wanted <- intersect(genes_wanted, g)
  j <- match(cells, cl); M <- as.matrix(t(X[match(genes_wanted, g), j, drop = FALSE]))
  colnames(M) <- genes_wanted; data.frame(cell = cells, total = tot[j], log1p(M / pmax(tot[j], 1) * 1e4), check.names = FALSE)
}
best_window <- function(x, y, w = 400) {               # w x w um window with the most points (grid search, 20 um steps)
  gx <- seq(min(x), max(x) - w, by = 20); gy <- seq(min(y), max(y) - w, by = 20)
  best <- c(-1, NA, NA)
  for (a in gx) { ix <- x >= a & x < a + w; if (!any(ix)) next
    for (b in gy) { k <- sum(ix & y >= b & y < b + w); if (k > best[1]) best <- c(k, a, b) } }
  c(xmin = best[2], xmax = best[2] + w, ymin = best[3], ymax = best[3] + w, n = best[1])
}

## Macrophage MAF example (cell context used by Supplementary Fig. 2b)
s6 <- "RUN1_SLIDE2_S6"
d <- map(s6, "Macrophages", "MAF", "IL16=CD4", "HLA-DRA=CD4")
win <- best_window(d$x[d$coactive], d$y[d$coactive]); print(win)
lv3 <- ann[ann$sample == s6, c("cell", "level3")]
ca <- attr(d, "cells_all"); ca$level3 <- lv3$level3[match(ca$cell, lv3$cell)]; attr(d, "cells_all") <- ca
core6 <- readRDS(file.path(RES, s6, "core", "state.rds"))
snd <- spax_sender_ccc(core6, lr = c("IL16=CD4", "HLA-DRA=CD4"), receivers = d$cell)
cat("sender table:", nrow(snd), "rows; check sums vs CCC:\n")
cc <- spax_read_matrix(core6, "ccc")[d$cell, c("IL16=CD4", "HLA-DRA=CD4")]
chk <- tapply(snd$value, list(snd$receiver, snd$lr), sum); chk[is.na(chk)] <- 0; rr <- rownames(chk)
print(summary(as.vector(abs(chk[rr, colnames(cc)] - cc[rr, ])))); cat("receivers with CCC>0 but no sender rows:", sum(rowSums(cc[setdiff(d$cell, rr), , drop = FALSE]) > 0), "\n")
rm(cc); gc()
ex6 <- expr_of(s6, c("MAF", "IL10", "CD4", "CD68", "CD3D", "CD3E", "IL16", "HLA-DRA", "CD14", "CD163", "C1QA"), ca$cell)
saveRDS(list(d = d, window = win, senders = snd, expr = ex6), file.path(OUT, "xenium5k_macrophage_spatial.rds"))

## Epithelial MYB examples (Fig. 3c and Supplementary Fig. 2b) (ULCER RUN3_SLIDE1_S2, HC RUN1_SLIDE2_S7) and all eligible sections for S4D
h_cross <- c("LAMC1=ITGB4", "NRG1=ITGB4"); h_mat <- c("LAMB3=ITGB4", "LAMC2=ITGB4")
st <- read.csv(file.path(OUT, "hypothesis_sections.csv"), stringsAsFactors = FALSE)
elig <- st$sample[st$hypothesis == "Epithelium|MYB|ITGB4|LAMC1 + NRG1" & st$status %in% c("significant", "nonsignificant")]
maps4 <- list()
for (s in elig) {
  e <- read.csv(file.path(RES, s, "interaction_effects", "effects.csv"), stringsAsFactors = FALSE)
  if (!any(e$tf == "MYB" & e$lr1 == h_cross[1] & e$lr2 == h_cross[2])) { message("no effects for ", s); next }
  maps4[[s]] <- map(s, "Epithelium", "MYB", h_cross[1], h_cross[2])
}
m2 <- list()
for (s in c("RUN3_SLIDE1_S2", "RUN1_SLIDE2_S7")) {
  e <- read.csv(file.path(RES, s, "interaction_effects", "effects.csv"), stringsAsFactors = FALSE)
  if (any(e$tf == "MYB" & e$lr1 == h_mat[1] & e$lr2 == h_mat[2])) m2[[s]] <- map(s, "Epithelium", "MYB", h_mat[1], h_mat[2])
}
exE <- expr_of("RUN3_SLIDE1_S2", c("LAMA3", "LAMB3", "LAMC2", "LAMC1", "ITGA6", "ITGB4", "MYB"),
               maps4[["RUN3_SLIDE1_S2"]]$cell)
saveRDS(list(cross = maps4, matrix = m2, expr = exE), file.path(OUT, "xenium5k_epithelium_spatial.rds"))
cat("fig4 sections:", names(maps4), "\n")
