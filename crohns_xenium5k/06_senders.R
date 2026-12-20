# Story analyses for the Crohn's epithelial MYB crosstalk (no package code changed).
# For every section with an engine test of (LAMC1->ITGB4) x (NRG1->ITGB4) -> MYB in Epithelium:
#  1. refit null / interaction models with the engine's definitions (as in 02_maf_four_groups.R) and check g against the engine;
#  2. four activity groups: observed vs null-expected MYB, and standardized predictions (with and without g);
#  3. per-cell table (subtype, activity, MYB, null expectation) for subtype-resolved summaries;
#  4. neighbour counts within 50 um by level0 type and fibroblast subtype;
#  5. sender cell types of NRG1->ITGB4 and LAMC1->ITGB4 for coactive receivers.
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
suppressPackageStartupMessages({ library(SpaXTalk); library(Matrix); library(RSpectra); library(data.table) })
RES <- file.path(SPAX_RESULTS, "xenium5k"); OUT <- file.path(SPAX_DOWNSTREAM, "data/story")
dir.create(OUT, showWarnings = FALSE)
ann <- fread(cmd = paste("gzip -dc", file.path(SPAX_DOWNSTREAM, "data/cell_annotations.csv.gz")))
type <- "Epithelium"; tf <- "MYB"; ch1 <- "LAMC1=ITGB4"; ch2 <- "NRG1=ITGB4"

knn <- function(xy, k, chunk = 800) {
  res <- matrix(0L, nrow(xy), k)
  for (st0 in seq(1, nrow(xy), by = chunk)) { ii <- st0:min(nrow(xy), st0 + chunk - 1)
    d <- outer(xy[ii, 1], xy[, 1], "-")^2 + outer(xy[ii, 2], xy[, 2], "-")^2
    d[cbind(seq_along(ii), ii)] <- Inf
    res[ii, ] <- t(apply(d, 1, function(r) order(r, seq_along(r))[1:k])) }
  res }
irls <- function(D, y, off, ridge = 1, beta = NULL) {
  q <- ncol(D); if (is.null(beta)) { beta <- rep(0, q); beta[1] <- log(max(sum(y) / sum(exp(off)), 1e-12)) }
  dev <- function(mu, b) 2 * sum(ifelse(y > 0, y * log(y / mu), 0) - (y - mu)) + ridge * sum(b[-1]^2)
  mu <- exp(pmin(pmax(off + D %*% beta, -30), 30))[, 1]; d0 <- dev(mu, beta)
  for (it in 1:50) {
    eta <- pmin(pmax(off + D %*% beta, -30), 30)[, 1]; mu <- exp(eta); z <- eta - off + (y - mu) / mu
    a <- crossprod(D, D * mu); diag(a)[-1] <- diag(a)[-1] + ridge; beta <- solve(a, crossprod(D, mu * z))[, 1]
    mu <- exp(pmin(pmax(off + D %*% beta, -30), 30))[, 1]; d1 <- dev(mu, beta)
    if (abs(d1 - d0) / (abs(d1) + 0.1) < 1e-8) break; d0 <- d1 }
  list(beta = beta, mu = mu, it = it)
}
# neighbour counts within r (um) by label, grid hashing
neigh_counts <- function(qxy, axy, alab, r = 50, self_ids = NULL, all_ids = NULL) {
  labs <- sort(unique(alab)); L <- match(alab, labs)
  gx <- floor(axy[, 1] / r); gy <- floor(axy[, 2] / r); key <- paste(gx, gy)
  buckets <- split(seq_len(nrow(axy)), key)
  qgx <- floor(qxy[, 1] / r); qgy <- floor(qxy[, 2] / r)
  M <- matrix(0L, nrow(qxy), length(labs), dimnames = list(NULL, labs))
  for (i in seq_len(nrow(qxy))) {
    cand <- unlist(buckets[paste(rep(qgx[i] + -1:1, 3), rep(qgy[i] + -1:1, each = 3))], use.names = FALSE)
    if (!length(cand)) next
    d2 <- (axy[cand, 1] - qxy[i, 1])^2 + (axy[cand, 2] - qxy[i, 2])^2
    keep <- cand[d2 <= r^2 & d2 > 0]
    if (length(keep)) { tb <- tabulate(L[keep], length(labs)); M[i, ] <- tb }
  }
  M
}

eng_all <- list(); groups <- list(); preds <- list(); cellt <- list(); neigh <- list(); snd_all <- list()
for (s in grep("^RUN", list.files(RES), value = TRUE)) {
  eng <- read.csv(file.path(RES, s, "interaction", "interaction_results.csv"), stringsAsFactors = FALSE)
  eng <- eng[eng$cell_type == type & eng$tf == tf & ((eng$lr1 == ch1 & eng$lr2 == ch2) | (eng$lr1 == ch2 & eng$lr2 == ch1)), ]
  if (!nrow(eng)) next
  t0 <- Sys.time()
  st <- readRDS(file.path(RES, s, "core", "state.rds"))
  meta <- spax_meta(st); cells <- rownames(meta)
  genes <- readLines(file.path(st$inputs, "genes.txt"))
  X <- methods::as(Matrix::readMM(file.path(st$inputs, "exp_data.mtx")), "CsparseMatrix"); tot <- Matrix::colSums(X)
  idx <- which(meta$annotation == type & tot > 0); n <- length(idx)
  cc <- spax_read_matrix(st, "ccc"); lrn <- colnames(cc); first <- !duplicated(lrn)
  lig <- sub("=.*", "", lrn); rec <- sub(".*=", "", lrn); usable <- which(first & lig != rec)
  act <- function(k) { v <- cc[idx, k]; th <- 0.01 * stats::quantile(v, 0.95, type = 7, names = FALSE); v > 0 & v >= th }
  edges <- read.csv(file.path(RES, s, "interaction", "edges_used.csv"), stringsAsFactors = FALSE)
  recs <- unique(edges$From[edges$cell_type == type & edges$To == tf])
  chans <- usable[rec[usable] %in% recs]
  A <- sapply(chans, act); colnames(A) <- lrn[chans]; cnt <- colSums(A)
  cand <- list(); k100 <- which(cnt >= 100)
  for (a in seq_along(k100)) for (b in seq_along(k100)) if (b > a) {
    i <- k100[a]; j <- k100[b]; co <- sum(A[, i] & A[, j])
    if (co >= 100 && !(tf %in% c(rec[chans[c(i, j)]], lig[chans[c(i, j)]]))) cand[[length(cand) + 1]] <- c(i, j) }
  mains <- which(cnt >= 50); mains <- mains[order(-cnt[mains], colnames(A)[mains])][seq_len(min(16, length(mains)))]
  for (p in cand) for (k in p) if (!(k %in% mains)) mains <- c(mains, k)
  xy <- as.matrix(meta[cells[idx], c("x", "y")])
  nb <- knn(xy, 10)
  W <- sparseMatrix(i = rep(seq_len(n), 10), j = as.vector(nb), x = 1, dims = c(n, n)); W <- ((W + t(W)) > 0) * 1
  cen <- function(v) v - mean(v)
  ev <- eigs_sym(function(v, args) cen(as.vector(W %*% cen(v))), k = 30, n = n, which = "LA", opts = list(maxitr = 3000))
  phi <- ev$vectors
  y <- as.numeric(X[match(tf, genes), idx]); off <- log(pmax(tot[idx], 1))
  zoff <- (off - mean(off)) / sqrt(mean((off - mean(off))^2))
  D <- cbind(1, zoff, A[, mains] * 1, phi)
  colnames(D) <- c("int", "zoff", colnames(A)[mains], paste0("ev", seq_len(ncol(phi))))
  a1 <- A[, ch1]; a2 <- A[, ch2]
  null <- irls(D, y, off); Dt <- cbind(D, inter = a1 * a2)
  test <- irls(Dt, y, off, beta = c(null$beta, 0)); g <- tail(test$beta, 1)
  cat(sprintf("%s n=%d mains=%d g_refit=%.3f g_engine=%.3f expP_refit=%.1f expP_engine=%.1f obs=%d [%0.1f min]\n", s, n, length(mains), g,
              eng$g_mle, sum(null$mu[a1 & a2]), eng$exp_P, sum(y[a1 & a2]), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  eng_all[[s]] <- data.frame(sample = s, condition = eng$condition, n = n, g_engine = eng$g_mle, se_engine = eng$se_mle,
                             q_engine = eng$q_lrt, g_refit = g, coactive = sum(a1 & a2))
  grp <- ifelse(a1 & a2, "both", ifelse(a1, "LAMC1 only", ifelse(a2, "NRG1 only", "neither")))
  groups[[s]] <- do.call(rbind, lapply(c("neither", "LAMC1 only", "NRG1 only", "both"), function(k) { i <- grp == k
    data.frame(sample = s, condition = eng$condition, group = k, n_cells = sum(i), observed = sum(y[i]), expected = sum(null$mu[i]),
               expected_full = sum(test$mu[i])) }))
  # standardized predictions (per cell mean) in the four states, with and without g
  ps <- function(fit, Dfull, has_int, states) {
    mu <- fit$mu; p <- ncol(Dfull); ph <- sum((y - mu)^2 / mu) / (length(y) - p)
    a <- crossprod(Dfull, Dfull * mu); diag(a)[-1] <- diag(a)[-1] + 1; V <- ph * solve(a)
    j1 <- which(colnames(Dfull) == ch1); j2 <- which(colnames(Dfull) == ch2)
    do.call(rbind, lapply(states, function(st_) { Ds <- Dfull; Ds[, j1] <- st_[1]; Ds[, j2] <- st_[2]; if (has_int) Ds[, p] <- st_[3]
      m <- exp(pmin(pmax(off + Ds %*% fit$beta, -30), 30))[, 1]; pr <- mean(m)
      gr <- colMeans(Ds * m) / pr; se <- sqrt(drop(t(gr) %*% V %*% gr))
      data.frame(lamc1 = st_[1], nrg1 = st_[2], inter = st_[3], pred = pr, log_pred = log(pr), se_log = se) }))
  }
  pt <- ps(test, Dt, TRUE, list(c(0, 0, 0), c(1, 0, 0), c(0, 1, 0), c(1, 1, 1))); pt$model <- "With interaction term"
  pc <- ps(test, Dt, TRUE, list(c(1, 1, 0))); pc$model <- "g set to 0"
  pp <- rbind(pt, pc); pp$sample <- s; pp$condition <- eng$condition; preds[[s]] <- pp
  # per-cell table
  cid <- cells[idx]; a3 <- ann[ann$sample == s, ]
  cellt[[s]] <- data.table(sample = s, condition = eng$condition, cell = cid, x = xy[, 1], y = xy[, 2],
                           level3 = a3$level3[match(cid, a3$cell)], lamc1 = a1, nrg1 = a2, myb = y, total = tot[idx],
                           mu_null = null$mu, mu_full = test$mu)
  # neighbours within 50 um: level0 types, fibroblasts split by subtype
  aa <- a3[match(cells, a3$cell), ]; lab <- ifelse(aa$level0 == "Fibroblasts", paste0("Fib: ", aa$level3), aa$level0)
  lab[is.na(lab)] <- "Unassigned"
  M <- neigh_counts(xy, as.matrix(meta[, c("x", "y")]), lab, 50)
  neigh[[s]] <- data.table(sample = s, cell = cid, M)
  # senders of the two inputs for coactive receivers
  co_cells <- cid[a1 & a2]
  if (length(co_cells)) {
    sn <- spax_sender_ccc(st, lr = c(ch1, ch2), receivers = co_cells)
    sn <- as.data.table(sn); scol <- intersect(c("sender", "sender_cell", "source"), names(sn))[1]
    sn[, sender_label := lab[match(get(scol), cells)]]
    snd_all[[s]] <- sn[, .(value = sum(value)), by = .(lr, sender_label)][, sample := s]
  }
  rm(cc, X, W); gc()
}
eng_all <- do.call(rbind, eng_all); groups <- do.call(rbind, groups); preds <- do.call(rbind, preds)
fwrite(eng_all, file.path(OUT, "x_refit_check.csv")); fwrite(groups, file.path(OUT, "x_four_groups.csv"))
fwrite(preds, file.path(OUT, "x_model_contrast.csv"))
fwrite(rbindlist(cellt), file.path(OUT, "x_cells.csv.gz"))
fwrite(rbindlist(neigh, fill = TRUE), file.path(OUT, "x_neigh50.csv.gz"))
fwrite(rbindlist(snd_all, fill = TRUE), file.path(OUT, "x_senders.csv"))
print(eng_all)
