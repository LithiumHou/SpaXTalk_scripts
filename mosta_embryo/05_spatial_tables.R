# Spatial source tables for 5E/5F/5I, S5A/S5F/S5G, S6B/S6D/S6F (bin50) from the nie4 exports (bins_<section>.rds,
# effects_named_ / effect_cells_named_<section>.csv). Writes data/spatial_<section>.rds.
# Display grid: obsm['spatial'] is a rotated square lattice (25 um nearest-neighbour spacing, verified); coordinates are rotated
# by the lattice angle (estimated from nearest-neighbour vectors, modulo 90 degrees) so tiles are axis-aligned squares.
# Activity / graded scores as in spax_effect_map_data, within the receiving domain (bins with total > 0).
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
D0 <- file.path(SPAX_DOWNSTREAM, "MOSTA_Fig5"); OUT <- file.path(D0, "data"); NT <- file.path(D0, "nie4", "tables")
S <- c(paste0("E", c(9.5, 10.5, 11.5, 12.5, 13.5, 14.5, 15.5, 16.5), "_E1S1"), "E10.5_E2S1", "E11.5_E1S4", "E12.5_E2S1", "E13.5_E1S4", "E14.5_E2S1", "E15.5_E2S1", "E16.5_E2S1")
H <- list(FGF = c("Brain", "Fgf3=Fgfr2", "Fgf15=Fgfr2"), WNT = c("Brain", "Wnt7b=Fzd1", "Wnt5b=Fzd1"), Dlk1_Dll1 = c("Brain", "Dlk1=Notch1", "Dll1=Notch1"),
          Dlk1_Cntn1 = c("Brain", "Dlk1=Notch1", "Cntn1=Notch1"), Dll1_Dll3_Hes6 = c("Brain", "Dll1=Notch4", "Dll3=Notch4"), BMP = c("Connective tissue", "Bmp5=Acvr1", "Bmp7=Acvr1"))
score_of <- function(v) { a <- v > 0 & v >= 0.01 * stats::quantile(v, 0.95, names = FALSE); s <- numeric(length(v)); s[a] <- rank(v[a]) / sum(a); s }
lattice_angle <- function(x, y) {   # angle of nearest-neighbour vectors, modulo 90 degrees
  i <- sample(length(x), min(3000, length(x))); a <- numeric(0)
  for (k in i) { d <- (x - x[k])^2 + (y - y[k])^2; d[k] <- Inf; j <- which(abs(sqrt(d) - 25) < 1)
    if (length(j)) a <- c(a, atan2(y[j] - y[k], x[j] - x[k]) %% (pi / 2)) }
  m <- stats::median(a); if (m > pi / 4) m <- m - pi / 2; m }
ang <- list()
for (s in S) {
  f <- file.path(NT, paste0("bins_", s, ".rds")); if (!file.exists(f)) { message("missing ", f); next }
  d <- readRDS(f); set.seed(1); th <- lattice_angle(d$x, d$y); ang[[s]] <- th
  xr <- d$x * cos(-th) - d$y * sin(-th); yr <- d$x * sin(-th) + d$y * cos(-th)
  d$gx <- round(xr / 25) * 25; d$gy <- round(yr / 25) * 25
  stopifnot(!anyDuplicated(paste(d$gx, d$gy)))
  ef <- file.path(NT, paste0("effects_named_", s, ".csv")); E <- if (file.exists(ef)) read.csv(ef, stringsAsFactors = FALSE) else NULL
  EC <- if (!is.null(E)) read.csv(file.path(NT, paste0("effect_cells_named_", s, ".csv")), stringsAsFactors = FALSE) else NULL
  g <- c()
  for (id in names(H)) { h <- H[[id]]; ok <- d$annotation == h[1] & d$total > 0
    for (k in 1:2) { v <- numeric(nrow(d)); if (h[k + 1] %in% names(d)) v[ok] <- score_of(d[[h[k + 1]]][ok]); d[[paste0(id, "_s", k)]] <- v }
    d[[paste0(id, "_co")]] <- d[[paste0(id, "_s1")]] > 0 & d[[paste0(id, "_s2")]] > 0
    d[[paste0(id, "_l2")]] <- NA_real_
    if (!is.null(E) && id %in% E$id) { e <- E[E$id == id, ][1, ]; m <- EC[EC$id == id, ]; i <- match(m$cell, d$cell)
      d[[paste0(id, "_l2")]][i] <- m$log_effect / log(2); g[id] <- e$g_graded
      flip <- e$lr1 != h[2]; chk <- max(abs(d[[paste0(id, "_s1")]][i] - (if (flip) m$s2 else m$s1)), abs(d[[paste0(id, "_s2")]][i] - (if (flip) m$s1 else m$s2)))
      if (chk > 1e-8) message(s, " ", id, " score mismatch ", chk) } }
  attr(d, "g_graded") <- g; attr(d, "angle_deg") <- th * 180 / pi
  saveRDS(d, file.path(OUT, paste0("spatial_", s, ".rds")))
  message(s, ": angle ", round(th * 180 / pi, 2), " deg; Brain bins ", sum(d$annotation == "Brain"), "; FGF coactive ", sum(d$FGF_co), "; WNT coactive ", sum(d$WNT_co),
          "; fits ", paste(names(g), collapse = ","))
}
write.csv(data.frame(section = names(ang), angle_deg = unlist(ang) * 180 / pi), file.path(OUT, "lattice_angles.csv"), row.names = FALSE)
