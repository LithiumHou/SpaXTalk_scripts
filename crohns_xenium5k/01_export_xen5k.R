# Xenium Prime 5K Seurat v5 -> per-sample SpaXtalk inputs on this computer.
# Run from the Xenium project root (it holds data/CellChat_human.rda and data/KEGG_PPR_human.rda):
#   Rscript 01_export_xen5k.R [input.RDS] [output_dir]
suppressMessages({ library(SeuratObject); library(Matrix); library(FNN) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript scripts/export_xen5k.R [input.RDS] [output_dir]")
RDS <- if (length(args) >= 1L) args[[1]] else "data/downloads/xenium_fistula/xenium5k.seurat.RDS"
OUT <- if (length(args) >= 2L) args[[2]] else "outputs/rust_inputs_xen5k"
if (!file.exists(RDS)) stop("RDS not found: ", RDS, "; see docs/run_local.md for the download source")
for (path in c("data/CellChat_human.rda", "data/KEGG_PPR_human.rda")) {
  if (!file.exists(path)) stop("Required human prior database not found: ", path, "; copy it from this repository")
}
# Prior databases (human). Files use the neutral names LRDB.tsv/RTDB.tsv; the species is set by their content.
DBH <- NULL
if (file.exists("data/CellChat_human.rda")) {
  e <- new.env(); load("data/CellChat_human.rda", envir = e)
  f <- new.env(); load("data/KEGG_PPR_human.rda", envir = f)
  DBH <- list(lr = get("LRDB", envir = e), rt = get("RTDB", envir = f))
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
x <- readRDS(RDS)
a <- x[["XENIUM"]]
cnt_layers <- names(a@layers)[startsWith(names(a@layers), "counts.")]
md <- x@meta.data
# LogMap: cells x layers logical -> the global cells of each layer, in order
m <- as.matrix(slot(a@cells, ".Data"))
bymcell <- (nrow(m) == nrow(md))
cat("[", format(Sys.time()), "] LogMap:", paste(dim(m), collapse="x"), " bycell:", bymcell,
    " mcolnames head:", paste(head(colnames(m), 3), collapse=","), "\n")
cells_of <- list()
for (i in seq_along(cnt_layers)) {
  k <- cnt_layers[i]
  # Column names may or may not carry the 'counts.' prefix: match by name, fall back to position
  mc <- if (bymcell) colnames(m) else rownames(m)
  hit <- which(mc == k)
  if (length(hit) != 1) hit <- which(mc == sub("^counts\\.", "", k))
  if (length(hit) != 1) hit <- i
  idx <- as.integer(if (bymcell) which(m[, hit]) else which(m[hit, ]))
  cells_of[[k]] <- rownames(md)[idx]
}
rm(m); gc(verbose = FALSE)
cat("[", format(Sys.time()), "] layers:", length(cnt_layers), " cells:", ncol(md), "\n")
for (k in cnt_layers) {
  t0 <- Sys.time()
  L <- sub("^counts\\.", "", k)
  M <- a@layers[[k]]
  cn <- cells_of[[k]]
  stopifnot(ncol(M) == length(cn))
  mi <- match(cn, rownames(md))
  stopifnot(!any(is.na(mi)))
  xy <- as.matrix(md[mi, c("x", "y")])
  ct <- as.character(md[mi, "CellAnnotation.Level0"])
  ct[is.na(ct)] <- "Unknown"
  od <- file.path(OUT, L); dir.create(od, showWarnings = FALSE, recursive = TRUE)
  # Coordinates: Xenium microns / 10 = 10 um units (as in the earlier pipeline)
  xy <- xy / 10
  # Composition domains (same method as export_xen.R)
  lv <- sort(unique(ct))
  nn <- get.knn(xy / 1, k = 9)$nn.index
  n <- length(cn)
  O <- matrix(0, n, length(lv)); O[cbind(seq_len(n), match(ct, lv))] <- 1
  A <- sparseMatrix(i = rep(seq_len(n), each = 9), j = as.vector(t(nn)), x = 1/9)
  comp <- as.matrix(A %*% O)
  set.seed(42)
  K <- min(12, max(4, floor(n / 12000)))
  km <- kmeans(scale(comp), centers = K, nstart = 5, iter.max = 40)
  lab <- km$cluster
  dname <- character(K)
  for (kk in seq_len(K)) {
    m <- lab == kk
    fr <- tabulate(match(ct[m], lv), nbins = length(lv)) / max(1, sum(m))
    top1 <- lv[which.max(fr)]
    dname[kk] <- if (fr[which.max(fr)] >= 0.45)
      paste0(top1, sum(grepl(paste0("^", top1, "$"), dname)) + 1) else paste0("Domain", kk)
  }
  ann <- dname[lab]
  meta <- data.frame(cell = cn, x = xy[,1], y = -xy[,2], annotation = ann, stringsAsFactors = FALSE)
  write.csv(meta, file.path(od, "meta.csv"), row.names = FALSE, quote = FALSE)
  write.csv(data.frame(cell = cn, celltype0 = ct), file.path(od, "celltypes.csv"), row.names = FALSE, quote = FALSE)
  M <- as(M, "dgCMatrix"); dimnames(M) <- NULL
  genes <- Features(a)
  stopifnot(nrow(M) == length(genes))
  writeLines(as.character(genes), file.path(od, "genes.txt"))
  writeLines(cn, file.path(od, "cells.txt"))
  writeMM(M, file.path(od, "exp_data.mtx"))
  umis <- colSums(M); gdet <- colSums(M > 0)
  type <- unique(md[mi, "TYPE"]); loc <- unique(md[mi, "LOCATION"]); pat <- unique(md[mi, "SAMPLE_ID"])
  qc <- list(location = L, layer = k, sample_id = as.character(loc), patient = as.character(pat),
             disease = as.character(type), n = n,
             umi_median = median(umis), genes_median = median(gdet),
             domains = as.list(dname))
  js <- paste0("{", paste(sprintf("\"%s\": %s", names(qc),
        vapply(qc, function(v) if (is.list(v)) paste0("[", paste(sprintf("\"%s\"", v), collapse=","), "]")
               else if (is.numeric(v)) format(v) else paste0("\"", v, "\""), character(1))),
        collapse=","), "}")
  if (!is.null(DBH)) {
    write.table(DBH$lr, file.path(od, "LRDB.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(DBH$rt, file.path(od, "RTDB.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  writeLines(js, file.path(od, "qc.json"))
  cat("[", format(Sys.time()), "]", L, "n=", n, "K=", K, " type=", type,
      " t=", round(as.numeric(difftime(Sys.time(), t0, units="secs"))), "s\n")
}
cat("EXPORT5K_DONE\n")
