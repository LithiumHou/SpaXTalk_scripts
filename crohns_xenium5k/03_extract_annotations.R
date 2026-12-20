# Cell annotations (Level0 and Level3) and coordinates from the published Seurat object, all 19 sections.
.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
suppressMessages(library(SeuratObject))
rds <- SPAX_XENIUM_RDS
x <- readRDS(rds); md <- x@meta.data
out <- data.frame(cell = rownames(md), sample = md$SAMPLE, condition = md$TYPE, location = md$LOCATION,
                  level0 = md$CellAnnotation.Level0, level3 = md$CellAnnotation.Level3)
write.csv(out, gzfile(file.path(SPAX_DOWNSTREAM, "data/cell_annotations.csv.gz")), row.names = FALSE)
cat(nrow(out), "cells\n")
