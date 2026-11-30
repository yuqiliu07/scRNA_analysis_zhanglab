#!/usr/bin/env Rscript
# Step 24a: mouse gene sets from msigdbr, written as GMT (run once on the login node; needs internet).
#   GOBP          M5 GO:BP          (mouse-native MSigDB, db_species = "MM")
#   REACTOME      M2 CP:REACTOME    (mouse-native)
#   WIKIPATHWAYS  M2 CP:WIKIPATHWAYS (mouse-native)
#   HALLMARK      MH                (mouse-native)
#   KEGG          C2 CP:KEGG_LEGACY (human MSigDB; mouse-native has no KEGG) mapped to mouse orthologs
#                                   by msigdbr (species = "Mus musculus", db_species = "HS")
# Gene identifier: mouse gene symbol (gene_symbol), the same symbols as the Seurat object.
# Output: <GMT_DIR> ($SCRATCH/FSU_seq/reference/genesets)/mm_<collection>.gmt + genesets_info.csv
# Env: GMT_DIR
suppressPackageStartupMessages({ library(msigdbr); library(data.table) })
scratch <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
gmt_dir <- Sys.getenv("GMT_DIR", file.path(scratch, "FSU_seq/reference/genesets"))
dir.create(gmt_dir, showWarnings = FALSE, recursive = TRUE)

SETS <- list(GOBP = list(db = "MM", coll = "M5", sub = "GO:BP"),
             REACTOME = list(db = "MM", coll = "M2", sub = "CP:REACTOME"),
             WIKIPATHWAYS = list(db = "MM", coll = "M2", sub = "CP:WIKIPATHWAYS"),
             HALLMARK = list(db = "MM", coll = "MH", sub = NULL),
             KEGG = list(db = "HS", coll = "C2", sub = "CP:KEGG_LEGACY"))
info <- list()
for (nm in names(SETS)) {
  s <- SETS[[nm]]
  a <- list(species = "Mus musculus", db_species = s$db, collection = s$coll)
  if (!is.null(s$sub)) a$subcollection <- s$sub
  x <- as.data.table(do.call(msigdbr, a))
  x <- unique(x[!is.na(gene_symbol) & gene_symbol != "", .(gs_name, gs_url = if ("gs_url" %in% names(x)) gs_url else "", gene_symbol)])
  gs <- split(x$gene_symbol, x$gs_name)
  url <- x[, .(u = gs_url[1]), by = gs_name][match(names(gs), gs_name), u]
  lines <- vapply(seq_along(gs), function(i) paste(c(names(gs)[i], ifelse(is.na(url[i]) | url[i] == "", "NA", url[i]), sort(unique(gs[[i]]))), collapse = "\t"), "")
  f <- file.path(gmt_dir, sprintf("mm_%s.gmt", nm))
  writeLines(lines, f)
  sz <- lengths(lapply(gs, unique))
  info[[nm]] <- data.table(collection = nm, msigdb = paste(s$db, s$coll, if (is.null(s$sub)) "" else s$sub),
                           db_version = as.character(do.call(msigdbr_collections, list(db_species = s$db))$db_version[1]),
                           n_sets = length(gs), median_size = median(sz), n_genes = length(unique(x$gene_symbol)), file = basename(f))
  message(sprintf("%s: %d sets, %d genes -> %s", nm, length(gs), length(unique(x$gene_symbol)), f))
}
fwrite(rbindlist(info), file.path(gmt_dir, "genesets_info.csv"))
message("done")
