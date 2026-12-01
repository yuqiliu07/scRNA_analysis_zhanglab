#!/usr/bin/env Rscript
# Step 24: gene-set enrichment of the step-21 cell-type DE (I4M vs WT): fgsea (GSEA) and ORA.
#
# Gene sets: <GMT_DIR>/mm_{GOBP,KEGG,REACTOME,WIKIPATHWAYS,HALLMARK}.gmt (step 24a, mouse symbols).
# Genes: technical and ambient genes (step-21 tags) are removed from every analysis (ranking, DEG
#   lists and universe), so that ribosomal / mitochondrial / ambient CM genes do not drive sets.
# GSEA (every tested cell type): fgseaMultilevel, ranking = sign(logFC) * -log10(PValue) over all tested
#   genes, minSize GSEA_MIN (15), maxSize GSEA_MAX (500) after restricting the sets to the ranked genes,
#   eps = 0; BH padj per cell type x collection (fgsea default).
# ORA (custom hypergeometric): DEGs = step-21 is_DEG (FDR < 0.05; step 21b: FDR < 0.1 and |logFC| >= 0.25), clean; run for all / up / down separately,
#   each only if it has >= ORA_MIN_DEG (15) genes. Universe = genes tested for that cell type (clean).
#   Sets restricted to the universe, size ORA_MIN (10) - ORA_MAX (500). P = phyper(k - 1, K, N - K, n,
#   lower.tail = FALSE); BH per cell type x direction x collection; significant = FDR <= ORA_FDR (0.05).
# Outputs
#   <ENR_DIR> ($SCRATCH/FSU_seq/work_dir/enrichment): gsea_all.csv.gz, ora_all.csv.gz (every set tested)
#   <TABLE_DIR>/enrichment: gsea_sig.csv (padj < GSEA_FDR 0.05), ora_sig.csv, enrichment_summary.csv
#   <FIG_DIR>/enrichment: gsea_<ct>.png (top NES per collection), ora_<ct>.png (top sets per direction)
# Env: DE21_DIR, GMT_DIR, ENR_DIR, TABLE_DIR, FIG_DIR, STATE_JSON, GSEA_MIN, GSEA_MAX, GSEA_FDR, ORA_MIN,
#      ORA_MAX, ORA_MIN_DEG, ORA_FDR, TOP_PLOT (10), COLLECTIONS, CELL_TYPES (subset; default all)
suppressPackageStartupMessages({ library(data.table); library(fgsea); library(ggplot2); library(BiocParallel); library(jsonlite) })
scratch    <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
de21_dir   <- Sys.getenv("DE21_DIR", file.path(scratch, "FSU_seq/work_dir/de_celltype"))
gmt_dir    <- Sys.getenv("GMT_DIR", file.path(scratch, "FSU_seq/reference/genesets"))
enr_dir    <- Sys.getenv("ENR_DIR", file.path(scratch, "FSU_seq/work_dir/enrichment"))
table_dir  <- file.path(Sys.getenv("TABLE_DIR", file.path(scratch, "FSU_seq/results/tables")), "enrichment")
fig_dir    <- file.path(Sys.getenv("FIG_DIR", file.path(scratch, "FSU_seq/results/figures")), "enrichment")
state_json <- Sys.getenv("STATE_JSON", file.path(scratch, "FSU_seq/pipeline_state.json"))
gsea_min <- as.integer(Sys.getenv("GSEA_MIN", "15")); gsea_max <- as.integer(Sys.getenv("GSEA_MAX", "500"))
gsea_fdr <- as.numeric(Sys.getenv("GSEA_FDR", "0.05"))
ora_min  <- as.integer(Sys.getenv("ORA_MIN", "10"));  ora_max  <- as.integer(Sys.getenv("ORA_MAX", "500"))
ora_mdeg <- as.integer(Sys.getenv("ORA_MIN_DEG", "15")); ora_fdr <- as.numeric(Sys.getenv("ORA_FDR", "0.05"))
top_plot <- as.integer(Sys.getenv("TOP_PLOT", "10"))
ncpu <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
for (d in c(enr_dir, table_dir, fig_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
COLLS <- strsplit(Sys.getenv("COLLECTIONS", "HALLMARK,KEGG,REACTOME,WIKIPATHWAYS,GOBP"), ",")[[1]]

read_gmt <- function(f) {
  l <- strsplit(readLines(f), "\t")
  setNames(lapply(l, function(x) unique(x[-(1:2)])), vapply(l, `[`, "", 1))
}
GS <- lapply(setNames(COLLS, COLLS), function(c) read_gmt(file.path(gmt_dir, sprintf("mm_%s.gmt", c))))
message(paste(sprintf("%s %d", COLLS, lengths(GS)), collapse = "; "))

de <- fread(file.path(de21_dir, "de_all_celltypes.csv.gz"))
de <- de[technical == FALSE & ambient == FALSE]
cts <- unique(de$cell_type)
if (Sys.getenv("CELL_TYPES") != "") cts <- intersect(cts, strsplit(Sys.getenv("CELL_TYPES"), ",")[[1]])

# ---- ORA helper ----
ora <- function(deg, universe, sets) {
  deg <- intersect(deg, universe); N <- length(universe); n <- length(deg)
  s2 <- lapply(sets, intersect, universe); K <- lengths(s2)
  s2 <- s2[K >= ora_min & K <= ora_max]; K <- lengths(s2)
  if (!length(s2)) return(data.table())
  hit <- lapply(s2, intersect, deg); k <- lengths(hit)
  p <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
  data.table(pathway = names(s2), set_size = K, n_overlap = k, n_deg = n, n_universe = N,
             fold_enrichment = round((k / n) / (K / N), 3), PValue = p, FDR = p.adjust(p, "BH"),
             genes = vapply(hit, function(g) paste(sort(g), collapse = "/"), ""))
}

gsea_res <- list(); ora_res <- list(); summ <- list()
bp <- if (ncpu > 1) MulticoreParam(ncpu) else SerialParam()
for (ct in cts) {
  d <- de[cell_type == ct & !is.na(PValue)]
  st <- d[, sign(logFC) * -log10(pmax(PValue, 1e-300))]
  names(st) <- d$gene
  st <- st[!duplicated(names(st))]
  set.seed(42); st <- sort(st + runif(length(st), -1e-9, 1e-9), decreasing = TRUE)   # break ties reproducibly
  for (cl in COLLS) {
    set.seed(42)
    r <- suppressWarnings(fgseaMultilevel(GS[[cl]], st, minSize = gsea_min, maxSize = gsea_max, eps = 0, BPPARAM = bp))
    if (nrow(r)) {
      r <- as.data.table(r)[, leadingEdge := vapply(leadingEdge, paste, "", collapse = "/")]
      gsea_res[[paste(ct, cl)]] <- cbind(cell_type = ct, collection = cl, r)
    }
  }
  degs <- d[is_DEG == TRUE]   # DEG definition of the input DE run
  sets_dir <- list(all = degs$gene, up = degs[logFC > 0, gene], down = degs[logFC < 0, gene])
  for (dr in names(sets_dir)) {
    if (length(sets_dir[[dr]]) < ora_mdeg) next
    for (cl in COLLS) {
      r <- ora(sets_dir[[dr]], d$gene, GS[[cl]])
      if (nrow(r)) ora_res[[paste(ct, dr, cl)]] <- cbind(cell_type = ct, direction = dr, collection = cl, r)
    }
  }
  g <- rbindlist(gsea_res[grepl(paste0("^", ct, " "), names(gsea_res))])
  summ[[ct]] <- data.table(cell_type = ct, n_genes_ranked = length(st), n_DEG_clean = nrow(degs),
                           n_up = sum(degs$logFC > 0), n_down = sum(degs$logFC < 0),
                           ora_run = paste(names(sets_dir)[lengths(sets_dir) >= ora_mdeg], collapse = ","),
                           gsea_sets_tested = nrow(g), gsea_sig = sum(g$padj < gsea_fdr, na.rm = TRUE),
                           gsea_sig_up = sum(g$padj < gsea_fdr & g$NES > 0, na.rm = TRUE),
                           gsea_sig_down = sum(g$padj < gsea_fdr & g$NES < 0, na.rm = TRUE))
  message(sprintf("%s: %d ranked genes, %d clean DEG; GSEA %d sets, %d padj < %.2f", ct, length(st), nrow(degs),
                  nrow(g), summ[[ct]]$gsea_sig, gsea_fdr))
}
gs_all <- rbindlist(gsea_res); or_all <- rbindlist(ora_res, fill = TRUE)
fwrite(gs_all, file.path(enr_dir, "gsea_all.csv.gz"))
fwrite(or_all, file.path(enr_dir, "ora_all.csv.gz"))
gs_sig <- gs_all[padj < gsea_fdr][order(cell_type, collection, padj)]
or_sig <- if (nrow(or_all)) or_all[FDR <= ora_fdr][order(cell_type, direction, collection, FDR)] else data.table()
fwrite(gs_sig, file.path(table_dir, "gsea_sig.csv"))
fwrite(or_sig, file.path(table_dir, "ora_sig.csv"))

summ <- rbindlist(summ)
if (nrow(or_all)) {
  os <- dcast(or_all[, .(n = sum(FDR <= ora_fdr)), by = .(cell_type, direction)], cell_type ~ direction, value.var = "n", fill = NA)
  setnames(os, setdiff(names(os), "cell_type"), paste0("ora_sig_", setdiff(names(os), "cell_type")))
  summ <- merge(summ, os, by = "cell_type", all.x = TRUE)
}
cs <- dcast(gs_sig[, .N, by = .(cell_type, collection)], cell_type ~ collection, value.var = "N", fill = 0)
if (nrow(cs)) { setnames(cs, setdiff(names(cs), "cell_type"), paste0("gsea_sig_", setdiff(names(cs), "cell_type"))); summ <- merge(summ, cs, by = "cell_type", all.x = TRUE) }
summ <- summ[match(cts, cell_type)]
fwrite(summ, file.path(table_dir, "enrichment_summary.csv"))
print(summ)

# ---- figures ----
short <- function(x, n = 60) { x <- gsub("_", " ", sub("^(GOBP|REACTOME|WP|HALLMARK|KEGG)_", "", x)); ifelse(nchar(x) > n, paste0(substr(x, 1, n - 3), "..."), x) }
for (ct in cts) {
  g <- gs_sig[cell_type == ct]
  if (nrow(g)) {
    g[, dir := sign(NES)]
    top <- g[order(padj)][, head(.SD, top_plot), by = .(collection, dir)]
    top[, lab := factor(paste0(short(pathway), " [", collection, "]"))]
    top[, lab := reorder(lab, NES)]
    p <- ggplot(top, aes(NES, lab, fill = -log10(padj))) + geom_col(width = 0.7) +
      geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
      scale_fill_gradient(low = "#c6dbef", high = "#08306b", name = "-log10 padj") +
      labs(x = "NES (> 0: up in I4M)", y = NULL, title = sprintf("%s: GSEA, I4M vs WT", ct),
           subtitle = sprintf("padj < %.2f; top %d per collection and direction; technical/ambient genes removed", gsea_fdr, top_plot)) +
      theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank())
    ggsave(file.path(fig_dir, sprintf("gsea_%s.png", ct)), p, width = 10, height = 0.16 * nrow(top) + 1.8, dpi = 150, limitsize = FALSE)
  }
  o <- if (nrow(or_sig)) or_sig[cell_type == ct] else data.table()
  if (nrow(o)) {
    top <- o[order(FDR)][, head(.SD, top_plot), by = .(direction, collection)]
    top[, lab := paste0(short(pathway), " [", collection, "]")]
    top[, lab := factor(lab, levels = unique(top[order(fold_enrichment)]$lab))]
    p <- ggplot(top, aes(fold_enrichment, lab, size = n_overlap, colour = -log10(FDR))) + geom_point() +
      facet_grid(direction ~ ., scales = "free_y", space = "free_y") +
      scale_colour_gradient(low = "#fcbba1", high = "#99000d", name = "-log10 FDR") +
      labs(x = "fold enrichment", y = NULL, size = "DEGs in set", title = sprintf("%s: ORA of clean DEGs, I4M vs WT", ct),
           subtitle = sprintf("hypergeometric, BH FDR <= %.2f; set size %d-%d; top %d per direction and collection", ora_fdr, ora_min, ora_max, top_plot)) +
      theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank())
    ggsave(file.path(fig_dir, sprintf("ora_%s.png", ct)), p, width = 10, height = 0.16 * nrow(top) + 2, dpi = 150, limitsize = FALSE)
  }
}

st <- if (file.exists(state_json)) read_json(state_json, simplifyVector = TRUE) else list(completed = character(0))
st$completed <- I(unique(c(as.character(st$completed), "step_24_enrichment")))
st$updated <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
st$step_24_enrichment <- list(script = "script/24_enrichment.R", collections = I(COLLS), gsea_size = I(c(gsea_min, gsea_max)),
                              ora_size = I(c(ora_min, ora_max)), ora_min_deg = ora_mdeg, n_gsea_sig = nrow(gs_sig), n_ora_sig = nrow(or_sig))
write_json(st, state_json, auto_unbox = TRUE, pretty = TRUE)
message("done")
