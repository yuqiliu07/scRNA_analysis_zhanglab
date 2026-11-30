#!/usr/bin/env Rscript
# Step 19: subclustering of one compartment of the final annotated object (step 17).
#
#   COMPARTMENT  cell types (cell_type_final)                         resolution
#   CM           Cardiomyocyte                                        0.8
#   EC           Endothelial, Endocardial, Lymphatic_EC, Epicardial   0.5
#   Fib          Fibroblast                                           0.5
#   Mural        Pericyte, SMC                                        0.5
#   Immune       Macrophage, Lymphocyte                               0.5
#
# Per compartment:
#   HVG 2000 after removing technical and ambient genes. Per-sample vst on the CellBender counts;
#     genes ranked by the number of samples in which they are in the top 2000, then by median rank
#     (the Seurat SelectIntegrationFeatures rule).
#     technical: ^mt-, ^Rp[ls], Gm42418, Cmss1, Lars2, Malat1, AY036118 (rRNA-overlapping like Gm42418)
#     ambient:   top AMBIENT_TOP (50) genes of the CellBender ambient profile (global_latents/
#                ambient_expression, mean of the 8 samples). Each gene is assigned to the cell type with
#                the highest mean normalised expression in the final object; a compartment excludes
#                only ambient genes from OTHER cell types (CM genes such as Ttn / Myh6 / Myl2 are
#                removed from the non-CM compartments but kept for CM subclustering).
#   ScaleData on HVG, PCA 30, Harmony by sample (orig.ident) on PCs 1-30, UMAP (20 neighbours),
#   FindNeighbors k = 20 on harmony 1-30, Leiden (igraph, modularity, 2 iterations, seed 42) at the
#   compartment resolution; clusters < MIN_CLUSTER_SIZE (10) nuclei are merged into the neighbours'
#   cluster. Clusters numbered by size (0 = largest).
#   FindAllMarkers: Wilcoxon, only.pos, logfc.threshold 0.5, min.pct 0.1; top 40 per cluster
#   (p_val_adj < 0.05, ordered by avg_log2FC).
#
# Outputs (<OUT_DIR> = $SCRATCH/FSU_seq/work_dir/subcluster/<COMPARTMENT>):
#   <comp>_subcluster.rds          compartment object (counts/data, pca, harmony, umap, subcluster)
#   <comp>_subcluster_cells.csv.gz cell, sample, cell_type_final, rescued_cluster, subcluster
#   <comp>_markers_all.csv         all FindAllMarkers rows
#   <comp>_excluded_genes.csv      technical / ambient genes removed before HVG selection
# (<TABLE_DIR>/subcluster, <FIG_DIR>/subcluster; uploaded to Drive results|plots/subcluster)
#   <comp>_markers_top40.csv, <comp>_cluster_summary.csv
#   <comp>_umap.png (cluster | sample | cell type), <comp>_dotplot.png (top 3 markers per cluster)
# Usage: COMPARTMENT=CM Rscript 19_subcluster.R  (or SLURM_ARRAY_TASK_ID 0-4 = CM EC Fib Mural Immune)
# Env: FINAL_RDS, CB_ROOT, OUT_ROOT, TABLE_DIR, FIG_DIR, RESOLUTION (overrides the table),
#      N_HVG (2000), N_PCS (30), N_NEIGHBORS (20), AMBIENT_TOP (50), MIN_CLUSTER_SIZE (10),
#      TOP_MARKERS (40), LOGFC (0.5)
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(harmony); library(igraph); library(Matrix)
  library(data.table); library(ggplot2); library(patchwork); library(rhdf5)
})
options(Seurat.object.assay.version = "v5")

COMP <- list(CM = list(types = "Cardiomyocyte", res = 0.8),
             EC = list(types = c("Endothelial", "Endocardial", "Lymphatic_EC", "Epicardial"), res = 0.5),
             Fib = list(types = "Fibroblast", res = 0.5),
             Mural = list(types = c("Pericyte", "SMC"), res = 0.5),
             Immune = list(types = c("Macrophage", "Lymphocyte"), res = 0.5))
comp <- Sys.getenv("COMPARTMENT", "")
if (comp == "") comp <- names(COMP)[as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "-1")) + 1]
if (is.na(comp) || !comp %in% names(COMP)) stop("set COMPARTMENT to one of ", paste(names(COMP), collapse = ", "))

scratch   <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
final_rds <- Sys.getenv("FINAL_RDS", file.path(scratch, "FSU_seq/work_dir/merged/final_annotated.rds"))
cb_root   <- Sys.getenv("CB_ROOT", file.path(scratch, "FSU_seq/work_dir/cellbender_mm10"))
out_dir   <- file.path(Sys.getenv("OUT_ROOT", file.path(scratch, "FSU_seq/work_dir/subcluster")), comp)
table_dir <- file.path(Sys.getenv("TABLE_DIR", file.path(scratch, "FSU_seq/results/tables")), "subcluster")
fig_dir   <- file.path(Sys.getenv("FIG_DIR", file.path(scratch, "FSU_seq/results/figures")), "subcluster")
resolution <- as.numeric(Sys.getenv("RESOLUTION", COMP[[comp]]$res))
n_hvg     <- as.integer(Sys.getenv("N_HVG", "2000"))
n_pcs     <- as.integer(Sys.getenv("N_PCS", "30"))
n_nb      <- as.integer(Sys.getenv("N_NEIGHBORS", "20"))
amb_top   <- as.integer(Sys.getenv("AMBIENT_TOP", "50"))
min_size  <- as.integer(Sys.getenv("MIN_CLUSTER_SIZE", "10"))
top_n     <- as.integer(Sys.getenv("TOP_MARKERS", "40"))
logfc     <- as.numeric(Sys.getenv("LOGFC", "0.5"))
SEED <- 42
for (d in c(out_dir, table_dir, fig_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
types <- COMP[[comp]]$types
message(sprintf("compartment %s: %s, resolution %.2f", comp, paste(types, collapse = "/"), resolution))

# ---- load ----
obj <- readRDS(final_rds)
if (!length(Layers(obj, search = "data"))) obj <- NormalizeData(obj, verbose = FALSE)
genes <- rownames(obj)

# ---- technical + ambient genes ----
tech <- genes[grepl("^mt-|^Rp[ls]", genes) | genes %in% c("Gm42418", "Cmss1", "Lars2", "Malat1", "AY036118")]
amb <- sapply(LETTERS[1:8], function(s) {
  f <- file.path(cb_root, s, paste0(s, "_cellbender.h5"))
  x <- as.numeric(h5read(f, "global_latents/ambient_expression"))
  names(x) <- as.character(h5read(f, "matrix/features/name"))
  x[!duplicated(names(x))]
})
amb_mean <- sort(rowMeans(amb), decreasing = TRUE)
amb_genes <- intersect(names(amb_mean), genes)
amb_genes <- head(setdiff(amb_genes, tech), amb_top)
ct <- as.character(obj$cell_type_final)
src_sum <- matrix(0, length(amb_genes), length(unique(ct)), dimnames = list(amb_genes, sort(unique(ct))))
for (l in Layers(obj, search = "data")) {
  m <- LayerData(obj, layer = l)
  m <- m[amb_genes, , drop = FALSE]; m@x <- expm1(m@x)
  g <- ct[match(colnames(m), colnames(obj))]
  ind <- sparseMatrix(i = seq_along(g), j = match(g, colnames(src_sum)), x = 1, dims = c(length(g), ncol(src_sum)))
  src_sum <- src_sum + as.matrix(m %*% ind)
}
src_mean <- sweep(src_sum, 2, as.numeric(table(ct)[colnames(src_sum)]), "/")
amb_src <- colnames(src_mean)[max.col(src_mean, ties.method = "first")]
amb_excl <- amb_genes[!amb_src %in% types]
excl <- union(tech, amb_excl)
fwrite(rbind(data.table(gene = tech, reason = "technical", ambient_frac = NA_real_, source_cell_type = NA_character_),
             data.table(gene = amb_genes, reason = ifelse(amb_genes %in% amb_excl, "ambient_excluded", "ambient_kept_own_type"),
                        ambient_frac = signif(amb_mean[amb_genes], 3), source_cell_type = amb_src)),
       file.path(out_dir, paste0(comp, "_excluded_genes.csv")))
message(sprintf("excluded: %d technical + %d ambient (of top %d; kept as own-type: %s)", length(tech),
                length(amb_excl), amb_top, paste(setdiff(amb_genes, amb_excl), collapse = ", ")))

# ---- subset ----
o <- subset(obj, cells = colnames(obj)[ct %in% types])
rm(obj, src_sum, m); invisible(gc())
for (r in Reductions(o)) o[[r]] <- NULL
for (g in Graphs(o)) o[[g]] <- NULL
o$cell_type_final <- droplevels(o$cell_type_final)
message(sprintf("%d nuclei: %s", ncol(o), paste(names(table(o$cell_type_final)), table(o$cell_type_final), collapse = ", ")))

# ---- HVG: per-sample vst, consensus ranking, technical/ambient removed ----
keep_genes <- setdiff(genes, excl)
rk <- list()
for (l in Layers(o, search = "counts")) {
  cm <- LayerData(o, layer = l)
  if (ncol(cm) < 50) { message("  skip ", l, " for HVG (", ncol(cm), " nuclei)"); next }
  tmp <- CreateSeuratObject(counts = cm[keep_genes, , drop = FALSE])
  tmp <- FindVariableFeatures(tmp, selection.method = "vst", nfeatures = n_hvg, verbose = FALSE)
  v <- VariableFeatures(tmp)
  rk[[l]] <- setNames(seq_along(v), v); rm(tmp, cm)
}
cand <- unique(unlist(lapply(rk, names)))
n_in <- sapply(cand, function(g) sum(sapply(rk, function(r) g %in% names(r))))
med_rk <- sapply(cand, function(g) median(unlist(lapply(rk, function(r) r[g])), na.rm = TRUE))
hvg <- cand[order(-n_in, med_rk)][seq_len(min(n_hvg, length(cand)))]
stopifnot(!any(hvg %in% excl))
VariableFeatures(o) <- hvg
message(sprintf("HVG %d (from %d samples)", length(hvg), length(rk)))

# ---- PCA, Harmony, UMAP, Leiden ----
o <- ScaleData(o, features = hvg, verbose = FALSE)
o <- RunPCA(o, features = hvg, npcs = n_pcs, seed.use = SEED, verbose = FALSE)
o[["RNA"]]$scale.data <- NULL; invisible(gc())
set.seed(SEED)
a <- list(object = o, group.by.vars = "orig.ident", reduction.use = "pca", dims.use = 1:n_pcs,
          reduction.save = "harmony", project.dim = FALSE, verbose = FALSE)
f <- c(names(formals(getS3method("RunHarmony", "Seurat", envir = asNamespace("harmony")))),
       names(formals(getS3method("RunHarmony", "default", envir = asNamespace("harmony")))))
if ("max_iter" %in% f) a$max_iter <- 20 else a$max.iter.harmony <- 20
o <- do.call(RunHarmony, a)
o <- RunUMAP(o, reduction = "harmony", dims = 1:n_pcs, n.neighbors = n_nb, seed.use = SEED,
             reduction.name = "umap", reduction.key = "umap_", verbose = FALSE)
o <- FindNeighbors(o, reduction = "harmony", dims = 1:n_pcs, k.param = n_nb,
                   graph.name = c("harmony_nn", "harmony_snn"), verbose = FALSE)
gr <- graph_from_adjacency_matrix(as(o[["harmony_snn"]], "dgCMatrix"), mode = "undirected", weighted = TRUE, diag = FALSE)
set.seed(SEED)
cl <- cluster_leiden(gr, objective_function = "modularity", weights = E(gr)$weight,
                     resolution = resolution, n_iterations = 2)
memb <- membership(cl); memb <- match(memb, order(-tabulate(memb))) - 1L
clv <- as.character(memb); sizes <- table(clv); small <- names(sizes)[sizes < min_size]
nn <- o[["harmony_nn"]]; clean <- clv
for (i in which(clv %in% small)) {
  nb <- setdiff(which(nn[i, ] > 0), i); nb_cl <- clv[nb][!clv[nb] %in% small]
  if (!length(nb_cl)) next
  tt <- table(nb_cl); best <- names(tt)[tt == max(tt)]; clean[i] <- best[which.max(sizes[best])]
}
lv <- names(sort(table(clean), decreasing = TRUE))
o$subcluster <- factor(match(clean, lv) - 1L, levels = seq_along(lv) - 1L)
Idents(o) <- "subcluster"
message(sprintf("Leiden: %d subclusters (%d small clusters merged)", nlevels(o$subcluster), length(small)))

# ---- markers ----
o <- JoinLayers(o)
mk <- FindAllMarkers(o, test.use = "wilcox", only.pos = TRUE, logfc.threshold = logfc, min.pct = 0.1, verbose = FALSE)
mk <- as.data.table(mk)
fwrite(mk, file.path(out_dir, paste0(comp, "_markers_all.csv")))
top <- mk[p_val_adj < 0.05][order(cluster, -avg_log2FC)][, head(.SD, top_n), by = cluster]
top[, rank := seq_len(.N), by = cluster]
fwrite(top, file.path(table_dir, paste0(comp, "_markers_top40.csv")))

# ---- save object and per-cell labels (before the summary, so a later failure keeps them) ----
md <- as.data.table(o@meta.data, keep.rownames = "cell")
fwrite(md[, .(cell, sample = orig.ident, cell_type_final, rescued_cluster, subcluster)],
       file.path(out_dir, paste0(comp, "_subcluster_cells.csv.gz")))
saveRDS(o, file.path(out_dir, paste0(comp, "_subcluster.rds")))

# ---- cluster summary ----
samp_tot <- md[, .N, by = orig.ident]
sm <- md[, .(n_nuclei = .N, median_nUMI = as.numeric(median(nCount_RNA)), median_nGene = as.numeric(median(nFeature_RNA)),
             frac_rescued_cluster = round(mean(rescued_cluster), 3),
             cell_types = paste(names(sort(table(as.character(cell_type_final)), decreasing = TRUE)),
                                sort(table(as.character(cell_type_final)), decreasing = TRUE), sep = ":", collapse = "; ")),
         by = subcluster]
ps <- dcast(md[, .N, by = .(subcluster, orig.ident)], subcluster ~ orig.ident, value.var = "N", fill = 0)
# share of each mouse's compartment nuclei in the subcluster, mean per genotype (%)
pct <- md[, .N, by = .(subcluster, orig.ident)][samp_tot, on = "orig.ident", pct := 100 * N / i.N]
pct <- dcast(pct, subcluster ~ orig.ident, value.var = "pct", fill = 0)
wt <- intersect(c("A", "B", "C", "D"), names(pct)); mu <- intersect(c("E", "F", "G", "H"), names(pct))
pct[, `:=`(pct_WT_mean = round(rowMeans(.SD[, ..wt]), 2), pct_I4M_mean = round(rowMeans(.SD[, ..mu]), 2))]
t5 <- top[, .(top5_markers = paste(head(gene, 5), collapse = ", ")), by = .(subcluster = cluster)]
sm <- Reduce(function(x, y) merge(x, y, by = "subcluster", all.x = TRUE),
             list(sm, ps, pct[, .(subcluster, pct_WT_mean, pct_I4M_mean)], t5))
sm <- sm[order(as.integer(as.character(subcluster)))]
fwrite(sm, file.path(table_dir, paste0(comp, "_cluster_summary.csv")))
print(sm[, .(subcluster, n_nuclei, median_nGene, frac_rescued_cluster, pct_WT_mean, pct_I4M_mean, cell_types, top5_markers)], nrows = 100)

# ---- figures ----
th <- theme_classic(base_size = 9)
p1 <- DimPlot(o, reduction = "umap", group.by = "subcluster", label = TRUE, label.size = 3, raster = FALSE, pt.size = 0.1) +
  ggtitle(sprintf("%s subclusters (Leiden res %.1f, %s nuclei)", comp, resolution, format(ncol(o), big.mark = ","))) + th + NoLegend()
p2 <- DimPlot(o, reduction = "umap", group.by = "orig.ident", shuffle = TRUE, raster = FALSE, pt.size = 0.1) + ggtitle("sample") + th
p3 <- DimPlot(o, reduction = "umap", group.by = "cell_type_final", shuffle = TRUE, raster = FALSE, pt.size = 0.1) + ggtitle("cell_type_final") + th
ggsave(file.path(fig_dir, paste0(comp, "_umap.png")), p1 + p2 + p3 + plot_layout(nrow = 1), width = 18, height = 5.5, dpi = 150)
dg <- unique(top[rank <= 3, gene])
if (length(dg)) {
  p4 <- DotPlot(o, features = dg, group.by = "subcluster") + RotatedAxis() +
    labs(title = sprintf("%s: top 3 markers per subcluster", comp), x = NULL, y = "subcluster") + theme(axis.text.x = element_text(size = 7))
  ggsave(file.path(fig_dir, paste0(comp, "_dotplot.png")), p4, width = max(8, 0.22 * length(dg) + 3),
         height = 0.3 * nlevels(o$subcluster) + 2.5, dpi = 150, limitsize = FALSE)
}

message("done ", comp, " -> ", out_dir)
