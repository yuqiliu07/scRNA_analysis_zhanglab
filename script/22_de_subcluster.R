#!/usr/bin/env Rscript
# Step 22: pseudobulk DE per subcluster (I4M vs WT) and subcluster specificity of the DEGs.
#
# Units: step-19 subclusters with flag in SUB_FLAGS (default ok,review; low_quality and the removed
#   suspected_doublet subclusters are not used). Nuclei kept only by the Epicardial/Lymphocyte label
#   override (label_override = TRUE, still sitting in a doublet subcluster) are not used. Schwann is
#   not subclustered. A mouse enters a subcluster with >= MIN_NUCLEI (10) nuclei; a subcluster is
#   tested with >= MIN_REPS (3) mice per genotype.
# (a) per-subcluster DE: edgeR QL, ~ sex + genotype, coefficient genotypeI4M (same as step 21).
# (b) specificity, per compartment, all tested subclusters x mice in one model:
#       ~ mouse + subcluster + subcluster:I4M   (mouse blocks genotype and sex; within-mouse contrasts)
#     gamma_j = genotype effect of subcluster j minus that of the reference (largest) subcluster.
#     specificity contrast of j: genotype logFC in j minus the mean genotype logFC of the other
#       subclusters of the compartment (logFC_diff, QL F-test, BH FDR per subcluster);
#     heterogeneity: F-test of all gamma (does the genotype effect differ between subclusters?).
# Classes for a subcluster DEG (FDR < FDR_CUT in (a)):
#   specific           not DEG (same sign) in any other tested subcluster of the compartment AND
#                      specificity contrast FDR < FDR_CUT with the same sign
#   shared_compartment DEG with the same sign in >= 2 subclusters of the compartment
#   not_specific       neither (DEG here, effect not shown to differ from the other subclusters)
# Tags as in step 21 for the subcluster's main cell type: technical, ambient (top AMBIENT_TOP of the
#   CellBender ambient profile and expressed >= AMBIENT_RATIO x higher in another cell type), clean.
# Step-21 cell-type DEGs are attributed to subclusters (celltype_deg_attribution.csv):
#   subcluster_specific(<sc>)  heterogeneity FDR < FDR_CUT and DEG (same sign) in exactly one subcluster
#   broad                      DEG (same sign) in >= 2 subclusters, or heterogeneity n.s. with the same
#                              sign at P < 0.05 in >= 2 subclusters
#   unresolved                 otherwise
# Inputs : FINAL_RDS (step 20), <merged>/final_annotation_per_cell.csv.gz, step 21 <DE21_DIR>
#          (de_all_celltypes.csv.gz, pseudobulk_de.rds), CellBender h5 (ambient profile)
# Outputs: <DE_DIR> ($SCRATCH/FSU_seq/work_dir/de_subcluster): de_subcluster_all.csv.gz,
#            specificity_all.csv.gz, heterogeneity_<comp>.csv
#          <TABLE_DIR>/de_subcluster: de_subcluster_summary.csv, deg_specificity.csv (all subcluster
#            DEGs), celltype_deg_attribution.csv
#          <FIG_DIR>/de_subcluster: deg_counts.png, logfc_heatmap_<comp>.png
# Env: FINAL_RDS, DE21_DIR, DE_DIR, TABLE_DIR, FIG_DIR, CB_ROOT, STATE_JSON, SUB_FLAGS, MIN_NUCLEI,
#      MIN_REPS, FDR_CUT, LFC_CUT (0.25), DEG_REQUIRE_LFC (0; 1 = subcluster DEG also needs |logFC| >= LFC_CUT),
#      AMBIENT_TOP, AMBIENT_RATIO, HEATMAP_PER_SC (5)
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table); library(edgeR)
  library(ggplot2); library(rhdf5); library(jsonlite)
})
scratch    <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
final_rds  <- Sys.getenv("FINAL_RDS", file.path(scratch, "FSU_seq/work_dir/merged/final_annotated.rds"))
per_cell   <- file.path(dirname(final_rds), "final_annotation_per_cell.csv.gz")
de21_dir   <- Sys.getenv("DE21_DIR", file.path(scratch, "FSU_seq/work_dir/de_celltype"))
de_dir     <- Sys.getenv("DE_DIR", file.path(scratch, "FSU_seq/work_dir/de_subcluster"))
table_dir  <- file.path(Sys.getenv("TABLE_DIR", file.path(scratch, "FSU_seq/results/tables")), "de_subcluster")
fig_dir    <- file.path(Sys.getenv("FIG_DIR", file.path(scratch, "FSU_seq/results/figures")), "de_subcluster")
cb_root    <- Sys.getenv("CB_ROOT", file.path(scratch, "FSU_seq/work_dir/cellbender_mm10"))
state_json <- Sys.getenv("STATE_JSON", file.path(scratch, "FSU_seq/pipeline_state.json"))
sub_flags  <- strsplit(Sys.getenv("SUB_FLAGS", "ok,review"), ",")[[1]]
min_nuc    <- as.integer(Sys.getenv("MIN_NUCLEI", "10"))
min_reps   <- as.integer(Sys.getenv("MIN_REPS", "3"))
fdr_cut    <- as.numeric(Sys.getenv("FDR_CUT", "0.05"))
lfc_cut    <- as.numeric(Sys.getenv("LFC_CUT", "0.25"))
req_lfc    <- Sys.getenv("DEG_REQUIRE_LFC", "0") == "1"
amb_top    <- as.integer(Sys.getenv("AMBIENT_TOP", "200"))
amb_ratio  <- as.numeric(Sys.getenv("AMBIENT_RATIO", "5"))
hm_per_sc  <- as.integer(Sys.getenv("HEATMAP_PER_SC", "5"))
for (d in c(de_dir, table_dir, fig_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

SAMPLES <- data.table(sample = LETTERS[1:8],
                      genotype = factor(rep(c("WT", "I4M"), each = 4), levels = c("WT", "I4M")),
                      sex = factor(rep(c("M", "M", "F", "F"), 2), levels = c("M", "F")))
COMPS <- c("CM", "EC", "Fib", "Mural", "Immune")
TECH_FIXED <- c("Gm42418", "Cmss1", "Lars2", "Malat1", "AY036118")
is_technical <- function(g) grepl("^mt-|^Rp[ls]|^Hb[ab]-", g) | g %in% TECH_FIXED

# ---- nuclei and pseudobulk per subcluster x mouse ----
o <- readRDS(final_rds)
pc <- fread(per_cell)[in_final == TRUE]
md <- data.table(cell = colnames(o), sample = as.character(o$orig.ident), subcluster = as.character(o$subcluster),
                 flag = as.character(o$flag), state = as.character(o$state), ct = as.character(o$cell_type_final))
md[, label_override := pc$label_override[match(cell, pc$cell)]]
stopifnot(!anyNA(md$label_override))
md[, compartment := sub("_[0-9]+$", "", subcluster)]
md[, use := compartment %in% COMPS & flag %in% sub_flags & !label_override]
message(sprintf("%d nuclei, %d used (flags %s, no label overrides, no Schwann)", nrow(md), sum(md$use), paste(sub_flags, collapse = ",")))
genes <- rownames(o)
grp <- setNames(ifelse(md$use, paste(md$subcluster, md$sample, sep = "__"), NA), md$cell)
lv <- sort(unique(na.omit(grp)))
pb <- matrix(0, length(genes), length(lv), dimnames = list(genes, lv))
for (l in Layers(o[["RNA"]], search = "counts")) {
  m <- LayerData(o, assay = "RNA", layer = l)
  g <- grp[colnames(m)]; k <- !is.na(g)
  if (!any(k)) next
  ind <- sparseMatrix(i = which(k), j = match(g[k], lv), x = 1, dims = c(ncol(m), length(lv)))
  pb[rownames(m), ] <- pb[rownames(m), ] + as.matrix(m %*% ind)
}
storage.mode(pb) <- "integer"
rm(o); invisible(gc())
nn <- md[use == TRUE, .N, by = .(subcluster, sample)]
sc_info <- md[use == TRUE, .(compartment = compartment[1], state = names(which.max(table(state))),
                             main_cell_type = names(which.max(table(ct))), n_nuclei = .N), by = subcluster]
saveRDS(list(counts = pb, n_nuclei = nn, subclusters = sc_info), file.path(de_dir, "pseudobulk_subcluster.rds"))

# eligible mice per subcluster
elig <- nn[N >= min_nuc]
sc_info[, samples_used := sapply(subcluster, function(s) paste(sort(elig[subcluster == s, sample]), collapse = ""))]
sc_info[, `:=`(n_WT = sapply(samples_used, function(x) sum(strsplit(x, "")[[1]] %in% LETTERS[1:4])),
               n_I4M = sapply(samples_used, function(x) sum(strsplit(x, "")[[1]] %in% LETTERS[5:8])))]
sc_info[, tested := n_WT >= min_reps & n_I4M >= min_reps]
sc_info <- sc_info[order(match(compartment, COMPS), as.integer(sub(".*_", "", subcluster)))]
print(sc_info)

# ---- tags: ambient profile and cell-type expression (step 21 pseudobulk) ----
amb <- sapply(LETTERS[1:8], function(s) {
  f <- file.path(cb_root, s, paste0(s, "_cellbender.h5"))
  x <- as.numeric(h5read(f, "global_latents/ambient_expression"))
  names(x) <- as.character(h5read(f, "matrix/features/name")); x[!duplicated(names(x))]
})
amb_mean <- sort(rowMeans(amb), decreasing = TRUE)
amb_rank <- setNames(seq_along(amb_mean), names(amb_mean))
p21 <- readRDS(file.path(de21_dir, "pseudobulk_de.rds"))$counts
ct_of <- sub("__.*", "", colnames(p21))
pool <- sapply(unique(ct_of), function(ct) rowSums(p21[, ct_of == ct, drop = FALSE]))
pool_cpm <- sweep(pool, 2, pmax(colSums(pool), 1), "/") * 1e6
top_ct <- setNames(colnames(pool_cpm)[max.col(pool_cpm, ties.method = "first")], rownames(pool_cpm))
add_tags <- function(d) {     # d has gene, cell_type
  d[, `:=`(ambient_rank = amb_rank[gene], top_expr_cell_type = top_ct[gene])]
  self <- pool_cpm[cbind(match(d$gene, rownames(pool_cpm)), match(d$cell_type, colnames(pool_cpm)))]
  topv <- pool_cpm[cbind(match(d$gene, rownames(pool_cpm)), match(d$top_expr_cell_type, colnames(pool_cpm)))]
  d[, ratio_top_vs_self := round(topv / pmax(self, 1e-3), 2)]
  d[, technical := is_technical(gene)]
  d[, ambient := !is.na(ambient_rank) & ambient_rank <= amb_top & top_expr_cell_type != cell_type & ratio_top_vs_self >= amb_ratio]
  d
}

# ---- (a) per-subcluster DE ----
res <- list()
for (sc in sc_info[tested == TRUE, subcluster]) {
  ss <- strsplit(sc_info[subcluster == sc, samples_used], "")[[1]]
  sm <- SAMPLES[sample %in% ss]
  y <- DGEList(pb[, paste(sc, sm$sample, sep = "__"), drop = FALSE]); colnames(y) <- sm$sample
  design <- model.matrix(~ sex + genotype, data = sm)
  keep <- filterByExpr(y, group = sm$genotype)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  tt <- as.data.table(topTags(glmQLFTest(fit, coef = "genotypeI4M"), n = Inf, sort.by = "none")$table, keep.rownames = "gene")
  tt[, `:=`(subcluster = sc, BCV = sqrt(y$common.dispersion))]
  res[[sc]] <- tt
  message(sprintf("%s: %d genes, %d DEG", sc, nrow(tt), sum(tt$FDR < fdr_cut)))
}
de <- rbindlist(res)
de <- merge(de, sc_info[, .(subcluster, compartment, state, cell_type = main_cell_type)], by = "subcluster")
de <- add_tags(de)
de[, `:=`(is_DEG = FDR < fdr_cut, direction = fifelse(logFC > 0, "up", "down"))]
if (req_lfc) de[, is_DEG := is_DEG & abs(logFC) >= lfc_cut]

# ---- (b) specificity within each compartment ----
spec <- list(); het <- list()
for (cp in COMPS) {
  scs <- sc_info[compartment == cp & tested == TRUE, subcluster]
  if (length(scs) < 2) { message(cp, ": < 2 tested subclusters, no specificity test"); next }
  cols <- unlist(lapply(scs, function(s) paste(s, strsplit(sc_info[subcluster == s, samples_used], "")[[1]], sep = "__")))
  cd <- data.table(col = cols, subcluster = factor(sub("__.*", "", cols), levels = scs), sample = sub(".*__", "", cols))
  cd <- merge(cd, SAMPLES, by = "sample", sort = FALSE)[match(cols, col)]
  ref <- scs[1]; oth <- scs[-1]
  X <- model.matrix(~ 0 + factor(sample) + subcluster, data = cd)
  colnames(X) <- make.names(colnames(X))
  for (s in oth) X <- cbind(X, setNames(data.frame(as.integer(cd$subcluster == s & cd$genotype == "I4M")), paste0("gI4M.", make.names(s))))
  X <- as.matrix(X)
  stopifnot(qr(X)$rank == ncol(X))
  y <- DGEList(pb[, cols, drop = FALSE])
  keep <- filterByExpr(y, design = X)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, X, robust = TRUE)
  fit <- glmQLFit(y, X, robust = TRUE)
  gcols <- paste0("gI4M.", make.names(oth))
  h <- as.data.table(topTags(glmQLFTest(fit, coef = match(gcols, colnames(X))), n = Inf, sort.by = "none")$table, keep.rownames = "gene")
  het[[cp]] <- h[, .(gene, compartment = cp, het_F = F, het_PValue = PValue, het_FDR = FDR)]
  fwrite(het[[cp]], file.path(de_dir, sprintf("heterogeneity_%s.csv", cp)))
  # gamma_ref = 0; contrast for j: gamma_j - mean(gamma_l, l != j)
  for (s in scs) {
    gam <- setNames(rep(0, length(scs)), scs)        # coefficients of gamma over subclusters (ref fixed at 0)
    gam[s] <- 1; gam[setdiff(scs, s)] <- -1 / (length(scs) - 1)
    con <- setNames(rep(0, ncol(X)), colnames(X))
    con[gcols] <- gam[oth]
    tt <- as.data.table(topTags(glmQLFTest(fit, contrast = con), n = Inf, sort.by = "none")$table, keep.rownames = "gene")
    spec[[s]] <- tt[, .(gene, subcluster = s, logFC_diff = logFC, spec_PValue = PValue, spec_FDR = FDR)]
  }
  message(sprintf("%s: specificity model %d subclusters x mice, %d genes, %d heterogeneous (FDR < %.2f)",
                  cp, length(cols), nrow(h), sum(h$FDR < fdr_cut), fdr_cut))
}
spec <- rbindlist(spec); het <- rbindlist(het)
de <- merge(de, spec, by = c("gene", "subcluster"), all.x = TRUE)
de <- merge(de, het[, .(gene, compartment, het_FDR)], by = c("gene", "compartment"), all.x = TRUE)

# classes
cnt <- de[is_DEG == TRUE, .(n_sc_same_dir = .N, scs = paste(subcluster, collapse = ";")), by = .(gene, compartment, direction)]
de <- merge(de, cnt, by = c("gene", "compartment", "direction"), all.x = TRUE)
de[is.na(n_sc_same_dir), n_sc_same_dir := 0L]
de[, specificity := fifelse(!is_DEG, "",
                     fifelse(n_sc_same_dir >= 2, "shared_compartment",
                     fifelse(!is.na(spec_FDR) & spec_FDR < fdr_cut & sign(logFC_diff) == sign(logFC), "specific", "not_specific")))]
de[, clean := is_DEG & !technical & !ambient]
de[, compartment := factor(compartment, levels = COMPS)]
de[, sc_num := as.integer(sub(".*_", "", subcluster))]
setorder(de, compartment, sc_num, PValue)
cols <- c("compartment", "subcluster", "state", "cell_type", "gene", "logFC", "logCPM", "F", "PValue", "FDR", "is_DEG",
          "direction", "specificity", "logFC_diff", "spec_PValue", "spec_FDR", "het_FDR", "n_sc_same_dir", "scs",
          "technical", "ambient", "clean", "ambient_rank", "top_expr_cell_type", "ratio_top_vs_self")
de <- de[, ..cols]
fwrite(de, file.path(de_dir, "de_subcluster_all.csv.gz"))
fwrite(spec, file.path(de_dir, "specificity_all.csv.gz"))
fwrite(de[is_DEG == TRUE], file.path(table_dir, "deg_specificity.csv"))

# ---- summary per subcluster ----
top_g <- function(d, cls, n = 8) paste(head(d[clean & specificity %in% cls][order(PValue), paste0(gene, ifelse(direction == "up", "+", "-"))], n), collapse = ", ")
ss <- de[, .(n_genes_tested = .N, BCV = NA_real_, n_DEG = sum(is_DEG), n_up = sum(is_DEG & direction == "up"),
             n_down = sum(is_DEG & direction == "down"), n_clean = sum(clean),
             n_specific = sum(specificity == "specific"), n_specific_clean = sum(clean & specificity == "specific"),
             n_shared_compartment = sum(specificity == "shared_compartment"), n_not_specific = sum(specificity == "not_specific"),
             top_specific = top_g(.SD, "specific"), top_other = top_g(.SD, c("shared_compartment", "not_specific"))),
         by = subcluster]
ss[, BCV := NULL]
bcv <- rbindlist(lapply(res, function(x) x[1, .(subcluster, BCV = round(BCV, 3))]))
summ <- merge(sc_info, merge(bcv, ss, by = "subcluster"), by = "subcluster", all.x = TRUE)
summ[, status := fifelse(tested, "tested", sprintf("skipped: < %d mice per genotype with >= %d nuclei", min_reps, min_nuc))]
summ <- summ[order(match(compartment, COMPS), as.integer(sub(".*_", "", subcluster)))]
summ[, tested := NULL]
fwrite(summ, file.path(table_dir, "de_subcluster_summary.csv"))
print(summ[, .(subcluster, state, n_nuclei, samples_used, status, BCV, n_DEG, n_clean, n_specific, n_shared_compartment, n_not_specific)], nrows = 100)

# ---- step-21 cell-type DEGs: which subclusters carry them ----
d21 <- fread(file.path(de21_dir, "de_all_celltypes.csv.gz"))[is_DEG == TRUE]
comp_of_ct <- sc_info[, .N, by = .(main_cell_type, compartment)][order(-N)][!duplicated(main_cell_type)]
d21 <- merge(d21[, .(cell_type, gene, logFC, FDR, direction, technical, ambient, shared, clean)],
             comp_of_ct[, .(cell_type = main_cell_type, compartment)], by = "cell_type", all.x = TRUE)
x <- de[, .(cell_type, compartment = as.character(compartment), gene, subcluster, lfc_sc = logFC, p_sc = PValue, deg_sc = is_DEG)]
jn <- merge(d21, x, by = c("cell_type", "compartment", "gene"), all.x = TRUE, allow.cartesian = TRUE)
jn[, same := !is.na(lfc_sc) & sign(lfc_sc) == fifelse(direction == "up", 1, -1)]
att <- jn[, .(n_subclusters_tested = sum(!is.na(subcluster)),
              subclusters_DEG = paste(subcluster[same & deg_sc %in% TRUE], collapse = ";"),
              subclusters_nominal = paste(subcluster[same & p_sc < 0.05], collapse = ";"),
              n_deg = sum(same & deg_sc %in% TRUE), n_nom = sum(same & p_sc < 0.05, na.rm = TRUE)),
          by = .(cell_type, compartment, gene, logFC, FDR, direction, technical, ambient, shared, clean)]
att <- merge(att, het[, .(compartment, gene, het_FDR)], by = c("compartment", "gene"), all.x = TRUE)
att[, attribution := fifelse(!is.na(het_FDR) & het_FDR < fdr_cut & n_deg == 1, sprintf("subcluster_specific(%s)", subclusters_DEG),
                     fifelse(n_deg >= 2 | ((is.na(het_FDR) | het_FDR >= fdr_cut) & n_nom >= 2), "broad", "unresolved"))]
att[, c("n_deg", "n_nom") := NULL]
setcolorder(att, c("cell_type", "compartment", "gene", "logFC", "FDR", "direction", "attribution"))
att <- att[order(cell_type, FDR)]
fwrite(att, file.path(table_dir, "celltype_deg_attribution.csv"))
print(att[, .N, by = .(cell_type, attribution = sub("\\(.*", "", attribution))][order(cell_type, attribution)])

# ---- figures ----
dc <- de[is_DEG == TRUE, .N, by = .(compartment, subcluster, state, specificity)]
if (nrow(dc)) {
  dc[, lab := factor(paste0(subcluster, " ", state), levels = unique(summ[, paste0(subcluster, " ", state)]))]
  dc[, specificity := factor(specificity, levels = c("specific", "shared_compartment", "not_specific"))]
  p <- ggplot(dc, aes(N, lab, fill = specificity)) + geom_col(width = 0.7) +
    facet_grid(compartment ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c(specific = "#c0392b", shared_compartment = "#2e86c1", not_specific = "grey70"), drop = FALSE) +
    labs(x = sprintf("DEG (FDR < %.2f), I4M vs WT", fdr_cut), y = NULL, fill = NULL,
         title = "Subcluster pseudobulk DE: number of DEGs and their specificity") +
    theme_bw(base_size = 9) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(file.path(fig_dir, "deg_counts.png"), p, width = 8, height = 0.18 * length(unique(dc$lab)) + 2.5, dpi = 150)
}
for (cp in COMPS) {
  x <- de[compartment == cp]
  if (!nrow(x) || !any(x$is_DEG)) next
  sel <- unique(x[is_DEG & clean][order(PValue)][, head(.SD, hm_per_sc), by = subcluster]$gene)
  if (length(sel) < 2) next
  h <- x[gene %in% sel]
  h[, lfc := pmax(pmin(logFC, 3), -3)]
  h[, gene := factor(gene, levels = rev(sel))]
  h[, col := factor(paste0(subcluster, "\n", state), levels = unique(summ[compartment == cp, paste0(subcluster, "\n", state)]))]
  h[, mk := fifelse(specificity == "specific", "*", fifelse(is_DEG, "+", ""))]
  p <- ggplot(h, aes(col, gene, fill = lfc)) + geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = mk), size = 3) +
    scale_fill_gradient2(low = "#2e86c1", mid = "#f7f7f7", high = "#c0392b", midpoint = 0, limits = c(-3, 3),
                         name = "log2FC\nI4M/WT") +
    labs(x = NULL, y = NULL, title = sprintf("%s: genotype logFC per subcluster", cp),
         subtitle = sprintf("genes = top %d clean DEG per subcluster; * specific, + DEG (FDR < %.2f)", hm_per_sc, fdr_cut)) +
    theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  ggsave(file.path(fig_dir, sprintf("logfc_heatmap_%s.png", cp)), p, width = max(7, 0.55 * nlevels(h$col) + 3),
         height = 0.14 * length(sel) + 2, dpi = 150, limitsize = FALSE)
}

# ---- pipeline state ----
st <- if (file.exists(state_json)) read_json(state_json, simplifyVector = TRUE) else list(completed = character(0))
st$completed <- I(unique(c(as.character(st$completed), "step_22_de_subcluster")))
st$updated <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
st$step_22_de_subcluster <- list(script = "script/22_de_subcluster.R", de_dir = de_dir,
                                 tested = I(summ[status == "tested", subcluster]),
                                 skipped = I(summ[status != "tested", subcluster]), n_DEG_total = sum(de$is_DEG),
                                 n_specific = sum(de$specificity == "specific"))
write_json(st, state_json, auto_unbox = TRUE, pretty = TRUE)
message("done")
