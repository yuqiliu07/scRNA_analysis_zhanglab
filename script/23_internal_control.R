#!/usr/bin/env Rscript
# Step 23: internal-control test for the robust DEGs of Cardiomyocyte and Endocardial.
#
# Idea: a change caused by ambient RNA, sample quality or contamination moves the gene in every cell
# type of the mouse; a cell-type-intrinsic change does not. Per mouse s and gene g:
#     d_gs = logCPM_target(g, s) - logCPM_reference(g, s)
# limma (lmFit, eBayes trend + robust) on d with ~ sex + genotype; the genotypeI4M coefficient is
# logFC_target - logFC_reference (difference in differences, paired within mouse).
# References: Fibroblast and Endothelial. logCPM = edgeR cpm(log = TRUE, prior.count = 2) after TMM,
# computed per cell type from the step-21 pseudobulk (low_quality nuclei excluded).
#
# Robust DEG (step 21 / step 22):
#   FDR < 0.05 in the step-21 cell-type DE, clean (not technical, not ambient), not shared (< 3 cell
#   types), not foreign_low (target CPM < FOREIGN_CPM (2) in both genotypes while another cell type
#   expresses it >= FOREIGN_RATIO (20) x higher), and supported in >= 1 subcluster (same sign, P < 0.05
#   in step 22).
# Classes per gene x reference:
#   specific          difference FDR < 0.05 (BH over the robust DEGs of the target) with the target's sign
#   specific_nominal  difference P < 0.05 with the target's sign
#   shared_with_ref   not the above, reference logFC same sign with P < 0.05 (step 21)
#   ref_not_expressed gene not expressed in the reference (filterByExpr), no difference test
#   inconclusive      otherwise
#   overall: confirmed (specific / specific_nominal / ref_not_expressed vs both references),
#            shared (shared_with_ref vs >= 1 reference), partial (otherwise)
# Inputs : <DE21_DIR>/pseudobulk_de.rds, de_all_celltypes.csv.gz; <TABLE_DIR>/de_subcluster/celltype_deg_attribution.csv
# Outputs: <TABLE_DIR>/internal_control/ internal_control.csv, robust_deg.csv, internal_control_summary.csv
#          <FIG_DIR>/internal_control/ internal_control_scatter.png
# Env: DE21_DIR, TABLE_DIR, FIG_DIR, TARGETS (Cardiomyocyte,Endocardial), REFERENCES
#      (Fibroblast,Endothelial), MIN_NUCLEI (10), FOREIGN_CPM, FOREIGN_RATIO
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(limma); library(ggplot2); library(ggrepel) })
scratch   <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
de21_dir  <- Sys.getenv("DE21_DIR", file.path(scratch, "FSU_seq/work_dir/de_celltype"))
tab_root  <- Sys.getenv("TABLE_DIR", file.path(scratch, "FSU_seq/results/tables"))
table_dir <- file.path(tab_root, "internal_control")
fig_dir   <- file.path(Sys.getenv("FIG_DIR", file.path(scratch, "FSU_seq/results/figures")), "internal_control")
targets   <- strsplit(Sys.getenv("TARGETS", "Cardiomyocyte,Endocardial"), ",")[[1]]
refs      <- strsplit(Sys.getenv("REFERENCES", "Fibroblast,Endothelial"), ",")[[1]]
min_nuc   <- as.integer(Sys.getenv("MIN_NUCLEI", "10"))
f_cpm     <- as.numeric(Sys.getenv("FOREIGN_CPM", "2"))
f_ratio   <- as.numeric(Sys.getenv("FOREIGN_RATIO", "20"))
for (d in c(table_dir, fig_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
SAMPLES <- data.table(sample = LETTERS[1:8],
                      genotype = factor(rep(c("WT", "I4M"), each = 4), levels = c("WT", "I4M")),
                      sex = factor(rep(c("M", "M", "F", "F"), 2), levels = c("M", "F")))

p21 <- readRDS(file.path(de21_dir, "pseudobulk_de.rds"))
de <- fread(file.path(de21_dir, "de_all_celltypes.csv.gz"))
att <- fread(file.path(tab_root, "de_subcluster", "celltype_deg_attribution.csv"))

# ---- robust DEGs ----
rb <- merge(de[cell_type %in% targets & is_DEG == TRUE],
            att[, .(cell_type, gene, attribution, subclusters_DEG, subclusters_nominal)], by = c("cell_type", "gene"), all.x = TRUE)
rb[, foreign_low := pmax(mean_cpm_WT, mean_cpm_I4M) < f_cpm & ratio_top_vs_self >= f_ratio]
rb[, supported := !is.na(subclusters_nominal) & subclusters_nominal != ""]
rb[, robust := clean & !shared & !foreign_low & supported]
cat("robust DEG filter:\n")
print(rb[, .(DEG = .N, clean = sum(clean), not_shared = sum(clean & !shared), not_foreign_low = sum(clean & !shared & !foreign_low),
             robust = sum(robust)), by = cell_type])
fwrite(rb[order(cell_type, PValue), .(cell_type, gene, logFC, FDR, direction, technical, ambient, shared, foreign_low,
                                     mean_cpm_WT, mean_cpm_I4M, top_expr_cell_type, ratio_top_vs_self, attribution,
                                     subclusters_DEG, subclusters_nominal, robust)],
       file.path(table_dir, "robust_deg.csv"))

# ---- logCPM per cell type ----
logcpm <- function(ct) {
  cols <- paste(ct, SAMPLES$sample, sep = "__")
  nn <- p21$n_nuclei[cell_type == ct][match(SAMPLES$sample, sample), N]
  stopifnot(all(cols %in% colnames(p21$counts)), all(!is.na(nn) & nn >= min_nuc))
  y <- DGEList(p21$counts[, cols]); colnames(y) <- SAMPLES$sample
  keep <- filterByExpr(y, group = SAMPLES$genotype)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  cpm(y, log = TRUE, prior.count = 2)
}
lc <- lapply(setNames(c(targets, refs), c(targets, refs)), logcpm)
design <- model.matrix(~ sex + genotype, data = SAMPLES)

res <- list()
for (tg in targets) for (rf in refs) {
  common <- intersect(rownames(lc[[tg]]), rownames(lc[[rf]]))
  d <- lc[[tg]][common, ] - lc[[rf]][common, ]
  fit <- eBayes(lmFit(d, design), trend = TRUE, robust = TRUE)
  tt <- as.data.table(topTable(fit, coef = "genotypeI4M", number = Inf, sort.by = "none"), keep.rownames = "gene")
  g <- rb[cell_type == tg & robust == TRUE]
  r21 <- de[cell_type == rf, .(gene, ref_logFC = logFC, ref_PValue = PValue, ref_FDR = FDR)]
  x <- merge(g[, .(gene, target_logFC = logFC, target_FDR = FDR)], tt[, .(gene, diff_logFC = logFC, diff_t = t, diff_PValue = P.Value)],
             by = "gene", all.x = TRUE)
  x <- merge(x, r21, by = "gene", all.x = TRUE)
  x[, diff_FDR := NA_real_]
  x[!is.na(diff_PValue), diff_FDR := p.adjust(diff_PValue, "BH")]
  x[, same := sign(diff_logFC) == sign(target_logFC)]
  x[, class := fifelse(is.na(diff_PValue), "ref_not_expressed",
               fifelse(diff_FDR < 0.05 & same, "specific",
               fifelse(diff_PValue < 0.05 & same, "specific_nominal",
               fifelse(!is.na(ref_PValue) & ref_PValue < 0.05 & sign(ref_logFC) == sign(target_logFC), "shared_with_ref", "inconclusive"))))]
  x[, `:=`(target = tg, reference = rf, n_genes_in_limma = length(common))]
  res[[paste(tg, rf)]] <- x
  message(sprintf("%s - %s: %d robust DEGs, %d genes in the limma fit", tg, rf, nrow(x), length(common)))
}
ic <- rbindlist(res)
ic[, class := factor(class, levels = c("specific", "specific_nominal", "ref_not_expressed", "shared_with_ref", "inconclusive"))]
ov <- ic[, .(overall = if (all(class %in% c("specific", "specific_nominal", "ref_not_expressed"))) "confirmed"
                       else if (any(class == "shared_with_ref")) "shared" else "partial"), by = .(target, gene)]
ic <- merge(ic, ov, by = c("target", "gene"))
setcolorder(ic, c("target", "reference", "gene", "class", "overall", "target_logFC", "target_FDR", "ref_logFC", "ref_PValue",
                  "ref_FDR", "diff_logFC", "diff_t", "diff_PValue", "diff_FDR"))
setorder(ic, target, reference, diff_PValue)
ic[, same := NULL]
fwrite(ic, file.path(table_dir, "internal_control.csv"))

sm1 <- dcast(ic[, .N, by = .(target, reference, class)], target + reference ~ class, value.var = "N", fill = 0)
sm2 <- ic[reference == refs[1], .N, by = .(target, overall)]
sm2 <- dcast(sm2, target ~ overall, value.var = "N", fill = 0)
setnames(sm2, setdiff(names(sm2), "target"), paste0("overall_", setdiff(names(sm2), "target")))
sm <- merge(sm1, sm2, by = "target")
sm <- merge(sm, rb[, .(n_DEG = .N, n_robust = sum(robust)), by = .(target = cell_type)], by = "target")
fwrite(sm, file.path(table_dir, "internal_control_summary.csv"))
print(sm)

# ---- scatter: target logFC vs reference logFC ----
pal <- c(specific = "#c0392b", specific_nominal = "#e59866", ref_not_expressed = "#8e44ad",
         shared_with_ref = "#2e86c1", inconclusive = "grey60")
pd <- copy(ic)[!is.na(ref_logFC)]
pd[, panel := sprintf("%s vs %s", target, reference)]
cnt <- ic[, .(lab = sprintf("%s vs %s (n = %d; %d not expressed in reference)", target, reference, .N, sum(class == "ref_not_expressed"))),
          by = .(target, reference)]
pd <- merge(pd, cnt, by = c("target", "reference"))
lab <- pd[class %in% c("specific", "shared_with_ref")][order(diff_PValue)][, head(.SD, 8), by = lab]
p <- ggplot(pd, aes(ref_logFC, target_logFC, colour = class)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40", linewidth = 0.3) +
  geom_point(size = 1.4, alpha = 0.85) +
  geom_text_repel(data = lab, aes(label = gene), size = 2.3, max.overlaps = 30, show.legend = FALSE, seed = 1, segment.size = 0.2) +
  facet_wrap(~ lab, scales = "free") + scale_colour_manual(values = pal, drop = FALSE, name = "class") +
  labs(x = "reference cell type logFC (I4M / WT)", y = "target cell type logFC (I4M / WT)",
       title = "Internal control: robust DEGs, target vs reference cell type",
       subtitle = "class from limma on logCPM(target) - logCPM(reference), ~ sex + genotype; dashed line = equal change") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path(fig_dir, "internal_control_scatter.png"), p, width = 11, height = 10, dpi = 150)
message("done")
