#!/usr/bin/env Rscript
# Step 27: presentation tables (reads only csv outputs; login node is fine) + copies the subcluster DE heatmaps.
# DE version: DE_VERSION (default fdr0.1_lfc0.25 = step 21b + steps 22-25 run with DE_VERSION; "" = original).
# Outputs in <OUT_DIR> ($SCRATCH/FSU_seq/results/presentation):
#   cell_counts_per_sample.csv     nuclei per sample through the pipeline: EmptyDrops -> QC pass -> QC singlet ->
#                                  CellBender & nGene >= 200 -> after step 17 (low-quality / doublet clusters removed,
#                                  rescued nuclei kept) -> final (step 20, suspected doublets removed) -> used for DE
#                                  (final, flag not low_quality)
#   celltype_counts_proportions.csv final nuclei per cell type and sample, proportions, step-18 proportion test
#   subcluster_counts_proportions.csv final nuclei per subcluster and sample, proportion within compartment
#   de_ic_genes.csv                cell-type DEGs (+ new_by_ic genes) with tags, subcluster attribution (step 22),
#                                  step-23 internal control per reference and overall, step-25 ic_status
#   de_ic_summary.csv              per cell type: DEG counts, tags, attribution, robust DEGs, internal control
#   enrichment_pathways.csv        significant GSEA (padj < 0.05) and ORA (FDR <= 0.05) sets in one table; GSEA rows of
#                                  CM / Endocardial / Endothelial / Fibroblast carry the leading-edge x IC split (step 25)
#   target_specific_pathways.csv, pathway_themes.csv   copies of step 25
#   de_heatmap_subcluster_<comp>.png                   copies of step 22 logfc_heatmap_<comp>.png
# Env: DE_VERSION, OUT_DIR
suppressPackageStartupMessages(library(data.table))
scratch <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi"); root <- file.path(scratch, "FSU_seq")
ver     <- Sys.getenv("DE_VERSION", "fdr0.1_lfc0.25")
sfx     <- if (ver == "") "" else paste0("_", ver)
de_dir  <- file.path(root, "work_dir", paste0("de_celltype", sfx))
de_tab  <- file.path(root, "results/tables", paste0("de_celltype", sfx))
tab     <- file.path(root, paste0("results/tables", sfx))
fig     <- file.path(root, paste0("results/figures", sfx))
wdir    <- if (ver == "") file.path(root, "work_dir") else file.path(root, "work_dir", ver)
out     <- Sys.getenv("OUT_DIR", file.path(root, "results/presentation"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
S <- data.table(sample = LETTERS[1:8], genotype = rep(c("WT", "I4M"), each = 4), sex = rep(c("M", "M", "F", "F"), 2))
wt <- S[genotype == "WT", sample]; mu <- S[genotype == "I4M", sample]
pc <- fread(file.path(root, "work_dir/merged/final_annotation_per_cell.csv.gz"))
fin <- pc[in_final == TRUE]

# ---- 1) nuclei per sample ----
ed <- rbindlist(lapply(S$sample, function(s) fread(file.path(root, "work_dir/emptydrops_mm10", paste0(s, "_emptydrops_summary.csv")))[, .(sample, emptydrops_cells)]))
qc <- rbindlist(lapply(S$sample, function(s) fread(file.path(root, "work_dir/qc_mm10", paste0(s, "_qc_doublet_summary.csv")))[, .(sample, n_pass_qc, n_doublet, n_pass_qc_singlet)]))
cb <- fread(file.path(root, "work_dir/harmony_cb_mm10/cb_cells_per_sample.csv"))[, .(sample, n_cellbender_cells, n_kept_cb_nGene200 = n_kept)]
st <- pc[, .(n_after_step17 = .N, n_final = sum(in_final), n_used_DE = sum(in_final & flag != "low_quality"),
             n_low_quality = sum(in_final & flag == "low_quality"), n_review = sum(in_final & flag == "review")), by = sample]
cc <- Reduce(function(a, b) merge(a, b, by = "sample"), list(S, ed, qc, cb, st))
cc[, pct_final_of_emptydrops := round(100 * n_final / emptydrops_cells, 1)]
cc <- rbind(cc, cc[, c(list(sample = "total", genotype = "", sex = ""), lapply(.SD, sum)), .SDcols = setdiff(names(cc), c("sample", "genotype", "sex"))], fill = TRUE)
cc[sample == "total", pct_final_of_emptydrops := round(100 * n_final / emptydrops_cells, 1)]
fwrite(cc, file.path(out, "cell_counts_per_sample.csv"))
print(cc)

# ---- 2) cell types ----
ct <- dcast(fin[, .N, by = .(cell_type = cell_type_final, sample)], cell_type ~ sample, value.var = "N", fill = 0)
tot <- fin[, .N, by = sample]; setkey(tot, sample)
ct[, total := rowSums(.SD), .SDcols = S$sample]
pr <- copy(ct); for (s in S$sample) set(pr, j = s, value = round(pr[[s]] / tot[s, N], 4))
setnames(ct, S$sample, paste0("n_", S$sample)); setnames(pr, S$sample, paste0("prop_", S$sample))
ctp <- merge(ct, pr[, c("cell_type", paste0("prop_", S$sample)), with = FALSE], by = "cell_type")
ctp[, `:=`(prop_total = round(total / sum(total), 4),
           mean_prop_WT = round(rowMeans(.SD[, paste0("prop_", wt), with = FALSE]), 4),
           mean_prop_I4M = round(rowMeans(.SD[, paste0("prop_", mu), with = FALSE]), 4))]
ctp <- merge(ctp, fin[flag != "low_quality", .(n_used_DE = .N), by = .(cell_type = cell_type_final)], by = "cell_type", all.x = TRUE)
ptest <- fread(file.path(root, "results/tables/proportion_test.csv"))
pw <- dcast(ptest[, .(denominator, cell_type, log2FC = log2FC_I4M_vs_WT, P = propeller_P, FDR = propeller_FDR)],
            cell_type ~ denominator, value.var = c("log2FC", "P", "FDR"))
ctp <- merge(ctp, pw, by = "cell_type", all.x = TRUE)
setorder(ctp, -total)
fwrite(ctp, file.path(out, "celltype_counts_proportions.csv"))

# ---- 3) subclusters ----
fin[, sc := fifelse(label_override, paste0(cell_type_final, " (label override)"), subcluster)]
fin[, sc_state := fifelse(label_override, cell_type_final, state)]
sc <- dcast(fin[, .N, by = .(compartment, subcluster = sc, state = sc_state, flag, sample)],
            compartment + subcluster + state + flag ~ sample, value.var = "N", fill = 0)
for (s in setdiff(S$sample, names(sc))) set(sc, j = s, value = 0L)
mct <- fin[, .N, by = .(subcluster = sc, cell_type_final)][order(-N)][, .(main_cell_type = cell_type_final[1]), by = subcluster]
sc <- merge(sc, mct, by = "subcluster")
sc[, total := rowSums(.SD), .SDcols = S$sample]
cpt <- fin[, .N, by = .(compartment, sample)]
for (s in S$sample) sc[, (paste0("prop_in_comp_", s)) := round(get(s) / cpt[compartment == .BY$compartment & sample == s, N], 4), by = compartment]
sc[, `:=`(mean_prop_in_comp_WT = round(rowMeans(.SD[, paste0("prop_in_comp_", wt), with = FALSE]), 4),
          mean_prop_in_comp_I4M = round(rowMeans(.SD[, paste0("prop_in_comp_", mu), with = FALSE]), 4))]
setnames(sc, S$sample, paste0("n_", S$sample))
sc[, ord := suppressWarnings(as.integer(sub(".*_", "", subcluster)))]
setorder(sc, compartment, ord, subcluster); sc[, ord := NULL]
setcolorder(sc, c("compartment", "subcluster", "state", "flag", "main_cell_type", "total"))
fwrite(sc, file.path(out, "subcluster_counts_proportions.csv"))

# ---- 4) DE + internal control ----
de <- fread(file.path(de_dir, "de_all_celltypes.csv.gz"))
summ <- fread(file.path(de_tab, "de_summary.csv"))
att <- fread(file.path(tab, "de_subcluster/celltype_deg_attribution.csv"))
ic23 <- fread(file.path(tab, "internal_control/internal_control.csv"))
rb <- fread(file.path(tab, "internal_control/robust_deg.csv"))
ic25 <- fread(file.path(wdir, "pathway_ic/ic_genes_all.csv.gz"))
ic23w <- dcast(ic23, target + gene + overall ~ reference, value.var = c("class", "diff_logFC", "diff_PValue"))
setnames(ic23w, c("target", "overall"), c("cell_type", "ic_overall_step23"))
keep <- unique(rbind(de[is_DEG == TRUE, .(cell_type, gene)], ic25[new_by_ic == TRUE, .(cell_type, gene)]))
g <- merge(keep, de[, .(cell_type, gene, logFC, logCPM, PValue, FDR, is_DEG, direction, mean_cpm_WT, mean_cpm_I4M,
                         technical, ambient, shared, clean, tag, top_expr_cell_type, ratio_top_vs_self, cts_up, cts_down)],
           by = c("cell_type", "gene"))
g <- merge(g, att[, .(cell_type, gene, subcluster_attribution = attribution, subclusters_DEG, subclusters_nominal)], by = c("cell_type", "gene"), all.x = TRUE)
g <- merge(g, rb[, .(cell_type, gene, foreign_low, robust)], by = c("cell_type", "gene"), all.x = TRUE)
g <- merge(g, ic23w, by = c("cell_type", "gene"), all.x = TRUE)
g <- merge(g, ic25[, .(cell_type, gene, ic_status_step25 = ic_status, new_by_ic, ic_ref_1 = ref_1, ic_class_1 = class_1,
                        ic_ref_2 = ref_2, ic_class_2 = class_2)], by = c("cell_type", "gene"), all.x = TRUE)
g[is.na(new_by_ic), new_by_ic := FALSE]
g[, cell_type := factor(cell_type, levels = summ$cell_type)]
setorder(g, cell_type, -is_DEG, PValue)
fwrite(g, file.path(out, "de_ic_genes.csv"))

ds <- de[is_DEG == TRUE, .(n_DEG = .N, n_up = sum(logFC > 0), n_down = sum(logFC < 0), n_technical = sum(technical),
                           n_ambient = sum(ambient & !technical), n_shared = sum(shared), n_clean = sum(clean)), by = cell_type]
da <- dcast(att[, .N, by = .(cell_type, a = paste0("attr_", sub("\\(.*", "", attribution)))], cell_type ~ a, value.var = "N", fill = 0)
dr <- rb[, .(n_robust = sum(robust)), by = cell_type]
d3 <- dcast(unique(ic23[, .(cell_type = target, gene, overall)])[, .N, by = .(cell_type, o = paste0("ic23_", overall))], cell_type ~ o, value.var = "N", fill = 0)
d5 <- dcast(ic25[ic_status %in% c("DEG_confirmed", "new_by_ic", "DEG_partial", "DEG_shared"), .N, by = .(cell_type, s = paste0("ic25_", ic_status))],
            cell_type ~ s, value.var = "N", fill = 0)
dsum <- Reduce(function(a, b) merge(a, b, by = "cell_type", all.x = TRUE),
               list(summ[, .(cell_type, status, n_nuclei, n_genes_tested, fdr_cut, lfc_cut)], ds, da, dr, d3, d5))
dsum <- dsum[match(summ$cell_type, cell_type)]
fwrite(dsum, file.path(out, "de_ic_summary.csv"))
print(dsum)

# ---- 5) enrichment ----
gs <- fread(file.path(tab, "enrichment/gsea_sig.csv"))
pic <- fread(file.path(wdir, "pathway_ic/pathway_ic_all.csv.gz"))[, .(cell_type, collection, pathway, n_le_ic, n_le_shared, ic_call = call)]
gs <- merge(gs, pic, by = c("cell_type", "collection", "pathway"), all.x = TRUE)
os <- fread(file.path(tab, "enrichment/ora_sig.csv"))
en <- rbind(gs[, .(method = "GSEA", cell_type, direction = fifelse(NES > 0, "up", "down"), collection, pathway, NES,
                   fold_enrichment = NA_real_, padj, set_size = size, n_genes = lengths(strsplit(leadingEdge, "/")),
                   genes = leadingEdge, n_le_ic, n_le_shared, ic_call)],
            os[, .(method = "ORA", cell_type, direction, collection, pathway, NES = NA_real_, fold_enrichment, padj = FDR,
                   set_size, n_genes = n_overlap, genes, n_le_ic = NA_integer_, n_le_shared = NA_integer_, ic_call = NA_character_)])
en[, cell_type := factor(cell_type, levels = summ$cell_type)]
setorder(en, cell_type, method, direction, padj)
fwrite(en, file.path(out, "enrichment_pathways.csv"))
for (f in c("target_specific_pathways.csv", "pathway_themes.csv")) file.copy(file.path(tab, "pathway_ic", f), file.path(out, f), overwrite = TRUE)

# ---- 6) subcluster DE heatmaps ----
hm <- list.files(file.path(fig, "de_subcluster"), "^logfc_heatmap_.*\\.png$", full.names = TRUE)
for (f in hm) file.copy(f, file.path(out, sub("^logfc_heatmap_", "de_heatmap_subcluster_", basename(f))), overwrite = TRUE)
message(sprintf("DE version: %s; %d heatmaps copied; outputs in %s", if (ver == "") "original" else ver, length(hm), out))
