#!/usr/bin/env Rscript
# Step 25: genome-wide internal control (IC), IC candidate genes, and target-specific pathways.
#
# 1) IC for every gene (not technical / ambient; step-21 "clean" marks DEGs only) of each target cell type
#    (TARGETS: Cardiomyocyte, Endocardial, Endothelial, Fibroblast). Per mouse, d = logCPM(target) -
#    logCPM(reference); limma lmFit + eBayes(trend, robust) on ~ sex + genotype; genotypeI4M = logFC(target) -
#    logFC(reference). diff FDR = BH over all genes shared by target and reference (genome-wide).
#    References: Fibroblast + Endothelial; a target that is itself a reference uses the other one + Cardiomyocyte.
#    Per gene x reference: specific (diff FDR < IC_FDR, same sign as target), specific_nominal (diff P < 0.05,
#    same sign), ref_not_expressed, shared_with_ref (reference logFC same sign, P < 0.05, step 21), inconclusive.
# 2) IC status per gene (target P < 0.05 in step 21, not foreign_low):
#    ic_candidate = no reference is shared_with_ref, every reference is specific / specific_nominal /
#                   ref_not_expressed; non-DEGs additionally need >= 1 tested reference (specific /
#                   specific_nominal). DEGs: identical to the step-23 "confirmed" rule. (8 mice: no gene reaches
#                   genome-wide diff FDR < 0.05, so new_by_ic uses the difference test at the nominal level against
#                   two independent references; exploratory.)
#    status: DEG_confirmed (DEG & candidate), new_by_ic (not DEG & candidate; exploratory), DEG_shared / shared
#            (shared_with_ref vs >= 1 reference), DEG_partial (other DEGs), nominal (other P < 0.05 genes).
# 3) GSEA leading edges (step 24, gsea_all) x IC: per cell type and pathway, leading-edge genes are
#    target_specific (ic_candidate), shared (status shared / DEG_shared) or other. Top TOP_N (10) pathways per
#    cell type among padj < GSEA_FDR by the number of leading-edge IC candidates -> target_specific_pathways.csv
# 4) Themes (THEMES below): stacked bars of leading-edge genes (target-specific / shared / other), signed by
#    NES, per cell type -> pathway_themes.png. Theme sets outside the step-24 size limits (15-500) are run
#    here with fgseaMultilevel (size >= 5, no upper limit) on the same ranking; padj from that run is BH over
#    the supplementary sets only (padj_source column).
# Outputs: <TABLE_DIR>/pathway_ic/ ic_candidates.csv, ic_summary.csv, target_specific_pathways.csv,
#          pathway_themes.csv, theme_map.csv
#          <WORK_DIR>/pathway_ic/ ic_genes_all.csv.gz, pathway_ic_all.csv.gz
#          <FIG_DIR>/pathway_ic/ pathway_themes.png
# Env: DE21_DIR, ENR_DIR, GMT_DIR, WORK_DIR, TABLE_DIR, FIG_DIR, TARGETS, MIN_NUCLEI (10), FOREIGN_CPM (2),
#      FOREIGN_RATIO (20), IC_FDR (0.05), GSEA_FDR (0.05), TOP_N (10)
suppressPackageStartupMessages({ library(data.table); library(edgeR); library(limma); library(fgsea); library(ggplot2) })
scratch   <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
de21_dir  <- Sys.getenv("DE21_DIR", file.path(scratch, "FSU_seq/work_dir/de_celltype"))
enr_dir   <- Sys.getenv("ENR_DIR", file.path(scratch, "FSU_seq/work_dir/enrichment"))
gmt_dir   <- Sys.getenv("GMT_DIR", file.path(scratch, "FSU_seq/reference/genesets"))
work_dir  <- file.path(Sys.getenv("WORK_DIR", file.path(scratch, "FSU_seq/work_dir")), "pathway_ic")
table_dir <- file.path(Sys.getenv("TABLE_DIR", file.path(scratch, "FSU_seq/results/tables")), "pathway_ic")
fig_dir   <- file.path(Sys.getenv("FIG_DIR", file.path(scratch, "FSU_seq/results/figures")), "pathway_ic")
targets   <- strsplit(Sys.getenv("TARGETS", "Cardiomyocyte,Endocardial,Endothelial,Fibroblast"), ",")[[1]]
min_nuc   <- as.integer(Sys.getenv("MIN_NUCLEI", "10"))
f_cpm     <- as.numeric(Sys.getenv("FOREIGN_CPM", "2")); f_ratio <- as.numeric(Sys.getenv("FOREIGN_RATIO", "20"))
ic_fdr    <- as.numeric(Sys.getenv("IC_FDR", "0.05")); gsea_fdr <- as.numeric(Sys.getenv("GSEA_FDR", "0.05"))
top_n     <- as.integer(Sys.getenv("TOP_N", "10"))
for (d in c(work_dir, table_dir, fig_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
SAMPLES <- data.table(sample = LETTERS[1:8],
                      genotype = factor(rep(c("WT", "I4M"), each = 4), levels = c("WT", "I4M")),
                      sex = factor(rep(c("M", "M", "F", "F"), 2), levels = c("M", "F")))
REFS <- c("Fibroblast", "Endothelial")
refs_for <- function(tg) if (tg %in% REFS) c(setdiff(REFS, tg), "Cardiomyocyte") else REFS

p21 <- readRDS(file.path(de21_dir, "pseudobulk_de.rds"))
de  <- fread(file.path(de21_dir, "de_all_celltypes.csv.gz"))

# ---- 1) genome-wide IC ----
logcpm <- function(ct) {
  cols <- paste(ct, SAMPLES$sample, sep = "__")
  nn <- p21$n_nuclei[cell_type == ct][match(SAMPLES$sample, sample), N]
  stopifnot(all(cols %in% colnames(p21$counts)), all(!is.na(nn) & nn >= min_nuc))
  y <- DGEList(p21$counts[, cols]); colnames(y) <- SAMPLES$sample
  keep <- filterByExpr(y, group = SAMPLES$genotype)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  cpm(y, log = TRUE, prior.count = 2)
}
all_ct <- unique(c(targets, unlist(lapply(targets, refs_for))))
lc <- lapply(setNames(all_ct, all_ct), logcpm)
design <- model.matrix(~ sex + genotype, data = SAMPLES)
CLS_OK <- c("specific", "specific_nominal", "ref_not_expressed")

ic_list <- list()
for (tg in targets) {
  g <- de[cell_type == tg & technical == FALSE & ambient == FALSE & !is.na(PValue),
          .(cell_type, gene, logFC, PValue, FDR, is_DEG, mean_cpm_WT, mean_cpm_I4M, ratio_top_vs_self, top_expr_cell_type)]
  g[, foreign_low := pmax(mean_cpm_WT, mean_cpm_I4M) < f_cpm & ratio_top_vs_self >= f_ratio]
  for (k in seq_along(refs_for(tg))) {
    rf <- refs_for(tg)[k]
    common <- intersect(rownames(lc[[tg]]), rownames(lc[[rf]]))
    fit <- eBayes(lmFit(lc[[tg]][common, ] - lc[[rf]][common, ], design), trend = TRUE, robust = TRUE)
    tt <- as.data.table(topTable(fit, coef = "genotypeI4M", number = Inf, sort.by = "none"), keep.rownames = "gene")
    tt <- tt[, .(gene, dl = logFC, dp = P.Value, dq = p.adjust(P.Value, "BH"))]
    r21 <- de[cell_type == rf, .(gene, rl = logFC, rp = PValue)]
    x <- merge(merge(g[, .(gene, logFC)], tt, by = "gene", all.x = TRUE), r21, by = "gene", all.x = TRUE)
    x[, cls := fifelse(is.na(dp), "ref_not_expressed",
               fifelse(dq < ic_fdr & sign(dl) == sign(logFC), "specific",
               fifelse(dp < 0.05 & sign(dl) == sign(logFC), "specific_nominal",
               fifelse(!is.na(rp) & rp < 0.05 & sign(rl) == sign(logFC), "shared_with_ref", "inconclusive"))))]
    x[, logFC := NULL]
    setnames(x, c("dl", "dp", "dq", "rl", "rp", "cls"),
             paste0(c("diff_logFC_", "diff_PValue_", "diff_FDR_", "ref_logFC_", "ref_PValue_", "class_"), k))
    x[, (paste0("ref_", k)) := rf]
    g <- merge(g, x, by = "gene", all.x = TRUE)
  }
  g[, nominal := PValue < 0.05 & !foreign_low]
  g[, any_shared := class_1 == "shared_with_ref" | class_2 == "shared_with_ref"]
  g[, all_ok := class_1 %in% CLS_OK & class_2 %in% CLS_OK]
  g[, any_tested := class_1 %in% CLS_OK[1:2] | class_2 %in% CLS_OK[1:2]]
  g[, ic_candidate := nominal & !any_shared & all_ok & (is_DEG | any_tested)]
  g[, new_by_ic := ic_candidate & !is_DEG]
  g[, ic_status := fifelse(ic_candidate & is_DEG, "DEG_confirmed",
                   fifelse(ic_candidate, "new_by_ic",
                   fifelse(nominal & any_shared & is_DEG, "DEG_shared",
                   fifelse(nominal & any_shared, "shared",
                   fifelse(nominal & is_DEG, "DEG_partial",
                   fifelse(nominal, "nominal", "not_changed"))))))]
  g[, c("nominal", "any_shared", "all_ok", "any_tested") := NULL]
  ic_list[[tg]] <- g
  message(sprintf("%s: refs %s; %d clean genes; DEG_confirmed %d, new_by_ic %d, shared %d",
                  tg, paste(refs_for(tg), collapse = "+"), nrow(g), sum(g$ic_status == "DEG_confirmed"),
                  sum(g$new_by_ic), sum(g$ic_status %in% c("shared", "DEG_shared"))))
}
ic <- rbindlist(ic_list, fill = TRUE)
# step-23 overall call (robust DEGs of Cardiomyocyte / Endocardial) for cross-reference
f23 <- file.path(dirname(table_dir), "internal_control", "internal_control.csv")
if (file.exists(f23)) {
  s23 <- unique(fread(f23)[, .(cell_type = target, gene, step23_overall = overall)])
  ic <- merge(ic, s23, by = c("cell_type", "gene"), all.x = TRUE)
}
ic[, ic_status := factor(ic_status, levels = c("DEG_confirmed", "new_by_ic", "DEG_partial", "DEG_shared", "shared", "nominal", "not_changed"))]
setorder(ic, cell_type, ic_status, PValue)
fwrite(ic, file.path(work_dir, "ic_genes_all.csv.gz"))
fwrite(ic[ic_candidate == TRUE], file.path(table_dir, "ic_candidates.csv"))
ics <- dcast(ic[, .N, by = .(cell_type, ic_status)], cell_type ~ ic_status, value.var = "N", fill = 0, drop = FALSE)
ics <- merge(ics, ic[, .(n_clean = .N, n_DEG = sum(is_DEG), n_ic_candidates = sum(ic_candidate),
                         n_new_by_ic_up = sum(new_by_ic & logFC > 0), n_new_by_ic_down = sum(new_by_ic & logFC < 0),
                         references = paste(unique(na.omit(c(ref_1, ref_2))), collapse = "+")), by = cell_type], by = "cell_type")
fwrite(ics, file.path(table_dir, "ic_summary.csv"))
print(ics)

# ---- 3) leading edges x IC ----
gs <- fread(file.path(enr_dir, "gsea_all.csv.gz"))[cell_type %in% targets]
cand <- ic[ic_candidate == TRUE, .(cell_type, gene)]
shrd <- ic[ic_status %in% c("shared", "DEG_shared"), .(cell_type, gene)]
le_class <- function(ct, le) {
  le <- strsplit(le, "/", fixed = TRUE)
  cs <- cand[cell_type == ct, gene]; sh <- shrd[cell_type == ct, gene]
  data.table(n_le = lengths(le),
             n_le_ic = vapply(le, function(x) sum(x %in% cs), 0L),
             n_le_shared = vapply(le, function(x) sum(x %in% sh), 0L),
             le_ic_genes = vapply(le, function(x) paste(x[x %in% cs], collapse = "/"), ""),
             le_shared_genes = vapply(le, function(x) paste(x[x %in% sh], collapse = "/"), ""))
}
gs <- gs[, cbind(.SD, le_class(cell_type[1], leadingEdge)), by = cell_type]
gs[, frac_le_ic := round(n_le_ic / n_le, 3)]
gs[, call := fifelse(n_le_ic > n_le_shared, "target-specific", fifelse(n_le_shared > n_le_ic, "shared", "mixed"))]
fwrite(gs[, !"leadingEdge"], file.path(work_dir, "pathway_ic_all.csv.gz"))
tsp <- gs[padj < gsea_fdr & n_le_ic > 0][order(-n_le_ic, -frac_le_ic, padj)][, head(.SD, top_n), by = cell_type]
tsp[, rank := seq_len(.N), by = cell_type]
tsp <- tsp[, .(cell_type, rank, collection, pathway, NES, padj, size, n_le, n_le_ic, frac_le_ic, n_le_shared, call,
               le_ic_genes, le_shared_genes)]
fwrite(tsp, file.path(table_dir, "target_specific_pathways.csv"))
print(tsp[, .(cell_type, rank, pathway = substr(pathway, 1, 50), NES = round(NES, 2), n_le, n_le_ic, n_le_shared)])

# ---- 4) themes ----
KEY <- data.table(theme = "Key CM pathways", dir_hf = NA_integer_, label = c("BCAA degradation", "BCAA catabolism",
                  "Unfolded protein response", "HSF1-dependent transactivation", "Inflammatory response"),
                  requested = c("Valine, leucine and isoleucine degradation", "REACTOME_BRANCHED_CHAIN_AMINO_ACID_CATABOLISM",
                                "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", "REACTOME_HSF1_DEPENDENT_TRANSACTIVATION",
                                "HALLMARK_INFLAMMATORY_RESPONSE"),
                  pathway = c("KEGG_VALINE_LEUCINE_AND_ISOLEUCINE_DEGRADATION", "REACTOME_BRANCHED_CHAIN_AMINO_ACID_CATABOLISM",
                              "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", "REACTOME_HSF1_DEPENDENT_TRANSACTIVATION",
                              "HALLMARK_INFLAMMATORY_RESPONSE"), note = "")
# requested name -> MSigDB name; "sub:" = requested term absent from MSigDB 2026.1 (GO obsolete/merged or not in
# KEGG_LEGACY), closest available set used; NA = no equivalent, reported as not available
TH <- rbindlist(list(
  data.table(theme = "Stress / hypertrophy / cardiomyopathy", dir_hf = 1L, requested = c(
    "cardiac muscle hypertrophy (GO:0003300)", "regulation of cardiac muscle hypertrophy (GO:0010611)",
    "response to muscle stretch (GO:0035994)", "Hypertrophic cardiomyopathy", "Dilated cardiomyopathy",
    "Arrhythmogenic right ventricular cardiomyopathy", "Adrenergic signaling in cardiomyocytes", "cGMP-PKG signaling pathway",
    "Apelin signaling pathway", "WP_HYPERTROPHY_MODEL", "WP_MICRORNAS_IN_CARDIOMYOCYTE_HYPERTROPHY",
    "WP_REGULATION_OF_CARDIAC_HYPERTROPHY_BY_MIR208"), pathway = c(
    "GOBP_MUSCLE_HYPERTROPHY", "GOBP_REGULATION_OF_MUSCLE_HYPERTROPHY", "GOBP_RESPONSE_TO_MUSCLE_STRETCH",
    "KEGG_HYPERTROPHIC_CARDIOMYOPATHY_HCM", "KEGG_DILATED_CARDIOMYOPATHY", "KEGG_ARRHYTHMOGENIC_RIGHT_VENTRICULAR_CARDIOMYOPATHY_ARVC",
    NA, NA, NA, "WP_HYPERTROPHY_MODEL", "WP_MICRORNAS_IN_CARDIOMYOCYTE_HYPERTROPHY", "WP_REGULATION_OF_CARDIAC_HYPERTROPHY_BY_MIR208"),
    note = c("sub: GO:0003300 not in MSigDB 2026.1", "sub: GO:0010611 not in MSigDB 2026.1", "", "", "", "",
             "not in KEGG_LEGACY", "not in KEGG_LEGACY", "not in KEGG_LEGACY", "", "", "")),
  data.table(theme = "Contraction / sarcomere", dir_hf = -1L, requested = c(
    "sarcomere organization (GO:0045214)", "myofibril assembly (GO:0030239)", "cardiac muscle contraction (GO:0060048)",
    "muscle filament sliding (GO:0030049)", "Cardiac muscle contraction", "REACTOME_STRIATED_MUSCLE_CONTRACTION",
    "REACTOME_MUSCLE_CONTRACTION", "WP_STRIATED_MUSCLE_CONTRACTION", "HALLMARK_MYOGENESIS"), pathway = c(
    "GOBP_SARCOMERE_ORGANIZATION", "GOBP_MYOFIBRIL_ASSEMBLY", "GOBP_CARDIAC_MUSCLE_CONTRACTION", "GOBP_ACTIN_MYOSIN_FILAMENT_SLIDING",
    "KEGG_CARDIAC_MUSCLE_CONTRACTION", "REACTOME_STRIATED_MUSCLE_CONTRACTION", "REACTOME_MUSCLE_CONTRACTION",
    "WP_STRIATED_MUSCLE_CONTRACTION", "HALLMARK_MYOGENESIS"),
    note = c("", "", "", "sub: GO:0030049 not in MSigDB 2026.1", "", "", "", "", "")),
  data.table(theme = "Ca2+ handling", dir_hf = -1L, requested = c(
    "regulation of cardiac muscle contraction by calcium ion signaling (GO:0010882)", "calcium ion transport into cytosol (GO:0060402)",
    "Calcium signaling pathway", "REACTOME_ION_HOMEOSTASIS", "WP_CALCIUM_REGULATION_IN_CARDIAC_CELLS"), pathway = c(
    "GOBP_REGULATION_OF_CARDIAC_MUSCLE_CONTRACTION_BY_CALCIUM_ION_SIGNALING", "GOBP_CALCIUM_ION_TRANSPORT_INTO_CYTOSOL",
    "KEGG_CALCIUM_SIGNALING_PATHWAY", "REACTOME_ION_HOMEOSTASIS", "WP_CALCIUM_REGULATION_IN_CARDIAC_CELLS"), note = ""),
  data.table(theme = "Electrical remodelling", dir_hf = -1L, requested = c(
    "cardiac conduction (GO:0061337)", "cardiac muscle cell action potential (GO:0086001)", "membrane repolarization (GO:0086009)",
    "potassium ion transmembrane transport (GO:0071805)", "regulation of heart rate (GO:0002027)", "REACTOME_CARDIAC_CONDUCTION",
    "REACTOME_POTASSIUM_CHANNELS", "REACTOME_VOLTAGE_GATED_POTASSIUM_CHANNELS", "REACTOME_PHASE_0_RAPID_DEPOLARISATION",
    "REACTOME_PHASE_3_RAPID_REPOLARISATION"), pathway = c(
    "GOBP_CARDIAC_CONDUCTION", "GOBP_CARDIAC_MUSCLE_CELL_ACTION_POTENTIAL", "GOBP_MEMBRANE_REPOLARIZATION",
    "GOBP_POTASSIUM_ION_TRANSMEMBRANE_TRANSPORT", "GOBP_REGULATION_OF_HEART_RATE", "REACTOME_CARDIAC_CONDUCTION",
    "REACTOME_POTASSIUM_CHANNELS", "REACTOME_VOLTAGE_GATED_POTASSIUM_CHANNELS", "REACTOME_PHASE_0_RAPID_DEPOLARISATION",
    "REACTOME_PHASE_3_RAPID_REPOLARISATION"), note = ""),
  data.table(theme = "Energy metabolism", dir_hf = -1L, requested = c(
    "fatty acid beta-oxidation (GO:0006635)", "fatty acid oxidation (GO:0019395)", "tricarboxylic acid cycle (GO:0006099)",
    "oxidative phosphorylation (GO:0006119)", "branched-chain amino acid catabolic process (GO:0009083)", "Fatty acid degradation",
    "PPAR signaling pathway", "Oxidative phosphorylation", "Citrate cycle (TCA cycle)", "Valine, leucine and isoleucine degradation",
    "Glycolysis / Gluconeogenesis", "REACTOME_MITOCHONDRIAL_FATTY_ACID_BETA_OXIDATION", "REACTOME_REGULATION_OF_LIPID_METABOLISM_BY_PPARALPHA",
    "REACTOME_BRANCHED_CHAIN_AMINO_ACID_CATABOLISM", "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT", "REACTOME_CITRIC_ACID_CYCLE_TCA_CYCLE",
    "WP_FATTY_ACID_BETAOXIDATION", "WP_PPAR_ALPHA_STIMULATES_GENE_EXPRESSION"), pathway = c(
    "GOBP_FATTY_ACID_BETA_OXIDATION", "GOBP_FATTY_ACID_CATABOLIC_PROCESS", "GOBP_TRICARBOXYLIC_ACID_CYCLE", "GOBP_OXIDATIVE_PHOSPHORYLATION",
    "GOBP_BRANCHED_CHAIN_AMINO_ACID_METABOLIC_PROCESS", "KEGG_FATTY_ACID_METABOLISM", "KEGG_PPAR_SIGNALING_PATHWAY",
    "KEGG_OXIDATIVE_PHOSPHORYLATION", "KEGG_CITRATE_CYCLE_TCA_CYCLE", "KEGG_VALINE_LEUCINE_AND_ISOLEUCINE_DEGRADATION",
    "KEGG_GLYCOLYSIS_GLUCONEOGENESIS", "REACTOME_MITOCHONDRIAL_FATTY_ACID_BETA_OXIDATION",
    "REACTOME_REGULATION_OF_LIPID_METABOLISM_BY_PPARALPHA", "REACTOME_BRANCHED_CHAIN_AMINO_ACID_CATABOLISM",
    "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT", "REACTOME_CITRIC_ACID_CYCLE_TCA_CYCLE", "WP_FATTY_ACID_BETAOXIDATION", NA),
    note = c("", "sub: GO:0019395 not in MSigDB 2026.1", "", "", "sub: GO:0009083 not in MSigDB 2026.1",
             "KEGG_LEGACY name", "", "", "", "", "", "", "", "", "", "", "", "not in WikiPathways 2026.1 (mouse)"))
), use.names = TRUE)
TH[, label := fifelse(grepl("^sub", note), paste0(requested, " †"), requested)]   # dagger = substitute set
THEMES <- rbind(KEY, TH, use.names = TRUE)
THEMES[, theme := factor(theme, levels = unique(theme))]
CM_ONLY <- levels(THEMES$theme)   # all themes are cardiomyocyte themes (CM_ONLY in the request)

read_gmt <- function(f) { l <- strsplit(readLines(f), "\t"); setNames(lapply(l, function(x) unique(x[-(1:2)])), vapply(l, `[`, "", 1)) }
GS <- do.call(c, lapply(list.files(gmt_dir, "^mm_.*\\.gmt$", full.names = TRUE), read_gmt))
THEMES[, available := !is.na(pathway) & pathway %in% names(GS)]
THEMES[!is.na(pathway) & !available, note := paste(note, "set not found in GMT")]
fwrite(THEMES[, .(theme, label, requested, pathway, available, note, expected_direction_HF = dir_hf)], file.path(table_dir, "theme_map.csv"))
tsets <- unique(THEMES[available == TRUE, pathway])

# theme sets missing from gsea_all (size outside 15-500 after restricting to ranked genes): supplementary fgsea
sup <- list()
for (ct in targets) {
  have <- gs[cell_type == ct, pathway]
  miss <- setdiff(tsets, have)
  if (!length(miss)) next
  d <- de[cell_type == ct & technical == FALSE & ambient == FALSE & !is.na(PValue)]
  st <- d[, sign(logFC) * -log10(pmax(PValue, 1e-300))]; names(st) <- d$gene
  st <- st[!duplicated(names(st))]
  set.seed(42); st <- sort(st + runif(length(st), -1e-9, 1e-9), decreasing = TRUE)   # identical to step 24
  set.seed(42)
  r <- suppressWarnings(fgseaMultilevel(GS[miss], st, minSize = 5, maxSize = Inf, eps = 0))
  if (nrow(r)) {
    r <- as.data.table(r)[, leadingEdge := vapply(leadingEdge, paste, "", collapse = "/")]
    r <- cbind(cell_type = ct, collection = "supplementary", r)
    sup[[ct]] <- r[, cbind(.SD, le_class(ct, leadingEdge))]
  }
}
sup <- rbindlist(sup, fill = TRUE)
cols <- c("cell_type", "pathway", "NES", "pval", "padj", "size", "n_le", "n_le_ic", "n_le_shared", "le_ic_genes", "le_shared_genes")
tr <- rbind(cbind(gs[pathway %in% tsets, ..cols], padj_source = "step24"),
            if (nrow(sup)) cbind(sup[, ..cols], padj_source = "supplementary (outside 15-500)") else NULL)
pt <- merge(THEMES[available == TRUE, .(theme, label, pathway, dir_hf, note)], tr, by = "pathway", allow.cartesian = TRUE)
pt[, n_le_other := n_le - n_le_ic - n_le_shared]
pt[, call := fifelse(n_le_ic > n_le_shared, "target-specific", fifelse(n_le_shared > n_le_ic, "shared", "mixed"))]
pt[, matches_HF := fifelse(is.na(dir_hf), NA, sign(NES) == dir_hf)]
pt[, cm_only_theme := theme %in% CM_ONLY]
setorder(pt, theme, label, cell_type)
fwrite(pt[, .(theme, label, pathway, cell_type, NES, pval, padj, padj_source, size, n_le, n_le_ic, n_le_shared, n_le_other, call,
              expected_direction_HF = dir_hf, matches_HF, cm_only_theme, le_ic_genes, le_shared_genes, note)],
       file.path(table_dir, "pathway_themes.csv"))

# ---- figure ----
lv <- unique(THEMES[available == TRUE][, .(theme, label)])
pt[, ylab := factor(paste(theme, label, sep = "||"), levels = rev(paste(lv$theme, lv$label, sep = "||")))]
long <- melt(pt, id.vars = c("theme", "ylab", "cell_type", "NES", "padj", "dir_hf"),
             measure.vars = c("n_le_ic", "n_le_shared", "n_le_other"), variable.name = "class", value.name = "n")
long[, class := factor(c(n_le_ic = "target-specific", n_le_shared = "shared", n_le_other = "other leading edge")[as.character(class)],
                       levels = c("other leading edge", "shared", "target-specific"))]
long[, n_signed := n * sign(NES)]
long[, cell_type := factor(cell_type, levels = targets)]
long[, faded := cell_type != "Cardiomyocyte"]
lab <- long[, .(NES = NES[1], padj = padj[1], tot = sum(n) * sign(NES[1])), by = .(theme, ylab, cell_type)]
lab[, txt := sprintf("%.1f%s", NES, fifelse(padj < 0.001, "***", fifelse(padj < 0.01, "**", fifelse(padj < 0.05, "*", ""))))]
lab[, hj := fifelse(tot >= 0, -0.15, 1.15)]
strip <- unique(THEMES[, .(theme, dir_hf)])
strip[, s := fifelse(is.na(dir_hf), as.character(theme), sprintf("%s\n(HF: %s)", theme, fifelse(dir_hf > 0, "up", "down")))]
long[, theme_s := factor(strip$s[match(theme, strip$theme)], levels = strip$s)]; lab[, theme_s := factor(strip$s[match(theme, strip$theme)], levels = strip$s)]
xr <- max(abs(lab$tot)) * 1.45
pal <- c("target-specific" = "#c0392b", "shared" = "#2e86c1", "other leading edge" = "grey78")
p <- ggplot(long, aes(n_signed, ylab, fill = class, alpha = faded)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.3) +
  geom_text(data = lab, aes(tot, ylab, label = txt, hjust = hj), inherit.aes = FALSE, size = 2.1, colour = "grey15") +
  facet_grid(theme_s ~ cell_type, scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = function(x) sub("^.*\\|\\|", "", x), position = "right") +
  scale_x_continuous(limits = c(-xr, xr)) +
  scale_fill_manual(values = pal, breaks = c("target-specific", "shared", "other leading edge"), name = "leading-edge gene") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.55), guide = "none") +
  labs(x = "leading-edge genes (signed by NES; > 0 up in I4M)", y = NULL,
       title = "Cardiac pathway themes: GSEA leading edges split by the internal control",
       subtitle = paste0("label = NES (* padj < 0.05, ** < 0.01, *** < 0.001); target-specific = IC candidate (DEG_confirmed or new_by_ic, difference test P < 0.05 vs both references); ",
                         "shared = same-sign change in a reference cell type.\nAll themes are cardiomyocyte themes: other cell types shown faded ",
                         "for reference. HF = expected direction in heart failure. † = closest available MSigDB set (theme_map.csv). Missing bar = set not available or not tested.")) +
  theme_bw(base_size = 7.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"), strip.background = element_rect(fill = "grey95"),
        legend.position = "bottom", plot.subtitle = element_text(size = 6.5))
ggsave(file.path(fig_dir, "pathway_themes.png"), p, width = 15, height = 0.17 * nrow(lv) + 3, dpi = 170, limitsize = FALSE)
message("done")
