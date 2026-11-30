#!/usr/bin/env Rscript
# Step 20: write the step-19 subcluster states back into the final object.
#
# Every nucleus gets
#   subcluster  <compartment>_<id> from step 19 (Schwann, not subclustered: "Schwann")
#   state       name of its subcluster (table STATES below; Schwann: "Schwann")
#   flag        ok / low_quality / review / suspected_doublet
#   cell_type_step17  cell_type_final before this step (kept for traceability)
# Rules
#   - suspected_doublet nuclei are removed (low_quality and review are kept, flagged);
#   - Epicardial and Lymphocyte nuclei keep their per-nucleus label: their cell_type_final is not
#     changed, and if their subcluster is not ok they get flag = ok, state = their cell type
#     (the subcluster column still records where they were);
#   - cell_type_final: Immune_8 (T_cell), Immune_9 (B_cell) -> Lymphocyte; Immune_10 (cDC1) ->
#     Dendritic; everything else keeps the step-17 value.
# The object is not re-embedded (umap/harmony of step 17 kept; removed nuclei simply dropped).
#
# Inputs : <FINAL_RDS> (step 17), <SUB_ROOT>/<comp>/<comp>_subcluster_cells.csv.gz (step 19),
#          <TABLE_DIR>/subcluster/refine_subclusters.csv (if present: state/flag columns added)
# Outputs (overwritten):
#   <FINAL_RDS>                         updated object (step-17 version kept once as
#                                       final_annotated.step17.rds next to it)
#   <dir>/final_annotation_per_cell.csv.gz   cell, sample, subcluster, state, flag, cell types, in_final
#   <TABLE_DIR>/final_celltype_counts.csv     cell type x sample (+ in_rescued_cluster, low_quality, review)
#   <TABLE_DIR>/final_state_counts.csv        compartment/state/flag x sample, removed or not
#   <TABLE_DIR>/subcluster/refine_subclusters.csv  + state, flag, n_removed, n_label_override
#   <STATE_JSON> "step_20_refine" added
# Env: FINAL_RDS, SUB_ROOT, TABLE_DIR, STATE_JSON
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(data.table); library(jsonlite) })
scratch    <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
final_rds  <- Sys.getenv("FINAL_RDS", file.path(scratch, "FSU_seq/work_dir/merged/final_annotated.rds"))
sub_root   <- Sys.getenv("SUB_ROOT", file.path(scratch, "FSU_seq/work_dir/subcluster"))
table_dir  <- Sys.getenv("TABLE_DIR", file.path(scratch, "FSU_seq/results/tables"))
state_json <- Sys.getenv("STATE_JSON", file.path(scratch, "FSU_seq/pipeline_state.json"))

STATES <- fread(text = "
subcluster,state,flag
CM_0,vCM_main,ok
CM_1,vCM_high_depth,ok
CM_2,vCM_low_depth,ok
CM_3,CM_low_quality,low_quality
CM_4,CM_lncRNA,review
CM_5,CM+Fib,suspected_doublet
CM_6,CM+EC,suspected_doublet
CM_7,CM+EC_2,suspected_doublet
CM_8,CM+Immune,suspected_doublet
CM_9,CM+Pericyte,suspected_doublet
CM_10,vCM_conduction,ok
CM_11,CM+Endocardial,suspected_doublet
CM_12,CM+Lymphatic_EC,suspected_doublet
CM_13,CM_interferon,ok
EC_0,capillary_EC_low_UMI,ok
EC_1,capillary_EC_2,ok
EC_2,Endocardial_main,ok
EC_3,capillary_EC_high_UMI,ok
EC_4,venous_EC,ok
EC_5,arterial_EC,ok
EC_6,Lymphatic_EC,ok
EC_7,EC+Fib,suspected_doublet
EC_8,valve_endocardium,ok
EC_9,EC+Macrophage,suspected_doublet
EC_10,proliferating_EC,ok
EC_11,EC+Macrophage_2,suspected_doublet
EC_12,EC+CM,suspected_doublet
EC_13,epicardial_mesothelial,ok
Fib_0,Fib_Nkain2,ok
Fib_1,Fib_low_quality,low_quality
Fib_2,Fib_main,ok
Fib_3,Fib_Piezo2,ok
Fib_4,Fib_Pi16,ok
Fib_5,Fib_Dpp4,ok
Fib_6,Fib+EC,suspected_doublet
Fib_7,Fib+Pericyte,suspected_doublet
Fib_8,Fib_neural_like,suspected_doublet
Fib_9,Fib_interferon,ok
Mural_0,Pericyte_Col25a1,ok
Mural_1,Mural_low_quality,low_quality
Mural_2,Pericyte_2,ok
Mural_3,SMC_1,ok
Mural_4,Peri_SMC_Gfra1,review
Mural_5,SMC_2,ok
Mural_6,Pericyte+EC,suspected_doublet
Mural_7,Mural+Macrophage,suspected_doublet
Immune_0,Immune_low_quality,low_quality
Immune_1,Macrophage_1,ok
Immune_2,Macrophage_Lyve1,ok
Immune_3,Macrophage_3,ok
Immune_4,Immune+EC,suspected_doublet
Immune_5,Macrophage+Fib,suspected_doublet
Immune_6,Macrophage_Myo10,suspected_doublet
Immune_7,Monocyte,ok
Immune_8,T_cell,ok
Immune_9,B_cell,ok
Immune_10,cDC1,ok
Immune_11,Immune+CM,suspected_doublet
Immune_12,Immune+Endocardial,suspected_doublet
")
stopifnot(all(STATES$flag %in% c("ok", "low_quality", "review", "suspected_doublet")), !anyDuplicated(STATES$subcluster))
CT_RECODE <- c(Immune_8 = "Lymphocyte", Immune_9 = "Lymphocyte", Immune_10 = "Dendritic")
KEEP_LABEL <- c("Epicardial", "Lymphocyte")
COMPS <- c("CM", "EC", "Fib", "Mural", "Immune")
CT_LEVELS <- c("Cardiomyocyte", "Fibroblast", "Endothelial", "Endocardial", "Lymphatic_EC", "Pericyte",
               "SMC", "Macrophage", "Lymphocyte", "Dendritic", "Schwann", "Epicardial")

# ---- step-19 labels ----
sc <- rbindlist(lapply(COMPS, function(c) {
  x <- fread(file.path(sub_root, c, paste0(c, "_subcluster_cells.csv.gz")), colClasses = list(character = "subcluster"))
  x[, .(cell, compartment = c, subcluster = paste0(c, "_", subcluster))]
}))
stopifnot(!anyDuplicated(sc$cell))
miss <- setdiff(unique(sc$subcluster), STATES$subcluster)
if (length(miss)) stop("subclusters without a state: ", paste(miss, collapse = ", "))
unused <- setdiff(STATES$subcluster, unique(sc$subcluster))
if (length(unused)) stop("states for subclusters that do not exist: ", paste(unused, collapse = ", "))

# ---- object ----
o <- readRDS(final_rds)
if ("cell_type_step17" %in% colnames(o@meta.data)) stop("object already refined (cell_type_step17 present); start from final_annotated.step17.rds")
bak <- sub("\\.rds$", ".step17.rds", final_rds)
if (!file.exists(bak)) { stopifnot(file.copy(final_rds, bak)); message("step-17 object kept as ", bak) }
md <- data.table(cell = colnames(o), sample = o$orig.ident, ct17 = as.character(o$cell_type_final))
md <- merge(md, sc, by = "cell", all.x = TRUE, sort = FALSE)
md <- md[match(colnames(o), cell)]
stopifnot(all(md[is.na(subcluster), ct17] == "Schwann"), all(md[!is.na(subcluster), cell] %in% sc$cell),
          nrow(sc) == sum(!is.na(md$subcluster)))
md[is.na(subcluster), `:=`(compartment = "Schwann", subcluster = "Schwann")]
md <- merge(md, STATES, by = "subcluster", all.x = TRUE, sort = FALSE)[match(colnames(o), cell)]
md[subcluster == "Schwann", `:=`(state = "Schwann", flag = "ok")]
stopifnot(!anyNA(md$state), !anyNA(md$flag))

# per-nucleus labels that take priority over the subcluster flag
md[, label_override := ct17 %in% KEEP_LABEL & flag != "ok"]
md[label_override == TRUE, `:=`(state = ct17, flag = "ok")]
# cell type recode
md[, ct_new := ct17]
md[subcluster %in% names(CT_RECODE) & !ct17 %in% KEEP_LABEL, ct_new := CT_RECODE[subcluster]]
md[, in_final := flag != "suspected_doublet"]
stopifnot(all(md$ct_new %in% CT_LEVELS))

message(sprintf("%d nuclei: %d suspected_doublet removed, %d low_quality, %d review kept; %d Epicardial/Lymphocyte label overrides",
                nrow(md), sum(!md$in_final), sum(md$flag == "low_quality"), sum(md$flag == "review"), sum(md$label_override)))
print(md[, .N, by = .(from = ct17, to = ct_new)][from != to])

o$cell_type_step17 <- factor(md$ct17, levels = intersect(CT_LEVELS, md$ct17))
o$subcluster <- md$subcluster
o$state <- md$state
o$flag <- factor(md$flag, levels = c("ok", "low_quality", "review", "suspected_doublet"))
o$cell_type_final <- factor(md$ct_new, levels = intersect(CT_LEVELS, md$ct_new))
o <- subset(o, cells = md[in_final == TRUE, cell])
o$flag <- droplevels(o$flag)
o$cell_type_final <- droplevels(o$cell_type_final)
stopifnot(!anyNA(o$cell_type_final), ncol(o) == sum(md$in_final))
saveRDS(o, final_rds)
message("saved ", final_rds, " (", ncol(o), " nuclei)")

# ---- tables ----
fwrite(md[, .(cell, sample, compartment, subcluster, state, flag, cell_type_step17 = ct17, cell_type_final = ct_new,
              label_override, in_final)],
       file.path(dirname(final_rds), "final_annotation_per_cell.csv.gz"))
fm <- as.data.table(o@meta.data)
fc <- dcast(fm[, .N, by = .(cell_type_final, orig.ident)], cell_type_final ~ orig.ident, value.var = "N", fill = 0)
fc[, total := rowSums(.SD), .SDcols = -1]
ex <- fm[, .(in_rescued_cluster = sum(rescued_cluster), low_quality = sum(flag == "low_quality"),
             review = sum(flag == "review")), by = cell_type_final]
fc <- merge(fc, ex, by = "cell_type_final")[order(cell_type_final)]
fwrite(fc, file.path(table_dir, "final_celltype_counts.csv"))
print(fc)
stc <- dcast(md[, .N, by = .(compartment, subcluster, state, flag, in_final, sample)],
             compartment + subcluster + state + flag + in_final ~ sample, value.var = "N", fill = 0)
stc[, total := rowSums(.SD), .SDcols = LETTERS[1:8]]
stc <- stc[order(match(compartment, c(COMPS, "Schwann")), suppressWarnings(as.integer(sub(".*_", "", subcluster))))]
fwrite(stc, file.path(table_dir, "final_state_counts.csv"))

rf <- file.path(table_dir, "subcluster", "refine_subclusters.csv")
if (file.exists(rf)) {
  r <- fread(rf, colClasses = list(character = "subcluster"))
  for (k in intersect(c("state", "flag", "n_removed", "n_label_override"), names(r))) r[, (k) := NULL]
  r[, key := paste0(compartment, "_", subcluster)]
  add <- md[subcluster != "Schwann", .(n_removed = sum(!in_final), n_label_override = sum(label_override)), by = .(key = subcluster)]
  r <- merge(merge(r, STATES[, .(key = subcluster, state, flag)], by = "key", all.x = TRUE), add, by = "key", all.x = TRUE)
  r[, compartment := factor(compartment, levels = COMPS)]
  r[, key := NULL]
  r[, subcluster := as.integer(subcluster)]
  setorder(r, compartment, subcluster)
  setcolorder(r, c("compartment", "subcluster", "state", "flag", "n_nuclei", "n_removed", "n_label_override"))
  fwrite(r, rf)
  message("updated ", rf)
}

# ---- pipeline state ----
st <- if (file.exists(state_json)) read_json(state_json, simplifyVector = TRUE) else list(completed = character(0))
st$completed <- I(unique(c(as.character(st$completed), "step_20_refine")))
st$updated <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
st$step_20_refine <- list(script = "script/20_refine_annotation.R", final_rds = final_rds, backup_step17 = bak,
                          n_nuclei = ncol(o), n_removed_suspected_doublet = sum(!md$in_final),
                          n_low_quality = sum(o$flag == "low_quality"), n_review = sum(o$flag == "review"),
                          n_label_override = sum(md$label_override), cell_types = I(levels(o$cell_type_final)))
write_json(st, state_json, auto_unbox = TRUE, pretty = TRUE)
message("done")
