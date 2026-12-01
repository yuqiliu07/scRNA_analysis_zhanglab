# FSU_seq scripts（10x snRNA-seq，小鼠，样本 A–H）

在 hoffman2 上运行。关键参数、参数更改与理由汇总见 [`../docs/analysis_parameters.md`](../docs/analysis_parameters.md)。
路径都以 `$SCRATCH/FSU_seq` 为根目录，sbatch 一律由用户自己提交。
从步骤 02 起，下游使用 Novogene 提供的 mm10 h5（Cell Ranger 8.0.1，`refdata-gex-mm10-2020-A`），
放在 `02_cellranger/shared_h5/<s>/outs/`。

| 步骤 | 脚本 | 运行方式 | 输出（`work_dir/`） |
|---|---|---|---|
| 00 | `00_download_ref.sh` | bash | 下载 GRCm39 参考基因组（自己跑 Cell Ranger 时用） |
| 01 | `01_cellranger_<s>.sh`、`01_submit_all_cellranger.sh` | sbatch | Cell Ranger 9.0.0 count（GRCm39；已被 Novogene 的 mm10 结果取代） |
| 02 | `02_plateau_barcode_rank.py` | 登录节点运行 python | `emptydrops_mm10/plateau.csv`，barcode rank 图 |
| 03 | `03_emptydrops.R`、`03_emptydrops_<s>.sh` | sbatch（设置 `CR_DIR`/`OUT_DIR`） | `emptydrops_mm10/<s>_emptydrops_{full,summary}.csv`；参数 lower = plateau_q75，FDR < 0.001 |
| 04 | `04_qc_mad_hist.py` | 登录节点运行 python | `qc_mad_hist.png`、`qc_mad_thresholds.csv` |
| 05 | `05_qc_doublet.R`、`05_qc_doublet_<s>.sh` | sbatch | `qc_mm10/<s>_qc_doublet_flags.csv`（scuttle QC + scDblFinder） |
| 06 | `06_qc_doublet_summary_plot.py` | 登录节点运行 python | `qc_mm10/qc_doublet_summary.png` |
| 07 | `07_install_Seurat.sh`、`07_seurat_merge.R/.sh` | sbatch | `seurat_mm10/fsu_merged_mm10.rds`（只保留 pass_qc_singlet 的细胞；layer 为 counts.A..H；HVG 取各样本并集） |
| 08 | `08_umap_mixing.R/.sh` | sbatch | `umap_mm10/`：PCA → UMAP（PC 1–20，未做整合），并计算 kNN mixing score（可选，尚未运行） |
| 09 | `09_harmony_cluster.R/.sh` | sbatch | `harmony_mm10/`：PCA（计算 50 个 PC，使用前 30 个）→ Harmony（按样本整合）→ UMAP + SNN（k=20）→ Leiden（igraph，resolution=1.0）；输出整合前后的 UMAP 对比图和 cluster 图 |
| 10 | `10_compare_novogene_umap.R/.sh` | sbatch | `compare_novogene/`：与 Novogene 交付的 UMAP/cluster 对比（细胞重叠、ARI、2D kNN 混合度、交叉着色 UMAP） |
| 11 | `11_cluster_clean_annot.R/.sh` | sbatch | `annot_mm10/`：清理小 cluster（< 10 个核并入近邻 cluster）；UMAP 按 cluster/doublet score/pct_mt 着色；各 cluster nGene 中位数；用原始代码的 17 个 marker panel 生成 cluster × 细胞类型热图 |
| 12 | `12_soupx.R/.sh` | sbatch | `soupx_mm10/`：每个样本运行 SoupX（soup = UMI ≤ plateau_q75 的 barcode，cluster = 第 11 步的 leiden_clean）；rho 用 autoEstCont，失败时用 CM 基因在非心肌 cluster 中的计数估计；`soupx_rho.csv`、rho 分布图、校正后计数 `<s>_soupx_counts.rds` |
| 13 | `13_install_cellbender.sh`、`13_make_cellbender_scripts.py`、`13_cellbender_<s>.sh`、`13_submit_all_cellbender.sh`（可带样本名）、`13_cellbender_curves.py` | 登录节点运行 python 生成脚本，然后 sbatch（GPU）；跑完后用 curves 脚本画学习曲线 | `cellbender_mm10/<s>/`：CellBender remove-background（expected-cells = EmptyDrops 细胞数，total-droplets = plateau_rank_start + 5000，learning-rate 1e-4；epochs = 60，B 和 G 为 150（60 epochs 时 cell calling 漏掉大量非心肌核，重跑；旧结果在 `cellbender_mm10/_prev_run/`）；排除 g12 节点（GPU 故障）；环境 `$HOME/envs/cellbender_t113`：torch 1.13.1 + pyro 1.8.6）；`cellbender_learning_curves.png`、`cellbender_convergence.csv` |
| 14 | `14_compare_ambient.R`、`14_compare_ambient.sh` | sbatch（CPU，48 GB） | `ambient_compare_mm10/`：在第 11 步的核上比较 SoupX 与 CellBender（总去除比例 vs rho、按细胞类型的去除比例、非心肌核中残留的心肌基因、去除最多的基因），以及 CellBender 与 EmptyDrops 的细胞判定 |
| 15 | `15_cellbender_harmony.R/.sh` | sbatch（4 CPU × 24 GB） | `harmony_cb_mm10/`：用 CellBender 校正后的 counts 重做 07/09/11（核 = pass_qc_singlet ∩ CellBender 细胞 ∩ 校正后 nGene ≥ 200；HVG 并集 → PCA 30 → Harmony → Leiden 1.0 → 清理小 cluster → panel 打分）；与第 11 步 cluster 对比（ARI、交叉表热图、按旧细胞类型着色的 UMAP、各细胞类型 CM panel 分数 raw vs CellBender） |
| 16 | `16_cb_clean_panels.R` | 登录节点 Rscript（只读第 15 步的表） | `harmony_cb_mm10/clean/`：去掉低质量 cluster（默认 14、26、30，可用 `DROP_CLUSTERS` 改），对保留的 cluster 用 17 个 marker panel（data layer 平均 log 表达量）找 panel_1 / panel_2：`cluster_panels_clean.csv`、`cluster_panel_heatmap_clean.png` |
| 17 | `17_rescue_doublets.R/.sh`（step 5C） | sbatch（4 CPU × 96 GB） | 双细胞 cluster（默认 6、7、12、13、15、18–23、31–33）中单谱系核的 KNN 救回（Harmony 空间 15 近邻，≥70% 同意且属于自身谱系）+ 全体核的淋巴细胞识别 + 重新嵌入后检查混合 cluster；救回核 ≥90% 的新 cluster：主细胞类型 <80% 则移除（原混合双细胞 cluster 重现），否则保留并标记 `rescued_cluster`；SMC cluster 不受混合谱系规则影响（`MIXED_PROTECT_CELLTYPES`）；输出 `work_dir/merged/final_annotated.rds`（`cell_type_final`、`rescue_status`）、`results/tables/rescue_summary.csv`、`new_cluster_check.csv`、`final_celltype_counts.csv`、`results/figures/rescue_umap.pdf`，更新 `pipeline_state.json` |
| 18 | `18_pseudobulk_proportion.R/.sh` | sbatch（2 CPU × 48 GB） | 每只小鼠 CellBender counts 加总的 pseudobulk（全部核、去掉 `rescued_cluster`、按细胞类型），写到 `work_dir/pseudobulk/`；WT vs I4M 细胞比例检验（arcsin sqrt + limma `~ sex + genotype`，quasibinomial GLM 敏感性分析；分母为全部核和非 CM 核），输出 `results/tables/celltype_proportions.csv`、`proportion_test.csv` 和 `results/figures/celltype_proportions*.png/pdf` |
| 19 | `19_subcluster.R/.sh` | sbatch array 0–4（每个 2 CPU × 64 GB） | 五个 compartment 的亚群聚类：CM（res 0.8）、EC（Endothelial/Endocardial/Lymphatic_EC/Epicardial）、Fib、Mural（Pericyte/SMC）、Immune（Macrophage/Lymphocyte）（res 0.5）；去掉技术基因（mt-、Rp[ls]、Gm42418、Cmss1、Lars2、Malat1、AY036118）和其他细胞类型来源的 ambient 基因（CellBender 环境谱前 50）后取 HVG 2000，PCA 30 + Harmony，k=20，Leiden；Wilcoxon FindAllMarkers（logFC > 0.5，每个 cluster top 40）；输出 `work_dir/subcluster/<comp>/`、`results/tables/subcluster/`、`results/figures/subcluster/` |
| 20 | `20_refine_annotation.R/.sh` | sbatch（2 CPU × 48 GB） | 把第 19 步亚群的 `state` / `flag`（ok / low_quality / review / suspected_doublet）写回 `final_annotated.rds`：移除 suspected_doublet，保留 low_quality 和 review；Immune T/B → Lymphocyte，cDC1 → Dendritic；Epicardial / Lymphocyte 保留逐核标签；step-17 版本备份为 `final_annotated.step17.rds`；覆盖 `final_celltype_counts.csv`，新增 `final_state_counts.csv`、`final_annotation_per_cell.csv.gz`，`refine_subclusters.csv` 加 state / flag 列。之后重跑第 18 步 |
| 21 | `21_de_celltype.R/.sh` | sbatch（2 CPU × 48 GB） | 每种细胞类型的 pseudobulk DE，I4M vs WT：edgeR QL，`~ sex + genotype`，不含 low_quality 核；每个基因标记 technical / ambient（CellBender 环境谱前 200 且主要由其他细胞类型表达，≥5 倍）/ shared（≥3 种细胞类型同方向显著）；输出 `work_dir/de_celltype/`（完整表）、`results/tables/de_celltype/de_summary.csv`、`de_deg_all.csv`、`results/figures/de_celltype/volcano_*.png` |
| 21b | `21b_de_celltype_fdr0.1_lfc0.25.sh`（调用 `21_de_celltype.R`） | sbatch（2 CPU × 24 GB） | 与第 21 步相同的 celltype DE，但 DEG = FDR < 0.1 且 \|logFC\| ≥ 0.25（`DEG_REQUIRE_LFC=1`）；tag、汇总、火山图都按此定义；输出到独立的 `de_celltype_fdr0.1_lfc0.25/`（work_dir、tables、figures），不覆盖第 21 步 |
| 22 | `22_de_subcluster.R/.sh` | sbatch（2 CPU × 48 GB），在第 21 步之后 | 每个亚群（flag 为 ok/review，不含 label override 核）的 pseudobulk DE（edgeR QL，`~ sex + genotype`）；compartment 内用 `~ mouse + subcluster + subcluster:I4M` 检验特异性（本亚群 vs 其他亚群平均）和异质性；DEG 分为 specific / shared_compartment / not_specific；第 21 步细胞类型 DEG 归属到亚群（subcluster_specific / broad / unresolved）；输出 `results/tables/de_subcluster/`（de_subcluster_summary、deg_specificity、celltype_deg_attribution）和 `results/figures/de_subcluster/` |
| 23 | `23_internal_control.R` | 登录节点或 sbatch（`23_internal_control.sh`）（`Rscript`，读第 21/22 步的小表） | CM 和 Endocardial 的 robust DEG（clean、非 shared、非 foreign_low、亚群支持）内部对照：limma eBayes 检验 logCPM(target) − logCPM(Fibroblast / Endothelial) 在 `~ sex + genotype` 下的基因型系数；分类 specific / specific_nominal / ref_not_expressed / shared_with_ref / inconclusive；输出 `results/tables/internal_control/`、`results/figures/internal_control/internal_control_scatter.png` |
| 24a | `24a_make_gmt.R` | 登录节点（需要联网，只运行一次） | msigdbr 2026.1 小鼠基因集写成 GMT：GO BP、Reactome、WikiPathways、Hallmark（小鼠原生 MSigDB），KEGG（人 CP:KEGG_LEGACY 经直系同源映射）；输出 `reference/genesets/mm_*.gmt` |
| 24 | `24_enrichment.R/.sh` | sbatch（4 CPU × 32 GB） | 每种细胞类型的 GSEA（fgseaMultilevel，排序统计量 sign(logFC)·−log10 P，基因集 15–500）和 ORA（clean DEG 的超几何检验 + BH，all/up/down 各需 ≥ 15 个 DEG，基因集 10–500，FDR ≤ 0.05）；technical/ambient 基因不参与；输出 `results/tables/enrichment/`（gsea_sig、ora_sig、enrichment_summary）和 `results/figures/enrichment/` |
| 25 | `25_ic_pathways.R/.sh` | sbatch（2 CPU × 16 GB） | 全基因组内部对照（CM/Endocardial 参照 Fib+EC；EC 参照 Fib+CM；Fib 参照 EC+CM；limma 检验 logCPM 差值的基因型系数）→ ic_candidates（DEG_confirmed 与第 23 步规则一致；new_by_ic = 非 DEG、目标 P < 0.05、两个参照差值检验同向 P < 0.05 或一个不表达，探索性）；GSEA leading edge 与 ic_candidates 交叉，每种细胞类型取重叠最多的 10 条显著通路 → `target_specific_pathways.csv`；心脏主题通路条形图 `pathway_themes.png`（leading edge 按 target-specific/shared/other 堆叠）；输出 `results/tables/pathway_ic/`、`results/figures/pathway_ic/`、`work_dir/pathway_ic/` |
| 26 | `26_presentation.R/.sh` | sbatch（1 CPU × 32 GB）；`MODE=table` 可在登录节点运行 | presentation 用：DE 所用细胞核（去掉 low_quality、只含第 21 步检验过的细胞类型）的 UMAP by cluster（cb_cluster，图例标多数细胞类型）和 by sample；每种细胞 DE tag 比例 + logFC 汇总表 `de_celltype_tags_logfc.csv`（默认用第 21b 步 FDR < 0.1、|logFC| ≥ 0.25 的结果，`DE_NAME=de_celltype` 改回第 21 步）；输出 `results/presentation/`，上传 Drive `presentation/` |
| — | `de_version.sh` | 被第 22–25 步 .sh source | `DE_VERSION` 开关：为空时用第 21 步结果（FDR < 0.05），路径不变；`DE_VERSION=fdr0.1_lfc0.25` 时读第 21b 步结果，第 22 步亚群 DEG 也用 FDR < 0.1 且 \|logFC\| ≥ 0.25，输出写到 `work_dir/fdr0.1_lfc0.25/`、`results/{tables,figures}_fdr0.1_lfc0.25/`，Drive 上为 `results/<step>_fdr0.1_lfc0.25`、`plots/<step>_fdr0.1_lfc0.25`。用法：`sbatch --export=ALL,DE_VERSION=fdr0.1_lfc0.25 <script>.sh` |

需要安装的 R 包见 `03_install_R_packages.sh`、`05_install_R_packages.sh`、`07_install_Seurat.sh`，
R 版本为 R/4.6.1。

上传 Google Drive（`gdrive:FSU_seq_results`）的规则：只传图片、汇总 CSV、参数和 Slurm 日志，
不传数据文件（h5/rds/逐细胞矩阵）和代码。
