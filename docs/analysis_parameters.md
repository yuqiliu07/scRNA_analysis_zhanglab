# FSU_seq 分析参数、参数更改与理由

snRNA-seq，小鼠心脏 8 只：A–D 为 WT（A、B 雄，C、D 雌），E–H 为 I4M（E、F 雄，G、H 雌）。
脚本在 `script/`（步骤编号与 `script/README.md` 一致），在 hoffman2 上运行，根目录 `$SCRATCH/FSU_seq`。

最后更新：2026-11-30

---

## 一、数据和预处理

| 环节 | 步骤 | 关键参数 | 更改及理由 |
|---|---|---|---|
| 比对 | 01–02 | 采用 Novogene 交付的 Cell Ranger 8.0.1 + mm10-2020-A（GENCODE M23），include-introns | 自己跑的是 CR 9.0.0 + GRCm39-2024-A（GENCODE M33）。参考基因组与 Novogene 不一致，为了与交付结果可比，改用 mm10 h5。GRCm39 版结果备份在 Drive `GRCm39_results/` |
| 空液滴判定 | 02–03 | barcode rank 平台分析：取 0.6–1.0 × n(UMI > 50) 的平台区间，用其上四分位数 plateau_q75 作为 lower；EmptyDrops niters 10000，FDR < 0.001 | 这批样本 ambient RNA 很高（平台在 172–439 UMI），所以用 plateau_q75 作为 lower |
| QC | 04–05 | scuttle：log nUMI 和 nGene 超出中位数 ± 5 MAD 判为不合格；pct_mt 高于中位数 + 3 MAD 判为不合格 | pct_mt 普遍很低（中位数 0.5–1.1%，符合细胞核数据），nUMI 和 nGene 用宽松的 5 MAD，只剔除明显离群的核 |
| 双细胞 | 05 | scDblFinder，dbr = min(0.004 × n/1000, 0.15) | 按 GEM-X 的双细胞率估计；上限 0.15 用来避免细胞多的样本预期双细胞率过高 |
| 合并 | 07 | 只保留 pass_qc_singlet；基因在 ≥ 10 个细胞中表达；每个样本取 vst HVG 3000 个后求并集 | 第一次合并后 layer 名是 counts.1..8，改为 counts.A..H |

## 二、环境 RNA 校正

| 环节 | 步骤 | 关键参数 | 更改及理由 |
|---|---|---|---|
| SoupX | 12 | soup 取 UMI ≤ plateau_q75 的液滴；cluster 用第 11 步结果；rho 用 autoEstCont 估计，失败时用 CM 基因在非心肌 cluster 中的计数估计 | 只作为对照，与 CellBender 比较后（第 14 步）没有采用 |
| CellBender | 13 | expected-cells 取 EmptyDrops 的细胞数；total-droplets = 平台起点 + 5000；lr 1e-4；60 epochs | B、D 曾改用 lr 5e-5（B 在 1e-4 时第 1 个 epoch 出现 numel 溢出），环境修复后都恢复 1e-4。B 和 G 在 60 epochs 时漏掉大量非心肌核，改为 150 epochs（旧结果在 `cellbender_mm10/_prev_run/`）。改用 torch 1.13.1 + pyro 1.8.6 修复 checkpoint 问题；排除 GPU 有故障的 g12 节点 |
| 采用 CellBender | 14–15 | 第 15 步以后都用 CellBender 校正后的 counts | 和 SoupX 对比，CellBender 去掉非心肌核中残留 CM 基因的效果更好 |

## 三、整合、聚类和注释

| 环节 | 步骤 | 关键参数 | 更改及理由 |
|---|---|---|---|
| 全体细胞整合 | 09–11，第 15 步用 CellBender counts 重做 | HVG 并集；PCA 计算 50 个、使用前 30 个；Harmony（按样本，最多迭代 20 次）；k = 20；Leiden（igraph）resolution 1.0；小于 10 个核的 cluster 并入相邻 cluster；第 15 步要求校正后 nGene ≥ 200 | 服务器上没有 leidenbase，改用 igraph 的 Leiden |
| 去掉低质量 cluster | 16 | 第 15 步的 cluster 14、26、30 | 根据 17 个 marker panel 和质量指标判定为低质量 |
| 双细胞处理 | 17 | 双细胞 cluster 6、7、12、13、15、18–23、31–33；Harmony 空间 15 个近邻中 ≥ 70% 一致且属于本谱系就救回；同时识别淋巴细胞；cluster 34 判为 Epicardial | 内存从 32 GB 提高到 96 GB（ScaleData 时内存不足）。重新嵌入后，按人工判断：cluster 14、16、21 去掉；10、22、24 保留并标记 rescued_cluster |
| 救回核重新聚成的 cluster | 17 | 救回核占 ≥ 90% 的新 cluster，主细胞类型 < 80% 则移除，否则保留并标记 `rescued_cluster` | 救回的核会重新聚成混合 cluster，等于原来的双细胞 cluster 又出现了 |
| SMC 豁免 | 17 | `MIXED_PROTECT_CELLTYPES = SMC` | 真实的 SMC cluster 被混合谱系规则误删 |
| 亚群聚类 | 19 | 5 个 compartment：CM（res 0.8）、EC、Fib、Mural、Immune（res 0.5）；去掉技术基因（`^mt-`、`^Rp[ls]`、Gm42418、Cmss1、Lars2、Malat1、AY036118）和 CellBender 环境谱前 50 的基因（只去掉来自其他细胞类型的）后取 HVG 2000；PCA 30 + Harmony；k = 20；Leiden；Wilcoxon FindAllMarkers，logFC > 0.5，每个 cluster 取前 40 | 防止技术基因和环境 RNA 驱动亚群划分 |
| 精细注释 | 20 | 59 个亚群各标注 state 和 flag（ok / low_quality / review / suspected_doublet）；移除 suspected_doublet，保留 low_quality 和 review；Immune_8/9 改为 Lymphocyte，Immune_10 改为 Dendritic；Epicardial 和 Lymphocyte 保留逐核标签 | 按人工注释方案。逐核标签是为了避免这两类少量细胞因为所在亚群被判为双细胞而被一起删掉。第 17 步版本备份为 `final_annotated.step17.rds` |

最终对象有 156,050 个核、12 种细胞类型（CM 61,509、EC 36,607、Fib 30,187、Peri 7,742、Endocardial 7,518、Mac 6,463、LEC 2,855、SMC 1,444、Schwann 780、Lymphocyte 694、Dendritic 141、Epicardial 110）。

## 四、比例和差异分析

| 环节 | 步骤 | 关键参数 | 更改及理由 |
|---|---|---|---|
| 比例检验 | 18 | 对比例做 arcsin-sqrt 转换后用 limma `~ sex + genotype`（robust）检验；quasibinomial GLM 作敏感性分析；分母分别用全部核和非 CM 核 | 加入非 CM 分母，是因为 CM 占比很大，会掩盖其他细胞类型比例的变化 |
| 细胞类型 DE | 21 | 每只小鼠 CellBender counts 加总成 pseudobulk；排除 low_quality 核；每只小鼠 ≥ 10 个核，每个基因型 ≥ 3 只小鼠；edgeR filterByExpr、TMM、`estimateDisp`、`glmQLFit(robust)`；`~ sex + genotype`；**DEG 定义为 FDR < 0.05** | low_quality 亚群主要由 ambient 和技术基因组成，所以排除。纳入 sex 是因为两组各有 2 公 2 母。Epicardial 因为核数不够没有做 |
| DE 标记 | 21 | technical：上面的技术基因加 `^Hb[ab]-`；ambient：CellBender 环境谱前 200、在其他细胞类型中表达最高且高 ≥ 5 倍；shared：≥ 3 种细胞类型同方向都是 DEG；clean：DEG 中既非 technical 也非 ambient | technical 和 ambient 基因在 I4M 中下调，原因是 I4M 样本的 ambient RNA 更少，需要单独标出来 |
| **新版本 DE** | 21b | **DEG 定义为 FDR < 0.1 且 \|logFC\| ≥ 0.25**（`DEG_REQUIRE_LFC=1`），其余与第 21 步相同 | 放宽 FDR 提高检出，同时用 logFC 门槛排除效应很小的变化。CM 的 DEG 从 263 个增加到 1155 个，Endocardial 从 53 个增加到 91 个。原版本结果保留 |
| 亚群 DE | 22 | 只用 flag 为 ok/review 的亚群，不含 label override 的核；每个亚群用 edgeR QL `~ sex + genotype`；特异性检验在 compartment 内用 `~ mouse + subcluster + subcluster:I4M`，检验本亚群与其他亚群平均值的差，并做异质性 F 检验；DEG 分为 specific / shared_compartment / not_specific；细胞类型 DEG 归属为 subcluster_specific / broad / unresolved | 在同一只小鼠内部比较亚群，可以抵消小鼠之间的差异。原先逐个 DEG 循环太慢，改为表连接实现。新版本中亚群 DEG 也用 FDR < 0.1 且 \|logFC\| ≥ 0.25 |

## 五、内部对照和富集

| 环节 | 步骤 | 关键参数 | 更改及理由 |
|---|---|---|---|
| robust DEG | 23 | clean、非 shared、非 foreign_low（两组 CPM 都 < 2 且其他细胞类型高 ≥ 20 倍），并且至少一个亚群同方向 P < 0.05 | foreign_low 用来排除本细胞类型几乎不表达、很可能来自污染的基因 |
| 内部对照 | 23 | 每只小鼠计算 logCPM(目标) − logCPM(参照)（TMM，prior.count 2）；`eBayes(lmFit(d, ~ sex + genotype), trend = TRUE, robust = TRUE)`，检验基因型系数；参照为 Fib 和 EC；BH 校正只在 robust DEG 之间做；每个基因按参照分为 specific / specific_nominal / ref_not_expressed / shared_with_ref / inconclusive，综合为 confirmed / partial / shared | 同一只小鼠内配对比较：全局效应（ambient、样本质量）会在差值里抵消 |
| 全基因组内部对照 | 25 | 目标细胞 CM、Endocardial、EC、Fib；EC 的参照改为 Fib + CM，Fib 的参照改为 EC + CM；new_by_ic 的条件：不是 DEG、目标细胞 P < 0.05、两个参照的差值检验都同向 P < 0.05（或一个参照不表达）、没有任何参照同方向变化；DEG 的确认规则与第 23 步相同 | 最初要求差值检验全基因组 FDR < 0.05，结果 4 种细胞都是 0 个基因（最小 FDR 0.07，8 只小鼠检验力不够），所以改为名义水平，并标为**探索性**。DEG 曾被误判少了 66 个（两个参照都不表达的 DEG 没算进去），已改回与第 23 步一致 |
| 基因集 | 24a | msigdbr 26.1.1（MSigDB 2026.1）小鼠原生版本：GO BP、Reactome、WikiPathways、Hallmark；KEGG 用人的 C2 CP:KEGG_LEGACY 经直系同源映射到小鼠 | 小鼠原生版本没有 KEGG |
| GSEA | 24 | fgseaMultilevel；排序统计量 sign(logFC) × −log10 P，加极小随机扰动打破并列（seed 42）；基因集大小 15–500；eps 0；BH 按细胞类型 × 基因集合分别校正 | technical 和 ambient 基因不参与任何分析，避免核糖体、线粒体或 CM 环境 RNA 基因把相关通路推上去 |
| ORA | 24 | 超几何检验 `phyper(k-1, K, N-K, n, lower.tail = FALSE)` + BH（按细胞类型 × 方向 × 基因集合）；FDR ≤ 0.05；all/up/down 每组需 ≥ 15 个 clean DEG；基因集大小 10–500；背景基因为该细胞类型被检验的 clean 基因 | ORA 的 DEG 改为直接用输入 DE 结果的 `is_DEG`（原来写死为 FDR < 0.05），这样新版本自动用 FDR < 0.1 且 \|logFC\| ≥ 0.25 |
| 通路 × 内部对照 | 25 | GSEA leading edge 按 target-specific（IC 候选）/ shared / other 分类；每种细胞类型取 padj < 0.05 的通路中 leading edge 候选基因最多的 10 条；心脏主题通路画堆叠条形图 | 有 5 个 GO term 在 MSigDB 2026.1 中已经没有（GO:0003300、0010611、0030049、0019395、0009083），用最接近的基因集替代（图中标 †）。Adrenergic、cGMP-PKG、Apelin 不在 KEGG_LEGACY 中，WP_PPAR_ALPHA 小鼠版没有，这几条没有画。"Fatty acid degradation" 在 KEGG_LEGACY 中名为 KEGG_FATTY_ACID_METABOLISM。大小超出 15–500 的主题基因集单独补跑 fgsea（大小 ≥ 5，不设上限，padj 只在补跑的基因集之间校正） |

## 六、版本管理

| 版本 | DEG 定义 | 位置 |
|---|---|---|
| 原版本 | FDR < 0.05 | 第 21–25 步默认目录：`work_dir/de_celltype`、`results/tables/<step>`、`results/figures/<step>`；Drive `results/<step>`、`plots/<step>` |
| 新版本 | FDR < 0.1 且 \|logFC\| ≥ 0.25 | 第 21b 步：`work_dir/de_celltype_fdr0.1_lfc0.25`。第 22–25 步：`DE_VERSION=fdr0.1_lfc0.25`（见 `script/de_version.sh`），输出到 `work_dir/fdr0.1_lfc0.25/`、`results/{tables,figures}_fdr0.1_lfc0.25/`；Drive `results/<step>_fdr0.1_lfc0.25`、`plots/<step>_fdr0.1_lfc0.25` |

第 26 步 presentation 汇总表（`de_celltype_tags_logfc.csv`）默认使用新版本，`DE_NAME=de_celltype` 可改回原版本。

## 七、运行环境
- R 4.6.1（`module load R/4.6.1`）；edgeR 4.10.7，limma 3.68.5，fgsea 1.38.0，msigdbr 26.1.1；Seurat v5。
- Slurm：account pi_hzh，partition campus。sbatch 作业一律由用户提交。
- Google Drive（`gdrive:FSU_seq_results`）只放结果表和图，不放代码和数据文件。
