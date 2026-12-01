# Drive 结果快照（2026-12-01）

Google Drive `FSU_seq_results/` 中 `results/`、`plots/`、`presentation/` 三个文件夹的副本。

- `results/`：各步骤的结果表（csv）。未包含 `results/emptydrops/*_emptydrops_full.csv`（逐 barcode 表，约 48 MB）。
- `plots/`：各步骤的图。
- `presentation/`：汇报用的汇总表和图（第 26、27 步）。

DE 相关文件夹有两个版本：不带后缀的是 FDR < 0.05；带 `_fdr0.1_lfc0.25` 后缀的是 FDR < 0.1 且 |logFC| ≥ 0.25（第 21b 步及之后）。
生成脚本见 `script/`，参数和更改理由见 `docs/analysis_parameters.md`。
