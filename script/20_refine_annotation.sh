#!/bin/bash
#SBATCH --job-name=refine_annot
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=24G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/refine_annot.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/refine_annot.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 20 步：把第 19 步亚群的 state / flag 写回 final_annotated.rds，移除 suspected_doublet，
# T/B → Lymphocyte、cDC1 → Dendritic；Epicardial / Lymphocyte 保留逐核标签。覆盖 rds 和相关表；
# step-17 版本首次运行时备份为 final_annotated.step17.rds。规则见 20_refine_annotation.R 文件头
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1

TABLE_DIR=${TABLE_DIR:-$SCRATCH/FSU_seq/results/tables}
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
export TABLE_DIR
Rscript $HOME/scrna_project/script/20_refine_annotation.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
# 只传小表；rds 和逐核表留在 Hoffman
T="--include final_celltype_counts.csv --include final_state_counts.csv"
rclone copy  $TABLE_DIR $GDRIVE_ROOT/results/refine $T
rclone check $TABLE_DIR $GDRIVE_ROOT/results/refine --one-way $T
rclone copy  $TABLE_DIR $GDRIVE_ROOT/results/rescue --include final_celltype_counts.csv
rclone check $TABLE_DIR $GDRIVE_ROOT/results/rescue --one-way --include final_celltype_counts.csv
rclone copy  $TABLE_DIR/subcluster $GDRIVE_ROOT/results/subcluster --include refine_subclusters.csv
rclone check $TABLE_DIR/subcluster $GDRIVE_ROOT/results/subcluster --one-way --include refine_subclusters.csv
echo "表 → $GDRIVE_ROOT/results/refine（final_celltype_counts 同步到 results/rescue，refine_subclusters 到 results/subcluster）"
