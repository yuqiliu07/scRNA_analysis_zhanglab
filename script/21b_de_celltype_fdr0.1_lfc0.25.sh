#!/bin/bash
#SBATCH --job-name=de_celltype_b
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=24G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/de_celltype_b.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/de_celltype_b.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 21b 步：与第 21 步相同的 celltype pseudobulk DE（edgeR QL，~ sex + genotype），
# 但 DEG = FDR < 0.1 且 |logFC| >= 0.25；technical / ambient / shared 标记、汇总和火山图都按这个 DEG 定义。
# 输出写到独立目录 de_celltype_fdr0.1_lfc0.25，不覆盖第 21 步（第 22–26 步依赖的是第 21 步结果）
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

NAME=de_celltype_fdr0.1_lfc0.25
TABLE_DIR=${TABLE_DIR:-$SCRATCH/FSU_seq/results/tables}
FIG_DIR=${FIG_DIR:-$SCRATCH/FSU_seq/results/figures}
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
export TABLE_DIR FIG_DIR DE_NAME=$NAME DE_DIR=$SCRATCH/FSU_seq/work_dir/$NAME FDR_CUT=0.1 LFC_CUT=0.25 DEG_REQUIRE_LFC=1
Rscript $HOME/scrna_project/script/21_de_celltype.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
# 只传 de_summary.csv、DEG 表和火山图 PNG；完整 DE 表、rds 和 PDF 留在 Hoffman
rclone copy  $TABLE_DIR/$NAME $GDRIVE_ROOT/results/$NAME --include "*.csv"
rclone check $TABLE_DIR/$NAME $GDRIVE_ROOT/results/$NAME --one-way --include "*.csv"
rclone copy  $FIG_DIR/$NAME $GDRIVE_ROOT/plots/$NAME --include "*.png"
rclone check $FIG_DIR/$NAME $GDRIVE_ROOT/plots/$NAME --one-way --include "*.png"
echo "表 → $GDRIVE_ROOT/results/$NAME；图 → $GDRIVE_ROOT/plots/$NAME"
