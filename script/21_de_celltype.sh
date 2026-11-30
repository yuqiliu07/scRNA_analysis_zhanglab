#!/bin/bash
#SBATCH --job-name=de_celltype
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=24G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/de_celltype.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/de_celltype.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 21 步：每种细胞类型的 pseudobulk DE（I4M vs WT，edgeR QL，~ sex + genotype），
# 标记 technical / ambient / shared，输出 de_summary.csv 和火山图。参数见 21_de_celltype.R 文件头
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

TABLE_DIR=${TABLE_DIR:-$SCRATCH/FSU_seq/results/tables}
FIG_DIR=${FIG_DIR:-$SCRATCH/FSU_seq/results/figures}
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
export TABLE_DIR FIG_DIR
Rscript $HOME/scrna_project/script/21_de_celltype.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
# 上传 de_summary.csv、显著基因表和火山图 PNG；每种细胞类型的完整 DE 表和 PDF 留在 Hoffman
rclone copy  $TABLE_DIR/de_celltype $GDRIVE_ROOT/results/de_celltype --include "*.csv"
rclone check $TABLE_DIR/de_celltype $GDRIVE_ROOT/results/de_celltype --one-way --include "*.csv"
rclone copy  $FIG_DIR/de_celltype $GDRIVE_ROOT/plots/de_celltype --include "*.png"
rclone check $FIG_DIR/de_celltype $GDRIVE_ROOT/plots/de_celltype --one-way --include "*.png"
echo "表 → $GDRIVE_ROOT/results/de_celltype；图 → $GDRIVE_ROOT/plots/de_celltype"
