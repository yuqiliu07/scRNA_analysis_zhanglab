#!/bin/bash
#SBATCH --job-name=pseudobulk
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=24G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/pseudobulk.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/pseudobulk.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 18 步：每只小鼠的 CellBender counts 加总成 pseudobulk（全部核 / 去掉 rescued_cluster / 按细胞类型），
# 以及 WT vs I4M 细胞比例检验（propeller 式 arcsin sqrt + limma，~ sex + genotype；quasibinomial GLM 作敏感性分析）
# 输入：第 17 步的 work_dir/merged/final_annotated.rds；参数见 18_pseudobulk_proportion.R 文件头
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

TABLE_DIR=${TABLE_DIR:-$SCRATCH/FSU_seq/results/tables}
FIG_DIR=${FIG_DIR:-$SCRATCH/FSU_seq/results/figures}
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
export TABLE_DIR FIG_DIR
Rscript $HOME/scrna_project/script/18_pseudobulk_proportion.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
# 只传比例表和 PNG；pseudobulk 矩阵（数据文件）和 PDF 留在 Hoffman
T="--include celltype_proportions.csv --include proportion_test.csv"
P="--include celltype_proportions.png --include celltype_proportions_nonCM.png"
rclone copy  $TABLE_DIR $GDRIVE_ROOT/results/proportion $T
rclone check $TABLE_DIR $GDRIVE_ROOT/results/proportion --one-way $T
rclone copy  $FIG_DIR   $GDRIVE_ROOT/plots/proportion $P
rclone check $FIG_DIR   $GDRIVE_ROOT/plots/proportion --one-way $P
echo "表 → $GDRIVE_ROOT/results/proportion；图 → $GDRIVE_ROOT/plots/proportion"
