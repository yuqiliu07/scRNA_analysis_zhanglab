#!/bin/bash
#SBATCH --job-name=de_subcluster
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=24G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/de_subcluster.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/de_subcluster.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 22 步：每个亚群的 pseudobulk DE（I4M vs WT），以及 DEG 的亚群特异性
# （compartment 内 ~ mouse + subcluster + subcluster:I4M 交互模型）。需要第 21 步的输出。
# 参数见 22_de_subcluster.R 文件头
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

TABLE_DIR=${TABLE_DIR:-$SCRATCH/FSU_seq/results/tables}
FIG_DIR=${FIG_DIR:-$SCRATCH/FSU_seq/results/figures}
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
export TABLE_DIR FIG_DIR
Rscript $HOME/scrna_project/script/22_de_subcluster.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
# 上传汇总表、DEG 特异性表、细胞类型 DEG 归属表和 PNG；完整 DE 表留在 Hoffman
rclone copy  $TABLE_DIR/de_subcluster $GDRIVE_ROOT/results/de_subcluster --include "*.csv"
rclone check $TABLE_DIR/de_subcluster $GDRIVE_ROOT/results/de_subcluster --one-way --include "*.csv"
rclone copy  $FIG_DIR/de_subcluster $GDRIVE_ROOT/plots/de_subcluster --include "*.png"
rclone check $FIG_DIR/de_subcluster $GDRIVE_ROOT/plots/de_subcluster --one-way --include "*.png"
echo "表 → $GDRIVE_ROOT/results/de_subcluster；图 → $GDRIVE_ROOT/plots/de_subcluster"
