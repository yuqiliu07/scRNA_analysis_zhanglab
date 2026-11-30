#!/bin/bash
#SBATCH --job-name=subcluster
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --array=0-4
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=32G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/subcluster.%A_%a.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/subcluster.%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 19 步：五个 compartment 的亚群聚类，array 0-4 = CM EC Fib Mural Immune（各自独立运行）
# 只跑部分 compartment：sbatch --array=0,3 19_subcluster.sh；参数见 19_subcluster.R 文件头
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

COMPS=(CM EC Fib Mural Immune)
COMP=${COMPS[$SLURM_ARRAY_TASK_ID]}
TABLE_DIR=${TABLE_DIR:-$SCRATCH/FSU_seq/results/tables}
FIG_DIR=${FIG_DIR:-$SCRATCH/FSU_seq/results/figures}
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
export TABLE_DIR FIG_DIR COMPARTMENT=$COMP
Rscript $HOME/scrna_project/script/19_subcluster.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "[$COMP] 跳过上传"; exit 0; fi
# 只传 top40 marker 表、cluster 汇总和两张 PNG；rds、全部 marker 表和逐核表留在 Hoffman
T="--include ${COMP}_markers_top40.csv --include ${COMP}_cluster_summary.csv"
P="--include ${COMP}_umap.png --include ${COMP}_dotplot.png"
rclone copy  $TABLE_DIR/subcluster $GDRIVE_ROOT/results/subcluster $T
rclone check $TABLE_DIR/subcluster $GDRIVE_ROOT/results/subcluster --one-way $T
rclone copy  $FIG_DIR/subcluster   $GDRIVE_ROOT/plots/subcluster $P
rclone check $FIG_DIR/subcluster   $GDRIVE_ROOT/plots/subcluster --one-way $P
echo "[$COMP] 完成"
