#!/bin/bash
#SBATCH --job-name=presentation
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/presentation.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/presentation.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 26 步：presentation 用图表——DE 所用细胞核的 UMAP（by cluster / by sample）+ 每种细胞 DE tag 比例和 logFC 表
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

OUT_DIR=${OUT_DIR:-$SCRATCH/FSU_seq/results/presentation}
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
export OUT_DIR MODE=${MODE:-all}
Rscript $HOME/scrna_project/script/26_presentation.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
rclone copy  $OUT_DIR $GDRIVE_ROOT/presentation --include "*.{png,csv}"
rclone check $OUT_DIR $GDRIVE_ROOT/presentation --one-way --include "*.{png,csv}"
echo "→ $GDRIVE_ROOT/presentation"
