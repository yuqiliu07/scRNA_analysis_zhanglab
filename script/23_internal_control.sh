#!/bin/bash
#SBATCH --job-name=internal_control
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/internal_control.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/internal_control.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 23 步：CM / Endocardial robust DEG 的内部对照（logCPM 差值 limma）。需要第 21、22 步输出
# DE_VERSION（可选，见 de_version.sh）选择 DE 版本
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
. $HOME/scrna_project/script/de_version.sh
Rscript $HOME/scrna_project/script/23_internal_control.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
rclone copy  $TABLE_DIR/internal_control $GDRIVE_ROOT/results/internal_control$GD_SUFFIX --include "*.csv"
rclone check $TABLE_DIR/internal_control $GDRIVE_ROOT/results/internal_control$GD_SUFFIX --one-way --include "*.csv"
rclone copy  $FIG_DIR/internal_control $GDRIVE_ROOT/plots/internal_control$GD_SUFFIX --include "*.png"
rclone check $FIG_DIR/internal_control $GDRIVE_ROOT/plots/internal_control$GD_SUFFIX --one-way --include "*.png"
echo "表 → $GDRIVE_ROOT/results/internal_control$GD_SUFFIX；图 → $GDRIVE_ROOT/plots/internal_control$GD_SUFFIX"
