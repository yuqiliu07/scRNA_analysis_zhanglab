#!/bin/bash
#SBATCH --job-name=ic_pathways
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=8G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/ic_pathways.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/ic_pathways.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 25 步：全基因组内部对照（ic_candidates / new_by_ic）× GSEA leading edge；target_specific_pathways.csv 和 pathway_themes.png
# 需要第 21、23、24 步的输出；参数见 25_ic_pathways.R 文件头
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
. $HOME/scrna_project/script/de_version.sh   # DE_VERSION（可选）选择 DE 版本
ls ${ENR_DIR:-$SCRATCH/FSU_seq/work_dir/enrichment}/gsea_all.csv.gz >/dev/null   # 第 24 步必须已完成
Rscript $HOME/scrna_project/script/25_ic_pathways.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
# 只传候选基因、汇总、通路表和 PNG；全基因组 IC 表留在 Hoffman（work_dir/pathway_ic）
rclone copy  $TABLE_DIR/pathway_ic $GDRIVE_ROOT/results/pathway_ic$GD_SUFFIX --include "*.csv"
rclone check $TABLE_DIR/pathway_ic $GDRIVE_ROOT/results/pathway_ic$GD_SUFFIX --one-way --include "*.csv"
rclone copy  $FIG_DIR/pathway_ic $GDRIVE_ROOT/plots/pathway_ic$GD_SUFFIX --include "*.png"
rclone check $FIG_DIR/pathway_ic $GDRIVE_ROOT/plots/pathway_ic$GD_SUFFIX --one-way --include "*.png"
echo "表 → $GDRIVE_ROOT/results/pathway_ic$GD_SUFFIX；图 → $GDRIVE_ROOT/plots/pathway_ic$GD_SUFFIX"
