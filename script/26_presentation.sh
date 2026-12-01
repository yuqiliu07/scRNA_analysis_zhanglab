#!/bin/bash
#SBATCH --job-name=presentation
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=48G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/presentation.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/presentation.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 26 步：presentation 用图表——refine 后最终细胞核重新计算的 UMAP（by cluster / by sample / by subcluster）+ 每种细胞 DE tag 比例和 logFC 表
# MODE=table / umap / subumap / all（默认 all）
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
# 旧版 UMAP（DE 细胞核、第 17 步嵌入）已由 umap_by_*.png 取代
rm -f $OUT_DIR/umap_DE_nuclei_*.png
rclone delete $GDRIVE_ROOT/presentation --include "umap_DE_nuclei_*.png" || true
rclone copy  $OUT_DIR $GDRIVE_ROOT/presentation --include "*.{png,csv}"
rclone check $OUT_DIR $GDRIVE_ROOT/presentation --one-way --include "*.{png,csv}"
echo "→ $GDRIVE_ROOT/presentation"
