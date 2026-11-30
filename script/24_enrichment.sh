#!/bin/bash
#SBATCH --job-name=enrichment
#SBATCH --account=pi_hzh
#SBATCH --partition=campus
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=8G
#SBATCH --output=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/enrichment.%j.out
#SBATCH --error=/u/scratch/y/yuqi/FSU_seq/work_dir/logs/enrichment.%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=yuqiliu07@g.ucla.edu

# 第 24 步：每种细胞类型 DE 结果的 GSEA（fgsea）和 ORA（超几何 + BH）
# 基因集：reference/genesets/mm_*.gmt（由 24a_make_gmt.R 在登录节点生成）；参数见 24_enrichment.R 文件头
set -euo pipefail
. /u/local/Modules/default/init/modules.sh
module purge
module load R/4.6.1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

TABLE_DIR=${TABLE_DIR:-$SCRATCH/FSU_seq/results/tables}
FIG_DIR=${FIG_DIR:-$SCRATCH/FSU_seq/results/figures}
GDRIVE_ROOT=${GDRIVE_ROOT:-gdrive:FSU_seq_results}
export TABLE_DIR FIG_DIR
ls $SCRATCH/FSU_seq/reference/genesets/mm_*.gmt >/dev/null   # GMT 必须已存在
Rscript $HOME/scrna_project/script/24_enrichment.R

if [ "$GDRIVE_ROOT" = "none" ]; then echo "跳过上传"; exit 0; fi
# 只传显著结果表、汇总和 PNG；全部检验结果、GMT 留在 Hoffman
rclone copy  $TABLE_DIR/enrichment $GDRIVE_ROOT/results/enrichment --include "*.csv"
rclone check $TABLE_DIR/enrichment $GDRIVE_ROOT/results/enrichment --one-way --include "*.csv"
rclone copy  $FIG_DIR/enrichment $GDRIVE_ROOT/plots/enrichment --include "*.png"
rclone check $FIG_DIR/enrichment $GDRIVE_ROOT/plots/enrichment --one-way --include "*.png"
echo "表 → $GDRIVE_ROOT/results/enrichment；图 → $GDRIVE_ROOT/plots/enrichment"
