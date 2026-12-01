# 被第 22–25 步的 .sh source。DE_VERSION 为空 = 原始版本（第 21 步，FDR < 0.05），路径不变。
# DE_VERSION=fdr0.1_lfc0.25：输入为第 21b 步结果，所有输出写到带版本后缀的独立目录，不覆盖原始版本：
#   work_dir/fdr0.1_lfc0.25/{de_subcluster,enrichment,pathway_ic}
#   results/tables_fdr0.1_lfc0.25/<step>、results/figures_fdr0.1_lfc0.25/<step>
#   Drive：results/<step>_fdr0.1_lfc0.25、plots/<step>_fdr0.1_lfc0.25
DE_VERSION=${DE_VERSION:-}
GD_SUFFIX=""
TABLE_DIR=${TABLE_DIR:-$SCRATCH/FSU_seq/results/tables}
FIG_DIR=${FIG_DIR:-$SCRATCH/FSU_seq/results/figures}
if [ -n "$DE_VERSION" ]; then
  case "$DE_VERSION" in
    fdr0.1_lfc0.25) export FDR_CUT=0.1 LFC_CUT=0.25 DEG_REQUIRE_LFC=1 ;;
    *) echo "未知的 DE_VERSION: $DE_VERSION" >&2; exit 1 ;;
  esac
  export DE21_DIR=$SCRATCH/FSU_seq/work_dir/de_celltype_$DE_VERSION
  test -f $DE21_DIR/de_all_celltypes.csv.gz || { echo "缺少 $DE21_DIR（先跑 21b）" >&2; exit 1; }
  export WORK_DIR=$SCRATCH/FSU_seq/work_dir/$DE_VERSION
  export DE_DIR=$WORK_DIR/de_subcluster ENR_DIR=$WORK_DIR/enrichment
  TABLE_DIR=$SCRATCH/FSU_seq/results/tables_$DE_VERSION
  FIG_DIR=$SCRATCH/FSU_seq/results/figures_$DE_VERSION
  GD_SUFFIX=_$DE_VERSION
  mkdir -p $WORK_DIR
fi
export TABLE_DIR FIG_DIR
echo "DE_VERSION=${DE_VERSION:-原始} TABLE_DIR=$TABLE_DIR FIG_DIR=$FIG_DIR"
