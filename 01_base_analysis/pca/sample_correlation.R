# =====================================================================
# 样品间 Spearman 相关性分析热图
# ---------------------------------------------------------------------
# 输入 : metab_corrected/data/metabolites_exp.xls
#        (更正分组后的丰度矩阵, 制表符分隔文本, .xls 后缀)
# 输出 : metab_corrected/out/01data_assess/sample_correlation.pdf / .png
# 运行 : conda activate R   然后  Rscript sample_correlation.R
#        (或 conda run -n R Rscript sample_correlation.R)
# 依赖 : pheatmap
# 样式 : 参考公司报告 BMK_1.3_correlation_analysis/All_cor.png
#        (组间白色间隔 + 分组色条 + 单元格相关系数 + 蓝低/红高色标)
# =====================================================================

# ---------- 路径参数 ----------
base_dir <- "/vol1/cuipeng_group/yanleiyu/workspace/02cmh_trans_met/met/metab_corrected"
in_file  <- file.path(base_dir, "data", "metabolites_exp.xls")
out_dir  <- file.path(base_dir, "out", "01data_assess")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_pdf  <- file.path(out_dir, "sample_correlation.pdf")
out_png  <- file.path(out_dir, "sample_correlation.png")

library(pheatmap)

# ---------- 读取数据 (制表符文本) ----------
dat <- read.delim(in_file, header = TRUE, sep = "\t", check.names = FALSE, quote = "")   # quote="": 代谢物名含双引号, 默认读入会丢行(2978/4148)

# ---------- 选择 12 个真实样本列 (排除 ID / name / QC) ----------
all_cols    <- colnames(dat)
qc_cols     <- grep("^QC", all_cols, value = TRUE)
meta_cols   <- c("ID", "name")
sample_cols <- setdiff(all_cols, c(meta_cols, qc_cols))
stopifnot(length(sample_cols) == 12)

# 从列名提取分组 (去掉 _repN 后缀)
grp_of <- function(x) sub("_rep[0-9]+$", "", x)

# 按分组排序: WT_0H -> WT_12H -> OE_0H -> OE_12H
group_order <- c("WT_0H", "WT_12H", "OE_0H", "OE_12H")
sample_cols <- sample_cols[order(match(grp_of(sample_cols), group_order),
                                 sample_cols)]
group <- grp_of(sample_cols)

mat <- as.matrix(dat[, sample_cols, drop = FALSE])
if (anyNA(mat)) {
  message("警告: 数据存在缺失值, 已按 0 处理 (共 ", sum(is.na(mat)), " 个)")
  mat[is.na(mat)] <- 0
}

# ---------- Spearman 相关系数矩阵 ----------
cor_mat <- cor(mat, method = "spearman")

# ---------- 组间白色间隔位置 (不聚类, 保持分组顺序) ----------
gaps <- which(group[-length(group)] != group[-1])

# ---------- 分组注释与颜色 ----------
annotation_col <- data.frame(group = group, row.names = sample_cols)
group_colors <- list(group = c(
  WT_0H  = "#E41A1C",
  WT_12H = "#377EB8",
  OE_0H  = "#4DAF4A",
  OE_12H = "#984EA3"
))

# ---------- 颜色标度: 蓝(低相关)->白->红(高相关), 按数据定标 ----------
off_diag <- cor_mat[lower.tri(cor_mat)]
brk      <- seq(min(off_diag), 1, length.out = 101)
col_fun  <- colorRampPalette(c("#4575B4", "#FFFFFF", "#D73027"))(length(brk) - 1)

# ---------- 绘图 ----------
plot_cor <- function() {
  pheatmap(cor_mat,
           display_numbers   = TRUE,
           number_format     = "%.3f",
           number_color      = "black",
           cluster_rows      = FALSE,
           cluster_cols      = FALSE,
           gaps_col          = gaps,
           gaps_row          = gaps,
           annotation_col    = annotation_col,
           annotation_colors = group_colors,
           color             = col_fun,
           breaks            = brk,
           border_color      = "white",
           fontsize          = 10,
           fontsize_number   = 7,
           fontsize_row      = 9,
           main              = "Sample Correlation (Spearman)")
}

pdf(out_pdf, width = 9, height = 8)
plot_cor()
dev.off()

png(out_png, width = 2000, height = 1800, res = 200)
plot_cor()
dev.off()

cat("已输出:\n  ", out_pdf, "\n  ", out_png, "\n")
cat("样本顺序:", paste(sample_cols, collapse = ", "), "\n")
cat("组内相关范围(参考): 对角线=1.000\n")
