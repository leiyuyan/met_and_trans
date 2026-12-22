#!/usr/bin/env Rscript
# ============================================================================
# 代谢组 PCA 得分图 (含 QC 版)
# ----------------------------------------------------------------------------
# 与 pca_score.R 的唯一区别:
#   * 把 QC 样本 (QC-1~3) 也纳入 PCA, 作为第 5 组 (灰色) 一起画点 + 各自的
#     95% 椭圆, 便于直观评估分析重现性 (QC 聚得越紧 => 仪器越稳定);
#   * 其余预处理 (log2 + UV 标度/autoscale) 与绘图样式与 pca_score.R 完全一致。
# 建模约定:
#   * 读入必须 quote = "" (代谢物名含双引号, 默认读入会丢行 2978/4148)
#   * 原始峰面积, 不做归一化; log2(x + eps) + UV 标度 (autoscale = 中心化 + ÷sd,
#     即 prcomp(center=TRUE, scale.=TRUE); 对齐公司的 prcomp + UV scaling)
#   * PCA 用 base R 的 prcomp 实现; 轴上百分比 = 各主成分方差解释率
#   * 矩阵方向: 样本为行; 本版样本数 = 15 (12 生物 + 3 QC), 均参与建模
#   * 椭圆: 各组 (含 QC) 95% 数据椭圆
# 注意:
#   * QC 分组: 凡列名以 "QC" 开头的样本一律归入 "QC" 组 (兼容 QC-1/QC1 等命名)
#   * 面板字母 "a" 用 labs(tag=) (需 ggplot2 >= 3.5; 实测本环境支持)
# 运行: conda run -n R Rscript <本脚本路径>
# 输出: out/03_pca/pca_score_with_qc.png (300 dpi 位图)
#       out/03_pca/pca_score_with_qc.pdf (矢量图, 便于 AI/Inkscape 编辑)
# ============================================================================

ADD_TAG <- TRUE   # 是否在图上加面板字母 "a" (ggplot2 >= 3.5)

## ---------------- 0. 依赖 (仅 ggplot2; 缺则自动安装) ----------------
if (!requireNamespace("ggplot2", quietly = TRUE))
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
suppressPackageStartupMessages(library(ggplot2))

## ---------------- 1. 读入与过滤 (本版保留 QC 列) ----------------
base_dir <- "/vol1/cuipeng_group/yanleiyu/workspace/02cmh_trans_met/met/metab_corrected"
in_file  <- file.path(base_dir, "data", "metabolites_exp.xls")
out_dir  <- file.path(base_dir, "out", "03_pca")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat <- read.delim(in_file, header = TRUE, sep = "\t",
                  check.names = FALSE, quote = "")   # 关键: quote=""
all_cols <- setdiff(colnames(dat), c("ID", "name"))   # 保留 QC 列
stopifnot(length(all_cols) == 15)                      # 12 生物 + 3 QC

X <- as.matrix(dat[, all_cols]); rownames(X) <- dat$ID
storage.mode(X) <- "double"
X <- X[rowSums(is.na(X)) == 0, ]        # 剔除含 NA 行
X <- X[rowSums(X > 0) > 0, ]            # 剔除全零行
X <- X[apply(X, 1, sd) > 0, ]           # 剔除零方差行
cat(sprintf("保留代谢物 %d 个\n", nrow(X)))

eps <- min(X[X > 0]) / 2
L   <- log2(X + eps)

## ---------------- 2. 分组 (4 生物组 + QC 组) ----------------
is_qc   <- grepl("^QC", all_cols)                       # 凡 "QC" 开头列均为 QC
grp_raw <- ifelse(is_qc, "QC", sub("_rep[1-3]$", "", all_cols))
grp <- factor(grp_raw, levels = c("WT_0H", "WT_12H", "OE_0H", "OE_12H", "QC"))
stopifnot(!any(is.na(grp)))
print(table(grp))

## ---------------- 3. PCA (log2 + UV 标度 + prcomp, 含 QC) ----------------
pc <- prcomp(t(L), center = TRUE, scale. = TRUE)     # 样本为行; log2 数据, UV 标度
var_pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)          # 各主成分方差解释率
cat(sprintf("PC1 = %.1f%%, PC2 = %.1f%%\n", var_pct[1], var_pct[2]))
t1 <- pc$x[, 1]; t2 <- pc$x[, 2]

## ---------------- 4. 95% 数据椭圆 (含 QC) ----------------
ellipse95 <- function(pts, gname) {
  ctr <- colMeans(pts)
  S   <- cov(pts)                              # 2x2 协方差
  e   <- eigen(S, symmetric = TRUE)
  lam <- pmax(e$values, 0)                    # 防止数值负特征值
  k   <- qchisq(0.95, df = 2)                 # 5.991
  a   <- sqrt(k * lam[1]); b <- sqrt(k * lam[2])
  ang <- atan2(e$vectors[2, 1], e$vectors[1, 1])
  th  <- seq(0, 2 * pi, length.out = 200)
  x0  <- a * cos(th); y0 <- b * sin(th)
  data.frame(x = x0 * cos(ang) - y0 * sin(ang) + ctr[1],
             y = x0 * sin(ang) + y0 * cos(ang) + ctr[2],
             grp = gname)
}
df  <- data.frame(t1 = t1, t2 = t2, grp = grp)
ell <- do.call(rbind, lapply(levels(grp), function(g) {
  pts <- df[df$grp == g, c("t1", "t2")]
  if (nrow(pts) < 3) return(NULL)
  ellipse95(pts, g)
}))
stopifnot(!is.null(ell))

## ---------------- 5. 绘图 (QC 用灰色) ----------------
cols <- c(WT_0H = "#E64B35", WT_12H = "#4DBBD5",
          OE_0H = "#00A087", OE_12H = "#8458B3",
          QC    = "#7F7F7F")

p <- ggplot() +
  geom_path(data = ell, aes(x = x, y = y, colour = grp), linewidth = 1) +
  geom_point(data = df, aes(x = t1, y = t2, colour = grp),
             shape = 16, size = 2.8) +                 # 小圆点 (shape 16 颜色走 colour)
  scale_colour_manual(values = cols) +
  scale_x_continuous(labels = function(v) sprintf("%.2f", v)) +   # x轴坐标保留两位小数
  scale_y_continuous(labels = function(v) sprintf("%.2f", v)) +   # y轴坐标保留两位小数
  labs(x = sprintf("PC1 (%.0f%%)", var_pct[1]),
       y = sprintf("PC2 (%.0f%%)", var_pct[2])) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 1),
        legend.position = "top",
        legend.key = element_blank(),
        legend.title = element_blank())
if (ADD_TAG) p <- p + labs(tag = "a") +
  theme(plot.tag = element_text(size = 18, face = "bold"))

out_png <- file.path(out_dir, "pca_score_with_qc.png")
ggsave(out_png, p, width = 7.2, height = 6.5, dpi = 300)
out_pdf <- file.path(out_dir, "pca_score_with_qc.pdf")   # 矢量 PDF, 便于 AI/Inkscape 编辑
ggsave(out_pdf, p, width = 7.2, height = 6.5)
cat("完成! 图已保存: ", out_png, " 和 ", out_pdf, "\n", sep = "")