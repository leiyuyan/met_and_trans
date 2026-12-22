#!/usr/bin/env Rscript
# ============================================================================
# 多分类 OPLS-DA 得分图 (仿参考图样式: 多组 + 95% 椭圆 + 顶部图例 + 面板字母)
# ----------------------------------------------------------------------------
# 参考图: Orthogonal Partial Least Squares-Discriminant Analysis (OPLS-DA)
#         of the metabolome (6 组版)。本数据为 4 组 x 3 重复 = 12 样本:
#         WT_0H / WT_12H / OE_0H / OE_12H。
# 建模约定 (与 opls_da.R 一致):
#   * 读入必须 quote = "" (代谢物名含 107 个双引号, 默认读入只出 2978/4148 行)
#   * 原始峰面积, 不做归一化; log2(x + eps) + Pareto 标度 (scaleC="pareto")
#   * 样本为行 (ropls 方向约定, 已实测验证)
#   * 多分类 OPLS-DA: predI = 2 (取前 2 个预测成分作二维图; 4 类完整需 3 维,
#     与参考图只展示 2 个成分同理), orthoI = 1
#   * crossvalI 用 ropls 默认 7 (n = 12 < 7 合法; 本图不做置换检验, permI=0)
# 椭圆: 各组 95% 数据椭圆 (对组内 3 点求协方差, 特征分解,
#       半轴 = sqrt(qchisq(0.95, 2) * lambda), 同 ellipse 包默认惯例)
# 轴上百分比: 自洽手算 R2X_k = var(t_k)/Pareto 标度后 X 总方差 (实测
#       getPcaVarVn() 对多分类 PLS-DA 模型返回空, 故手算; 该比值对
#       统一标度常数差异稳健)
# 注意:
#   * ropls 的 opls() 对因子 y 只支持二分类; 多分类须传虚拟矩阵; 且实测
#     多分类下 orthoI=1 报 "OPLS regression only available for a single 'y'
#     response", 故自动回退 orthoI=0 (纯 PLS-DA) —— 这是 ropls 多分类的唯一方式
#   * 面板字母 "a" 用 labs(tag=) (需 ggplot2 >= 3.5; 实测本环境支持)
# 运行: conda run -n R Rscript <本脚本路径>
# 输出: out/02_opls_da/opls_da_multi_group_score.png (300 dpi 位图)
#       out/02_opls_da/opls_da_multi_group_score.pdf (矢量图, 便于 AI/Inkscape 编辑)
# ============================================================================

ADD_TAG <- TRUE   # 是否在图上加面板字母 "a" (ggplot2 >= 3.5)

## ---------------- 0. 依赖 (缺则自动安装) ----------------
if (!requireNamespace("ropls", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("ropls", ask = FALSE, update = FALSE)
}
if (!requireNamespace("ggplot2", quietly = TRUE))
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({ library(ropls); library(ggplot2) })

## ---------------- 1. 读入与过滤 (与 opls_da.R 一致) ----------------
base_dir <- "/vol1/cuipeng_group/yanleiyu/workspace/02cmh_trans_met/met/metab_corrected"
in_file  <- file.path(base_dir, "data", "metabolites_exp.xls")
out_dir  <- file.path(base_dir, "out", "02_opls_da")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat <- read.delim(in_file, header = TRUE, sep = "\t",
                  check.names = FALSE, quote = "")   # 关键: quote=""
qc_cols  <- grep("^QC", colnames(dat), value = TRUE)          # QC 不参与分析
all_cols <- setdiff(colnames(dat), c("ID", "name", qc_cols))
stopifnot(length(all_cols) == 12)

X <- as.matrix(dat[, all_cols]); rownames(X) <- dat$ID
storage.mode(X) <- "double"
X <- X[rowSums(is.na(X)) == 0, ]        # 剔除含 NA 行
X <- X[rowSums(X > 0) > 0, ]            # 剔除全零行
X <- X[apply(X, 1, sd) > 0, ]           # 剔除零方差行
cat(sprintf("保留代谢物 %d 个\n", nrow(X)))

eps <- min(X[X > 0]) / 2
L   <- log2(X + eps)

## ---------------- 2. 分组 (按列名解析, 不依赖列顺序) ----------------
grp <- factor(sub("_rep[1-3]$", "", all_cols),
              levels = c("WT_0H", "WT_12H", "OE_0H", "OE_12H"))
stopifnot(length(grp) == 12, !any(is.na(grp)))
print(table(grp))

## ---------------- 3. 多分类 PLS-DA/OPLS-DA (样本为行) ----------------
# 实测: ropls 的 opls() 对因子 y 只支持二分类 (报错 "OPLS-DA only available for
# binary classification (use PLS-DA for multiple classes)"); 多分类须传虚拟矩阵。
Xs <- t(L); colnames(Xs) <- rownames(L)
Y  <- model.matrix(~ 0 + grp); colnames(Y) <- levels(grp)
m <- tryCatch(
  opls(Xs, Y, predI = 2, orthoI = 1, scaleC = "pareto",
       permI = 0, info.txtC = "none", fig.pdfC = "none"),
  error = function(e) {
    cat("opls(orthoI=1) 报错, 回退 orthoI=0 (纯 PLS-DA):", conditionMessage(e), "\n")
    opls(Xs, Y, predI = 2, orthoI = 0, scaleC = "pareto",
         permI = 0, info.txtC = "none", fig.pdfC = "none")
  })

sc <- getScoreMN(m)
stopifnot(ncol(sc) >= 2)
t1 <- sc[, 1]; t2 <- sc[, 2]

## ---------------- 4. 逐成分解释度 (坐标轴括号里的百分比) ----------------
# 实测: getPcaVarVn() 对多分类 PLS-DA (虚拟矩阵 y) 模型返回空, 故改为自洽手算:
#       R2X_k = var(t_k) / Pareto 标度后 X 的总方差。
# 注: 该比值对"统一的标度常数差异"(如 ropls 的 sd 分母约定不同)不变, 结果稳健。
Xc <- sweep(L, 1, rowMeans(L), "-")                  # 按代谢物中心化 (跨样本)
Xp <- sweep(Xc, 1, sqrt(apply(L, 1, sd)), "/")      # Pareto 标度 (与模型约定一致)
TV <- sum(apply(Xp, 1, var))                        # 标度后 X 总方差
pv <- apply(sc[, 1:2], 2, var) / TV                 # 逐预测成分 R2X
if (any(!is.finite(pv)) || any(pv > 1)) {
  cum <- as.numeric(getSummaryDF(m)[1, "R2X(cum)"]) # 极端情况退回: 累计 R2X
  pv <- c(cum, NA)
  cat("警告: 逐成分 R2X 计算异常, 坐标轴改用累计 R2X 标注\n")
}
pct1 <- round(100 * pv[1]); pct2 <- round(100 * pv[2])
cat(sprintf("Component1 = %d%%, Component2 = %d%%\n", pct1, pct2))

## ---------------- 5. 95% 数据椭圆 ----------------
ellipse95 <- function(pts, gname) {
  ctr <- colMeans(pts)
  S   <- cov(pts)                              # 2x2 协方差 (n=3)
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

## ---------------- 6. 绘图 (仿参考图: 方块点 + 彩色椭圆 + 顶部图例) ----------------
cols <- c(WT_0H = "#E64B35", WT_12H = "#4DBBD5",
          OE_0H = "#00A087", OE_12H = "#8458B3")

p <- ggplot() +
  geom_path(data = ell, aes(x = x, y = y, colour = grp), linewidth = 1) +
  geom_point(data = df, aes(x = t1, y = t2, colour = grp),
             shape = 16, size = 2.8) +                 # 小圆点 (实心圆; 注意 shape 16 的颜色走 colour 而非 fill)
  scale_colour_manual(values = cols) +               # 组颜色映射到样本圆点 (shape 16 用 colour; 图例同步为彩色圆点)
  labs(x = sprintf("Component1 (%d%%)", pct1),
       y = sprintf("Component2 (%d%%)", pct2)) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 1),
        legend.position = "top",
        legend.key = element_blank(),
        legend.title = element_blank())
if (ADD_TAG) p <- p + labs(tag = "a") +
  theme(plot.tag = element_text(size = 18, face = "bold"))

out_png <- file.path(out_dir, "opls_da_multi_group_score.png")
ggsave(out_png, p, width = 7.2, height = 6.5, dpi = 300)
out_pdf <- file.path(out_dir, "opls_da_multi_group_score.pdf")   # 矢量 PDF, 便于 AI/Inkscape 编辑
ggsave(out_pdf, p, width = 7.2, height = 6.5)
cat("完成! 图已保存: ", out_png, " 和 ", out_pdf, "\n", sep = "")