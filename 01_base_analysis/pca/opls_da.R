#!/usr/bin/env Rscript
# ============================================================================
# 甘蓝型油菜盐胁迫非靶代谢组: OPLS-DA + 差异代谢物分析 (重写版 v2)
# ----------------------------------------------------------------------------
# 借鉴参考脚本, 并修复以下 6 个问题:
#  [1] t 检验: 明确使用 Welch t 检验 (t.test(..., var.equal = FALSE)),
#      且在 log2 转换后的丰度上进行 (稳定方差, 代谢组常规做法)
#  [2] 缺失值处理: 剔除 12 个样本列中含 NA 的代谢物行 (当前数据为 0 行,
#      属防御性处理; 同时剔除全零行与跨样本零方差行)
#  [3] FC / log2FC 零值: 均值加伪计数 eps (= 全矩阵最小正值 / 2),
#      避免 log2(0) = -Inf 或除零
#  [4] 交叉验证与样本量匹配: ropls 要求 crossvalI < 样本数 (实测默认 7 在
#      n=6 时直接报错 "'crossvalI' must be less than the row number of 'x'");
#      此处动态取 crossvalI = min(5, n-1), 本数据 n=6 -> 5
#      (参考脚本的 5 恰好合法, 但必须显式设置且小于样本数)
#  [5] VIP 与变量对应: getVipVn() 返回"带代谢物 ID 名字"的向量 (已实测验证),
#      一律按名字对齐 vip[ids] 而非按位置, 并用 setequal 校验
#  [6] 多重检验校正: 每个组间比较 (约 4148 个代谢物) 独立做 BH 校正,
#      输出 p_adj_BH 列; 差异判定使用 p_adj_BH < 0.05
#
# 另两个本数据特有的重要修正 (均为实测发现):
#  * 读入: 代谢物名称含 107 个双引号 (化学命名, 如 5"'-O-feruloyl),
#    read.delim 默认 quote='"' 会把引号内跨行内容合并, 只能读出 2978/4148 行!
#    必须 quote = "" (已验证: 4148 行, 0 NA)。参考脚本用 read_excel() 读
#    制表符文本文件也不合适 (readxl 面向二进制 Excel)。
#  * 置换检验: 3v3 设计两两置换只有 C(6,3)=20 种分组 (去重后 10 种本质不同),
#    故采用穷举置换得到精确 p 值; 注意最小可达 p = 0.10 (观测组 + 其标签互换
#    各计一次), 这是 3v3 设计的数学极限, 随机置换 200 次不会更好。
#
# 数据与建模约定:
#  * 输入: 公司原始峰面积, 不做归一化 (非靶 LC-MS 公司建议);
#  * 建模: log2(x + eps) 转换 + Pareto 标度 (scaleC = "pareto");
#  * OPLS-DA: predI = 1, orthoI = 1 (两类比较的标准设置);
#  * 矩阵方向: 样本为行 (已实测验证 ropls 的方向约定);
#  * FC 方向: 比较记为 "B_vs_A", FC = mean(B)/mean(A);
#    log2FC > 0 => 在 B 组上调 (Up); log2FC < 0 => 在 A 组上调 (Down);
#  * 差异代谢物判定: p_adj_BH < 0.05 且 VIP > 1 且 |log2FC| >= 1。
#
# 运行: conda run -n R Rscript <本脚本路径>
# 输出 (out/02_opls_da/):
#   opls_da_all_comparisons.xls   全部 6 个比较的汇总结果表 (制表符文本)
#   opls_da_model_summary.xls     各比较模型质量 (R2X/R2Y/Q2/置换p/差异数)
#   <B>_vs_<A>_score.png          得分图 (预测 t[1] vs 正交 to[1])
#   <B>_vs_<A>_vip_top50.png      VIP 前 50 条形图 (按 Up/Down/NoDiff 着色)
#   <B>_vs_<A>_permutation.png    穷举置换检验图
# ============================================================================

## ---------------- 0. 依赖 (缺则自动安装) ----------------
if (!requireNamespace("ropls", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("ropls", ask = FALSE, update = FALSE)
}
if (!requireNamespace("ggplot2", quietly = TRUE))
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({ library(ropls); library(ggplot2) })

## ---------------- 1. 路径与读入 ----------------
base_dir <- "/vol1/cuipeng_group/yanleiyu/workspace/02cmh_trans_met/met/metab_corrected"
in_file  <- file.path(base_dir, "data", "metabolites_exp.xls")
out_dir  <- file.path(base_dir, "out", "02_opls_da")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat <- read.delim(in_file, header = TRUE, sep = "\t",
                  check.names = FALSE, quote = "")   # 关键: quote="", 见文件头说明
cat(sprintf("读入 %d 行 x %d 列\n", nrow(dat), ncol(dat)))

qc_cols  <- grep("^QC", colnames(dat), value = TRUE)          # QC 样本不参与分析
all_cols <- setdiff(colnames(dat), c("ID", "name", qc_cols))
stopifnot(length(all_cols) == 12)

X <- as.matrix(dat[, all_cols]); rownames(X) <- dat$ID
storage.mode(X) <- "double"

## ---------------- 2. [2] 缺失值/无效行过滤 ----------------
n_total   <- nrow(X)
na_rows   <- sum(rowSums(is.na(X)) > 0)
X <- X[rowSums(is.na(X)) == 0, ]
zero_rows <- sum(rowSums(X > 0) == 0)
X <- X[rowSums(X > 0) > 0, ]
zv_rows   <- sum(apply(X, 1, sd) == 0)
X <- X[apply(X, 1, sd) > 0, ]
ids    <- rownames(X)
name_v <- dat$name[match(ids, dat$ID)]
cat(sprintf("[QC过滤] 读入 %d; 剔除 含NA %d / 全零 %d / 零方差 %d; 保留 %d\n",
            n_total, na_rows, zero_rows, zv_rows, length(ids)))

## ---------------- 3. [3] 伪计数与 log2 转换 ----------------
eps <- min(X[X > 0]) / 2
L   <- log2(X + eps)          # 用于 t 检验与 OPLS-DA 建模
cat(sprintf("伪计数 eps = %.6g\n", eps))

## ---------------- 4. 分组与 6 个两两比较 ----------------
group_samples <- list(
  WT_0H  = paste0("WT_0H_rep",  1:3),
  WT_12H = paste0("WT_12H_rep", 1:3),
  OE_0H  = paste0("OE_0H_rep",  1:3),
  OE_12H = paste0("OE_12H_rep", 1:3)
)
for (g in names(group_samples)) stopifnot(all(group_samples[[g]] %in% all_cols))

# 每个比较: first -> second; 标签 = "second_vs_first"; FC = mean(second)/mean(first)
cmp_pairs <- list(
  c("WT_0H",  "WT_12H"),
  c("OE_0H",  "OE_12H"),
  c("WT_0H",  "OE_0H"),
  c("WT_12H", "OE_12H"),
  c("WT_0H",  "OE_12H"),
  c("WT_12H", "OE_0H")
)

write_xls <- function(tab, path) {   # 制表符文本 .xls, UTF-8
  con <- file(path, open = "wt", encoding = "UTF-8")
  write.table(tab, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
}

all_res <- list(); model_sum <- list()

for (cp in cmp_pairs) {
  gA <- cp[1]; gB <- cp[2]
  label <- paste0(gB, "_vs_", gA)
  cat("\n==== ", label, " ====\n", sep = "")

  idxA <- match(group_samples[[gA]], colnames(X))
  idxB <- match(group_samples[[gB]], colnames(X))
  nA <- length(idxA); nB <- length(idxB)
  colsAB <- c(group_samples[[gA]], group_samples[[gB]])

  ## ---- [1] Welch t 检验 (log2 值) + [6] BH 校正 + [3] FC ----
  LA <- L[, idxA]; LB <- L[, idxB]
  tstat <- numeric(nrow(LA)); pval <- numeric(nrow(LA))
  for (i in seq_len(nrow(LA))) {
    tt <- tryCatch(t.test(LA[i, ], LB[i, ], var.equal = FALSE), error = function(e) NULL)
    if (is.null(tt)) { tstat[i] <- NA_real_; pval[i] <- NA_real_ }
    else { tstat[i] <- unname(tt$statistic); pval[i] <- tt$p.value }
  }
  padj <- p.adjust(pval, method = "BH")                        # [6]
  meanA <- rowMeans(X[, idxA]); meanB <- rowMeans(X[, idxB])   # 原始尺度均值
  FC    <- (meanB + eps) / (meanA + eps)                       # [3] 零值守卫
  log2FC <- log2(FC)

  ## ---- [4] OPLS-DA (样本为行; crossvalI < 样本数) ----
  Xsub <- t(L[, colsAB]); colnames(Xsub) <- ids
  ysub <- factor(c(rep(gA, nA), rep(gB, nB)), levels = c(gA, gB))
  cvI  <- min(5, nA + nB - 1)                                  # [4]
  m <- opls(Xsub, ysub, predI = 1, orthoI = 1, scaleC = "pareto",
            crossvalI = cvI, permI = 0, info.txtC = "none", fig.pdfC = "none")
  sm  <- getSummaryDF(m)
  R2X <- as.numeric(sm[1, "R2X(cum)"]); R2Y <- as.numeric(sm[1, "R2Y(cum)"])
  Q2  <- as.numeric(sm[1, "Q2(cum)"])

  ## ---- [5] VIP 按名字对齐 ----
  vip <- getVipVn(m)
  stopifnot(setequal(names(vip), ids))
  vip_al <- vip[ids]

  ## ---- 穷举置换检验 (3v3 只有 C(6,3)=20 种分组, 精确 p) ----
  nTot <- nA + nB
  perms  <- combn(nTot, nA, simplify = FALSE)
  permQ2 <- vapply(perms, function(idx) {
    yy <- factor(ifelse(seq_len(nTot) %in% idx, gA, gB), levels = c(gA, gB))
    mm <- opls(Xsub, yy, predI = 1, orthoI = 1, scaleC = "pareto",
               crossvalI = cvI, permI = 0, info.txtC = "none", fig.pdfC = "none")
    as.numeric(getSummaryDF(mm)[1, "Q2(cum)"])
  }, numeric(1))
  p_perm <- sum(permQ2 >= Q2) / length(permQ2)

  ## ---- 差异判定 ----
  reg <- ifelse(!is.na(padj) & padj < 0.05 & vip_al > 1 & abs(log2FC) >= 1,
                ifelse(log2FC > 0, "Up", "Down"), "NoDiff")    # Up = 在 B 组更高

  all_res[[label]] <- data.frame(
    Comparison = label, ID = ids, name = name_v,
    mean_A = meanA, mean_B = meanB,          # 原始峰面积均值 (A=first, B=second)
    FC = FC, log2FC = log2FC,
    t_stat = tstat, p_value = pval, p_adj_BH = padj,
    VIP = vip_al, Regulation = reg)
  model_sum[[label]] <- data.frame(
    Comparison = label, Group_A = gA, Group_B = gB, n_A = nA, n_B = nB,
    R2X = R2X, R2Y = R2Y, Q2 = Q2, perm_p = p_perm,
    n_permutations = length(permQ2),
    n_Up = sum(reg == "Up"), n_Down = sum(reg == "Down"))
  cat(sprintf("  R2X=%.3f R2Y=%.3f Q2=%.3f perm_p=%.3f | Up=%d Down=%d\n",
              R2X, R2Y, Q2, p_perm, sum(reg == "Up"), sum(reg == "Down")))

  ## ---- 图 1: 得分图 (预测 t[1] vs 正交 to[1]) ----
  sc <- getScoreMN(m); stopifnot(ncol(sc) >= 2)
  sdata <- data.frame(t1 = sc[, 1], to1 = sc[, 2], group = ysub)
  p_score <- ggplot(sdata, aes(x = t1, y = to1, colour = group)) +
    geom_point(size = 4) +
    labs(title = paste0("OPLS-DA score plot: ", label),
         subtitle = sprintf("R2X=%.3f  R2Y=%.3f  Q2=%.3f  perm p=%.3f",
                            R2X, R2Y, Q2, p_perm),
         x = "Predictive t[1]", y = "Orthogonal to[1]", colour = "Group") +
    theme_minimal(base_size = 13)
  ggsave(file.path(out_dir, paste0(label, "_score.png")),
         p_score, width = 7, height = 5.5, dpi = 300)

  ## ---- 图 2: VIP 前 50 ----
  ord50 <- order(vip_al, decreasing = TRUE)[1:50]
  vdat <- data.frame(VIP = vip_al[ord50], ID = ids[ord50], Reg = reg[ord50])
  vdat$ID <- factor(vdat$ID, levels = rev(vdat$ID))
  p_vip <- ggplot(vdat, aes(x = ID, y = VIP, fill = Reg)) +
    geom_col(width = 0.7) + coord_flip() +
    scale_fill_manual(values = c("Up" = "#E64B35", "Down" = "#4DBBD5",
                                 "NoDiff" = "grey75")) +
    labs(title = paste0("Top 50 VIP: ", label), x = NULL, y = "VIP") +
    theme_minimal(base_size = 12)
  ggsave(file.path(out_dir, paste0(label, "_vip_top50.png")),
         p_vip, width = 8, height = 10, dpi = 300)

  ## ---- 图 3: 置换检验图 ----
  p_pp <- ggplot(data.frame(q = permQ2), aes(x = q)) +
    geom_histogram(bins = 12, fill = "grey65", colour = "black", alpha = 0.9) +
    geom_vline(xintercept = Q2, colour = "#E64B35", size = 1) +
    labs(title = paste0("Permutation test: ", label, "  (p = ", signif(p_perm, 3), ")"),
         subtitle = paste(length(permQ2), "exhaustive permutations; red line = observed Q2"),
         x = "Q2 (permuted models)", y = "Count") +
    theme_minimal(base_size = 13)
  ggsave(file.path(out_dir, paste0(label, "_permutation.png")),
         p_pp, width = 7, height = 5.5, dpi = 300)
}

## ---------------- 5. 汇总输出 ----------------
full <- do.call(rbind, all_res)
msum <- do.call(rbind, model_sum)
write_xls(full, file.path(out_dir, "opls_da_all_comparisons.xls"))
write_xls(msum, file.path(out_dir, "opls_da_model_summary.xls"))

cat("\n================ 模型汇总 ================\n")
print(msum, row.names = FALSE)
cat("\n完成! 输出目录: ", out_dir, "\n", sep = "")