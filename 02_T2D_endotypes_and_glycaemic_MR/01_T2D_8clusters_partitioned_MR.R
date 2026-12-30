library(data.table)

p0_dir  <- path.expand("~/slsdsc_work/p0_results")
sum_dir <- path.expand("~/slsdsc_work/sumstats")
iv_file <- file.path(p0_dir, "Suzuki2024_T2D_8Clusters_EUR_IVs.tsv")

ivs_raw <- fread(iv_file)
ivs_raw[, `:=`(
  Chr          = as.integer(Chr),
  Pos_b37      = as.integer(Pos_b37),
  EUR_Beta_T2D = as.numeric(EUR_Beta_T2D),
  EUR_SE_T2D   = as.numeric(EUR_SE_T2D),
  EUR_EAF      = as.numeric(EUR_EAF),
  EUR_Z_T2D    = as.numeric(EUR_Z_T2D)
)]

# 过滤欧洲人群 GWS (P < 5e-8) 且无回文歧义位点
is_palin <- function(a1, a2) {
  (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") |
  (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
}

ivs_gws <- ivs_raw[is.finite(EUR_Z_T2D) & abs(EUR_Z_T2D) > 5.45131 &
                   !is_palin(Risk_Allele, Other_Allele) &
                   is.finite(EUR_EAF) & EUR_EAF > 0.01 & EUR_EAF < 0.99]

# 同簇内严格去重：每个 Locus 仅保留最强信号，且同染色体相邻信号间距 >= 1 Mb
prune_cluster_ivs <- function(dt) {
  d <- copy(dt)[order(-abs(EUR_Z_T2D))]
  d <- d[!duplicated(Locus)]
  keep <- rep(FALSE, nrow(d))
  for (i in seq_len(nrow(d))) {
    if (i == 1L) {
      keep[i] <- TRUE
    } else {
      prev <- d[keep]
      clash <- any(prev$Chr == d$Chr[i] & abs(prev$Pos_b37 - d$Pos_b37[i]) < 1000000L)
      if (!clash) keep[i] <- TRUE
    }
  }
  d[keep]
}

ivs_indep <- ivs_gws[, prune_cluster_ivs(.SD), by = Cluster]
message("Independent EUR-GWS IVs per T2D cluster (plus All_T2D pooled):")
print(ivs_indep[, .N, by = Cluster][order(-N)])

# 6 个结局 GWAS (直接读取现有 .sumstats.gz + 精确已知 Neff 还原 log-OR 尺度)
outcomes <- list(
  list(name = "AAA_Disc",    arm = "Discovery",   trait = "AAA", file = "AAA_AAAgen.sumstats.gz",  neff = 151416.1),
  list(name = "CAD_Disc",    arm = "Discovery",   trait = "CAD", file = "CAD_Aragam.sumstats.gz",  neff = 613021.1),
  list(name = "AAA_MVP",     arm = "MVP_Sens",    trait = "AAA", file = "AAA_MVP.sumstats.gz",     neff =  62762.4),
  list(name = "CAD_MVP",     arm = "MVP_Sens",    trait = "CAD", file = "CAD_MVP.sumstats.gz",     neff = 351561.1),
  list(name = "AAA_FinnGen", arm = "FinnGen_0Ov", trait = "AAA", file = "AAA_FinnGen.sumstats.gz", neff =  18351.3),
  list(name = "CAD_FinnGen", arm = "FinnGen_0Ov", trait = "CAD", file = "CAD_FinnGen.sumstats.gz", neff = 229488.0)
)

comp_base <- function(x) chartr("ACGT", "TGCA", x)

# 乘性随机效应 IVW + Cochran Q + Weighted Median + MR-Egger
run_mr_core <- function(bx, sex, by, sey) {
  n <- length(bx)
  if (n < 1L) return(data.table(n_ivs = 0L, ivw_beta = NA_real_, ivw_se = NA_real_, ivw_p = NA_real_,
                                ivw_or = NA_real_, or_lo = NA_real_, or_hi = NA_real_,
                                Q = NA_real_, Q_p = NA_real_, wm_beta = NA_real_, wm_p = NA_real_,
                                egger_int_p = NA_real_))
  if (n == 1L) {
    b <- by / bx
    se <- abs(sey / bx)
    p <- 2 * pnorm(-abs(b / se))
    return(data.table(n_ivs = 1L, ivw_beta = b, ivw_se = se, ivw_p = p,
                      ivw_or = exp(b), or_lo = exp(b - 1.96 * se), or_hi = exp(b + 1.96 * se),
                      Q = NA_real_, Q_p = NA_real_, wm_beta = NA_real_, wm_p = NA_real_,
                      egger_int_p = NA_real_))
  }
  w   <- 1 / (sey^2)
  b   <- sum(w * bx * by) / sum(w * bx^2)
  se_fe <- sqrt(1 / sum(w * bx^2))
  Q   <- sum(w * (by - b * bx)^2)
  Qp  <- pchisq(Q, df = n - 1L, lower.tail = FALSE)
  phi <- max(1, Q / (n - 1L))
  se_re <- se_fe * sqrt(phi)
  p_re  <- 2 * pnorm(-abs(b / se_re))

  # Weighted Median (via bootstrap SE if n >= 3)
  wm_b <- NA_real_; wm_p <- NA_real_; egg_int_p <- NA_real_
  if (n >= 3L) {
    ratios <- by / bx
    w_iv   <- (bx^2) / (sey^2)
    w_norm <- w_iv / sum(w_iv)
    ord    <- order(ratios)
    r_s    <- ratios[ord]; w_s <- w_norm[ord]
    cum_w  <- cumsum(w_s) - 0.5 * w_s
    wm_b   <- approx(cum_w, r_s, xout = 0.5, rule = 2)$y
    set.seed(2026)
    wm_boot <- replicate(1000, {
      r_b <- rnorm(n, by, sey) / rnorm(n, bx, sex)
      o_b <- order(r_b)
      cw  <- cumsum(w_norm[o_b]) - 0.5 * w_norm[o_b]
      approx(cw, r_b[o_b], xout = 0.5, rule = 2)$y
    })
    wm_se <- sd(wm_boot, na.rm = TRUE)
    wm_p  <- 2 * pnorm(-abs(wm_b / wm_se))

    fit_e <- lm(by ~ bx, weights = w)
    s_e   <- summary(fit_e)
    phi_e <- max(1, s_e$sigma^2)
    int_se <- s_e$coefficients[1, 2] * sqrt(phi_e) / s_e$sigma
    egg_int_p <- 2 * pnorm(-abs(s_e$coefficients[1, 1] / int_se))
  }

  data.table(
    n_ivs = n, ivw_beta = b, ivw_se = se_re, ivw_p = p_re,
    ivw_or = exp(b), or_lo = exp(b - 1.96 * se_re), or_hi = exp(b + 1.96 * se_re),
    Q = Q, Q_p = Qp, wm_beta = wm_b, wm_p = wm_p, egger_int_p = egg_int_p
  )
}

res_list <- list()
for (oc in outcomes) {
  odt <- fread(file.path(sum_dir, oc$file), select = c("SNP", "A1", "A2", "Z"))
  m <- merge(ivs_indep, odt, by.x = "Index_SNV", by.y = "SNP")
  m[, sign := fifelse(
    (Risk_Allele == A1 & Other_Allele == A2) | (comp_base(Risk_Allele) == A1 & comp_base(Other_Allele) == A2),  1,
    fifelse((Risk_Allele == A2 & Other_Allele == A1) | (comp_base(Risk_Allele) == A2 & comp_base(Other_Allele) == A1), -1, NA_real_)
  )]
  m <- m[!is.na(sign)]
  # 统一对齐至 T2D 风险等位基因，按 Neff 还原结局 log-OR 与 SE
  m[, Z_out := Z * sign]
  m[, se_out := 2 / sqrt(oc$neff * 2 * EUR_EAF * (1 - EUR_EAF))]
  m[, beta_out := Z_out * se_out]

  # 1) 8 个独立分簇 + 全量 T2D (Pooled)
  clusters_to_run <- c(unique(m$Cluster), "All_T2D_Pooled")
  for (cl in clusters_to_run) {
    sub_full <- if (cl == "All_T2D_Pooled") prune_cluster_ivs(m) else m[Cluster == cl]
    r_full <- run_mr_core(sub_full$EUR_Beta_T2D, sub_full$EUR_SE_T2D, sub_full$beta_out, sub_full$se_out)
    r_full[, `:=`(Arm = oc$arm, Outcome = oc$trait, Cluster = cl, Subset = "Full")]
    res_list[[length(res_list) + 1L]] <- r_full

    # 2) 敏感性：剔除 TCF7L2 位点 (仅对含 TCF7L2 的分簇与 Pooled 运行)
    if (any(sub_full$Locus == "TCF7L2")) {
      sub_no <- sub_full[Locus != "TCF7L2"]
      r_no <- run_mr_core(sub_no$EUR_Beta_T2D, sub_no$EUR_SE_T2D, sub_no$beta_out, sub_no$se_out)
      r_no[, `:=`(Arm = oc$arm, Outcome = oc$trait, Cluster = cl, Subset = "Excl_TCF7L2")]
      res_list[[length(res_list) + 1L]] <- r_no
    }
  }
}

t2d_cl_res <- rbindlist(res_list)
setcolorder(t2d_cl_res, c("Arm", "Cluster", "Subset", "Outcome", "n_ivs",
                          "ivw_or", "or_lo", "or_hi", "ivw_beta", "ivw_se", "ivw_p",
                          "wm_beta", "wm_p", "Q", "Q_p", "egger_int_p"))

# 计算同臂同簇 AAA vs. CAD 的差异检验 Z_diff
wide_diff <- dcast(t2d_cl_res, Arm + Cluster + Subset ~ Outcome,
                   value.var = c("n_ivs", "ivw_beta", "ivw_se", "ivw_or", "ivw_p"))
wide_diff[, `:=`(
  Z_diff_AAA_vs_CAD = (ivw_beta_AAA - ivw_beta_CAD) / sqrt(ivw_se_AAA^2 + ivw_se_CAD^2),
  P_diff_AAA_vs_CAD = 2 * pnorm(-abs((ivw_beta_AAA - ivw_beta_CAD) / sqrt(ivw_se_AAA^2 + ivw_se_CAD^2)))
)]

fwrite(t2d_cl_res, file.path(p0_dir, "P0_T2D_8Clusters_Partitioned_MR_Full.tsv"), sep = "\t")
fwrite(wide_diff,  file.path(p0_dir, "P0_T2D_8Clusters_AAA_vs_CAD_Comparison.tsv"), sep = "\t")

print(wide_diff[Arm == "Discovery", .(Cluster, Subset, n_ivs_AAA, ivw_or_AAA, ivw_p_AAA, ivw_or_CAD, ivw_p_CAD, Z_diff_AAA_vs_CAD, P_diff_AAA_vs_CAD)])