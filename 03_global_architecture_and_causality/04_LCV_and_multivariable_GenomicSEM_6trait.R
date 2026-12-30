library(data.table)
library(GenomicSEM)

sum_dir  <- path.expand("~/slsdsc_work/sumstats")
wgt_dir  <- path.expand("~/slsdsc_work/ref/1000G_Phase3_weights_hm3_no_MHC")
out_dir  <- path.expand("~/slsdsc_work/p0_results")

# ==============================================================================
# PART 1: 多变量 GenomicSEM — 评估控制吸烟 (SmkInit, CigDay) 与 SBP 后的条件 r_g
# ==============================================================================
# 注意：将 ld_path 指向你平时跑 GenomicSEM 的 eur_w_ld_chr/ 目录（或 ~/slsdsc_work/ref/1000G_Phase3_weights_hm3_no_MHC/）
# 若文件名是 weights.hm3_noMHC.1.l2.ldscore.gz，请直接用你先前成功跑 GenomicSEM 的 ld 路径：
ld_path <- "~/CAD/eur_w_ld_chr/" # <-- 改为你本地 eur_w_ld_chr 路径

traits_disc <- c(
  file.path(sum_dir, "AAA_AAAgen.sumstats.gz"),
  file.path(sum_dir, "CAD_Aragam.sumstats.gz"),
  file.path(sum_dir, "SmkInit.sumstats.gz"),
  file.path(sum_dir, "CigDay.sumstats.gz"),
  file.path(sum_dir, "SBP.sumstats.gz"),
  file.path(sum_dir, "T2D_EUR.sumstats.gz")
)
trait_names <- c("AAA", "CAD", "SmkInit", "CigDay", "SBP", "T2D")
# 均为有效样本量(二分类)或连续性状，按标准化遗传协方差矩阵计算条件 r_g (不依赖 K/P)
sample_prev <- c(NA, NA, NA, NA, NA, NA)
pop_prev    <- c(NA, NA, NA, NA, NA, NA)

LDSC_out <- ldsc(traits = traits_disc,
                 sample.prev = sample_prev,
                 population.prev = pop_prev,
                 ld = ld_path, wld = ld_path,
                 trait.names = trait_names)
saveRDS(LDSC_out, file.path(out_dir, "P0_LDSC_6Traits_Discovery.rds"))

# 辅助函数：从 GenomicSEM S 矩阵（及抽样协方差 V）用 Delta/Monte Carlo 法算精确条件 r_g 与 SE
calc_cond_rg <- function(ldsc_obj, covars, label, n_draw = 5000, seed = 2026) {
  S <- ldsc_obj$S
  V <- ldsc_obj$V
  tn <- colnames(S)
  get_pcor <- function(Smat) {
    idx_xy <- match(c("AAA", "CAD"), tn)
    if (length(covars) == 0) {
      return(Smat[idx_xy[1], idx_xy[2]] / sqrt(Smat[idx_xy[1], idx_xy[1]] * Smat[idx_xy[2], idx_xy[2]]))
    }
    idx_z <- match(covars, tn)
    S_yy  <- Smat[idx_xy, idx_xy, drop = FALSE]
    S_yz  <- Smat[idx_xy, idx_z,  drop = FALSE]
    S_zz  <- Smat[idx_z,  idx_z,  drop = FALSE]
    S_res <- S_yy - S_yz %*% solve(S_zz) %*% t(S_yz)
    S_res[1, 2] / sqrt(S_res[1, 1] * S_res[2, 2])
  }
  est <- get_pcor(S)
  # Parametric bootstrap from V (vech of lower triangle of S)
  set.seed(seed)
  lt_idx <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
  s_vec  <- S[lower.tri(S, diag = TRUE)]
  eig    <- eigen(V, symmetric = TRUE)
  eig_v  <- pmax(eig$values, 0)
  Lmat   <- eig$vectors %*% diag(sqrt(eig_v))
  draws  <- replicate(n_draw, {
    dv <- s_vec + as.vector(Lmat %*% rnorm(length(s_vec)))
    Sm <- matrix(0, nrow(S), ncol(S))
    Sm[lower.tri(Sm, diag = TRUE)] <- dv
    Sm[upper.tri(Sm)] <- t(Sm)[upper.tri(Sm)]
    val <- tryCatch(get_pcor(Sm), error = function(e) NA_real_)
    if (is.finite(val) && abs(val) < 1.5) val else NA_real_
  })
  se <- sd(draws, na.rm = TRUE)
  z  <- est / se
  p  <- 2 * pnorm(-abs(z))
  data.table(Model = label, Covariates = paste(covars, collapse = "+"),
             rg_cond = est, SE = se, CI_lo = est - 1.96 * se, CI_hi = est + 1.96 * se,
             Z = z, P = p)
}

cond_tbl <- rbindlist(list(
  calc_cond_rg(LDSC_out, character(0),               "Unadjusted"),
  calc_cond_rg(LDSC_out, c("SmkInit"),               "Cond_SmkInit"),
  calc_cond_rg(LDSC_out, c("CigDay"),                "Cond_CigDay"),
  calc_cond_rg(LDSC_out, c("SmkInit", "CigDay"),     "Cond_Smoking_Both"),
  calc_cond_rg(LDSC_out, c("SBP"),                   "Cond_SBP"),
  calc_cond_rg(LDSC_out, c("SmkInit", "CigDay", "SBP"), "Cond_Smoking_plus_SBP"),
  calc_cond_rg(LDSC_out, c("T2D"),                   "Cond_T2D"),
  calc_cond_rg(LDSC_out, c("SmkInit", "CigDay", "SBP", "T2D"), "Cond_All_4")
))
cond_tbl[, Attenuation_pct := 100 * (1 - rg_cond / cond_tbl$rg_cond[1])]
print(cond_tbl)
fwrite(cond_tbl, file.path(out_dir, "P0_Conditional_rg_Smoking_SBP_T2D.tsv"), sep = "\t")

# ==============================================================================
# PART 2: LCV (Latent Causal Variable) — 零重叠主对 + Discovery 敏感性
# ==============================================================================
lcv_dir <- path.expand("~/slsdsc_work/LCV")
if (!dir.exists(lcv_dir)) {
  system(paste("git clone https://github.com/lukejoconnor/LCV.git", lcv_dir))
}
source(file.path(lcv_dir, "R/MomentFunctions.R"))
source(file.path(lcv_dir, "R/RunLCV.R"))

# 读取无分区 EUR LD score (已存在于 ~/slsdsc_work/ref/1000G_Phase3_weights_hm3_no_MHC)
ld_dt <- rbindlist(lapply(1:22, function(chr) {
  fread(file.path(wgt_dir, sprintf("weights.hm3_noMHC.%d.l2.ldscore.gz", chr)),
        select = c("CHR", "SNP", "BP", "L2"))
}))
setorder(ld_dt, CHR, BP)

run_lcv_pair <- function(f1, f2, name1, name2, ct_int = 1) {
  d1 <- fread(f1, select = c("SNP", "A1", "A2", "Z"))
  d2 <- fread(f2, select = c("SNP", "A1", "A2", "Z"))
  m  <- merge(ld_dt, d1, by = "SNP")
  m  <- merge(m, d2, by = "SNP", suffixes = c("_1", "_2"))
  # 剔除回文位点并严格对齐 A1/A2 方向
  m  <- m[!((A1_1 == "A" & A2_1 == "T") | (A1_1 == "T" & A2_1 == "A") |
            (A1_1 == "C" & A2_1 == "G") | (A1_1 == "G" & A2_1 == "C"))]
  m[, sign := fifelse(A1_1 == A1_2 & A2_1 == A2_2,  1,
              fifelse(A1_1 == A2_2 & A2_1 == A1_2, -1, NA_real_))]
  m <- m[!is.na(sign)]
  m[, Z_2 := Z_2 * sign]
  setorder(m, CHR, BP) # LCV 必须按染色体位置排序用于 100-block jackknife

  res <- RunLCV(ell = m$L2, z.1 = m$Z_1, z.2 = m$Z_2,
                no.blocks = 100, crosstrait.intercept = ct_int, ldsc.intercept = 1)
  data.table(
    Trait1 = name1, Trait2 = name2, Crosstrait_Intercept = ct_int, N_SNPs = nrow(m),
    rho_est = res$rho.est, rho_err = res$rho.err,
    gcp_pm = res$gcp.pm, gcp_pse = res$gcp.pse,
    zscore_gcp = res$zscore, pval_gcpzero = res$pval.gcpzero.2tailed,
    h2_z1 = res$h2.zscore[1], h2_z2 = res$h2.zscore[2]
  )
}

run_lcv_pair <- function(f1, f2, name1, name2, ct_int = 1) {
  d1 <- fread(f1, select = c("SNP", "A1", "A2", "Z"))
  d2 <- fread(f2, select = c("SNP", "A1", "A2", "Z"))
  m  <- merge(ld_dt, d1, by = "SNP")
  m  <- merge(m, d2, by = "SNP", suffixes = c("_1", "_2"))
  m  <- m[!((A1_1 == "A" & A2_1 == "T") | (A1_1 == "T" & A2_1 == "A") |
              (A1_1 == "C" & A2_1 == "G") | (A1_1 == "G" & A2_1 == "C"))]
  m[, sign := fifelse(A1_1 == A1_2 & A2_1 == A2_2,  1,
                      fifelse(A1_1 == A2_2 & A2_1 == A1_2, -1, NA_real_))]
  m <- m[!is.na(sign)]
  m[, Z_2 := Z_2 * sign]
  setorder(m, CHR, BP)
  
  old_wd <- setwd(file.path(lcv_dir, "R"))
  on.exit(setwd(old_wd), add = TRUE)
  res <- RunLCV(ell = m$L2, z.1 = m$Z_1, z.2 = m$Z_2,
                no.blocks = 100, crosstrait.intercept = ct_int, ldsc.intercept = 1)
  
  get_val <- function(x, nm, idx = 1L) {
    if (!is.null(x[[nm]]) && length(x[[nm]]) >= idx) as.numeric(x[[nm]][idx]) else NA_real_
  }
  
  data.table(
    Trait1 = name1, Trait2 = name2, Crosstrait_Intercept = ct_int, N_SNPs = nrow(m),
    rho_est = get_val(res, "rho.est"), rho_err = get_val(res, "rho.err"),
    gcp_pm = get_val(res, "gcp.pm"), gcp_pse = get_val(res, "gcp.pse"),
    zscore_gcp = get_val(res, "zscore"), pval_gcpzero = get_val(res, "pval.gcpzero.2tailed"),
    h2_z1 = get_val(res, "h2.zscore", 1L), h2_z2 = get_val(res, "h2.zscore", 2L)
  )
}

lcv_res <- rbindlist(list(
  run_lcv_pair(file.path(sum_dir, "CAD_FinnGen.sumstats.gz"), file.path(sum_dir, "AAA_MVP.sumstats.gz"),
               "CAD_FinnGen", "AAA_MVP", ct_int = 1),
  run_lcv_pair(file.path(sum_dir, "CAD_FinnGen.sumstats.gz"), file.path(sum_dir, "AAA_MVP.sumstats.gz"),
               "CAD_FinnGen", "AAA_MVP", ct_int = 0),
  run_lcv_pair(file.path(sum_dir, "CAD_FinnGen.sumstats.gz"), file.path(sum_dir, "AAA_AAAgen.sumstats.gz"),
               "CAD_FinnGen", "AAA_AAAgen", ct_int = 1),
  run_lcv_pair(file.path(sum_dir, "CAD_Aragam.sumstats.gz"),  file.path(sum_dir, "AAA_AAAgen.sumstats.gz"),
               "CAD_Aragam",  "AAA_AAAgen", ct_int = 1)
))
print(lcv_res)
fwrite(lcv_res, file.path(out_dir, "P1_LCV_Results.tsv"), sep = "\t")
