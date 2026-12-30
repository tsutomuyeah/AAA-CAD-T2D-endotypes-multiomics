library(GenomicSEM)
library(MASS)
library(data.table)

sum_dir <- path.expand("~/slsdsc_work/sumstats")
ld_dir  <- "~/CAD/eur_w_ld_chr/"
out_dir <- path.expand("~/slsdsc_work/p0_results")

# 1. 对 Discovery AAA, CAD 与 6 项风险性状运行单次联合 LDSC (SmkInit, CigDay, SBP, DBP, PP, T2D)
traits <- c(
  file.path(sum_dir, "AAA_AAAgen.sumstats.gz"),
  file.path(sum_dir, "CAD_Aragam.sumstats.gz"),
  file.path(sum_dir, "SmkInit.sumstats.gz"),
  file.path(sum_dir, "CigDay.sumstats.gz"),
  file.path(sum_dir, "SBP.sumstats.gz"),
  file.path(sum_dir, "DBP.sumstats.gz"),
  file.path(sum_dir, "PP.sumstats.gz"),
  file.path(sum_dir, "T2D_EUR.sumstats.gz")
)
tnames <- c("AAA", "CAD", "SmkInit", "CigDay", "SBP", "DBP", "PP", "T2D")
# 注：LDSC 仅用标度不变的 r_g 比例，sample.prev / pop.prev NA 对连续与二分类 r_g 比率无影响
LDSC_all <- ldsc(
  traits = traits,
  sample.prev = rep(NA, length(traits)),
  population.prev = rep(NA, length(traits)),
  ld = ld_dir, wld = ld_dir,
  trait.names = tnames
)

# 2. 基于 Schur 补 + 5,000 次多元正态参数自举计算条件 r_g、SE、95% CI 与衰减率
cond_rg_from_S <- function(S, cov_idx) {
  if (length(cov_idx) == 0L) {
    S_cond <- S[1:2, 1:2, drop = FALSE]
  } else {
    S11 <- S[1:2, 1:2, drop = FALSE]
    S12 <- S[1:2, cov_idx, drop = FALSE]
    S22 <- S[cov_idx, cov_idx, drop = FALSE]
    S_cond <- S11 - S12 %*% solve(S22) %*% t(S12)
  }
  if (S_cond[1, 1] <= 0 || S_cond[2, 2] <= 0) return(NA_real_)
  S_cond[1, 2] / sqrt(S_cond[1, 1] * S_cond[2, 2])
}

S_mat <- LDSC_all$S
V_mat <- LDSC_all$V
k <- nrow(S_mat)
# 从 V_mat 抽取 5,000 次下三角向量并还原对称矩阵
set.seed(20261224)
s_vec <- S_mat[lower.tri(S_mat, diag = TRUE)]
# 若 V 存在极小负特征值，做近正定平滑
eig <- eigen(V_mat, symmetric = TRUE)
eig$values[eig$values < 0] <- 0
V_psd <- eig$vectors %*% diag(eig$values) %*% t(eig$vectors)
draws <- MASS::mvrnorm(n = 5000, mu = s_vec, Sigma = V_psd)

models <- list(
  Unadjusted          = integer(0),
  Cond_SmkInit        = 3L,
  Cond_CigDay         = 4L,
  Cond_Smoking_Both   = c(3L, 4L),
  Cond_SBP            = 5L,
  Cond_DBP            = 6L,
  Cond_PP             = 7L,
  Cond_SBP_DBP        = c(5L, 6L),
  Cond_T2D            = 8L,
  Cond_Smoking_SBP_T2D     = c(3L, 4L, 5L, 8L),
  Cond_Smoking_SBP_DBP_T2D = c(3L, 4L, 5L, 6L, 8L)
)

rg0 <- cond_rg_from_S(S_mat, integer(0))
lt_idx <- lower.tri(S_mat, diag = TRUE)

res_cond <- rbindlist(lapply(names(models), function(mname) {
  cidx <- models[[mname]]
  est <- cond_rg_from_S(S_mat, cidx)
  bvals <- apply(draws, 1, function(v) {
    M <- matrix(0, k, k)
    M[lt_idx] <- v
    M <- M + t(M) - diag(diag(M))
    cond_rg_from_S(M, cidx)
  })
  bvals <- bvals[is.finite(bvals)]
  se <- sd(bvals)
  z  <- est / se
  p  <- 2 * pnorm(-abs(z))
  data.table(
    Model = mname,
    Covariates = if (length(cidx) == 0L) "None" else paste(tnames[cidx], collapse = "+"),
    rg_cond = round(est, 4),
    SE_boot5000 = round(se, 4),
    CI_lo = round(est - 1.96 * se, 4),
    CI_hi = round(est + 1.96 * se, 4),
    Z = round(z, 2),
    P = p,
    Attenuation_pct = round(100 * (rg0 - est) / rg0, 1)
  )
}))
print(res_cond)
fwrite(res_cond, file.path(out_dir, "P0_Conditional_rg_With_DBP_PP.tsv"), sep = "\t")

# 3. 顺便导出 2-factor 与 3-factor CFA 的拟合指数 (chisq, df, p_chisq, CFI, SRMR)
cfa_traits <- c(
  file.path(sum_dir, "AAA_MVP.sumstats.gz"),
  file.path(sum_dir, "AAA_FinnGen.sumstats.gz"),
  file.path(sum_dir, "CAD_MVP.sumstats.gz"),
  file.path(sum_dir, "CAD_FinnGen.sumstats.gz"),
  file.path(sum_dir, "TAA_FinnGen.sumstats.gz")
)
LDSC_cfa <- ldsc(
  traits = cfa_traits,
  sample.prev = rep(NA, 5), population.prev = rep(NA, 5),
  ld = ld_dir, wld = ld_dir,
  trait.names = c("AAA_MVP", "AAA_FinnGen", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
)
m3 <- "
  AAA_F =~ AAA_MVP + AAA_FinnGen
  CAD_F =~ CAD_MVP + CAD_FinnGen
  TAA_F =~ 1*TAA_FinnGen
  TAA_FinnGen ~~ 0*TAA_FinnGen
  AAA_MVP ~~ a*AAA_MVP; a > 0.0001
  CAD_MVP ~~ b*CAD_MVP; b > 0.0001
"
fit3 <- usermodel(LDSC_cfa, estimation = "DWLS", model = m3, std.lv = TRUE)
cat("\n=== 3-Factor CFA Model Fit ===\n")
print(fit3$modelfit)