library(data.table)

# 若尚未安装 MRAPSS，取消下方注释安装一次（仅需 30 秒）：
# if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
# remotes::install_github("YangLabHKUST/MR-APSS")
library(MRAPSS)

sum_dir   <- path.expand("~/slsdsc_work/sumstats")
eur_ld    <- "~/CAD/eur_w_ld_chr/"
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
out_dir   <- path.expand("~/slsdsc_work/p0_results")

# 自动定位本机 plink 可执行文件
plink_bin <- Sys.which("plink")
if (!nzchar(plink_bin) && requireNamespace("genetics.binaRies", quietly = TRUE)) {
  plink_bin <- genetics.binaRies::get_plink_binary()
}
if (!nzchar(plink_bin)) stop("未在 PATH 中找到 plink，请设置 plink_bin <- '/path/to/plink'")
message("Using PLINK binary: ", plink_bin)

# 读取 1-22 染色体的 SNP-CHR-BP 映射 (来自 eur_w_ld_chr)
ld_map <- rbindlist(lapply(1:22, function(chr) {
  fread(file.path(eur_ld, sprintf("%d.l2.ldscore.gz", chr)), select = c("CHR", "SNP", "BP"))
}))

prep_mrapss_dt <- function(gz_path) {
  d <- fread(gz_path, select = c("SNP", "A1", "A2", "Z", "N"))
  d <- merge(d, ld_map, by = "SNP")
  d[, p := 2 * pnorm(-abs(Z))]
  d[, .(SNP, A1, A2, Z, p, N, CHR, BP)]
}

# 按染色体调用本机 PLINK 做严格 LD clumping (无需合并 22 条染色体大文件)
clump_by_chr <- function(dat, p_thresh = 5e-5, r2 = 0.001, kb = 10000) {
  cand <- dat[pval.exp < p_thresh]
  if (nrow(cand) == 0L) return(character(0))
  td <- tempfile("mrapss_clump_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  kept <- character(0)
  for (chr in sort(unique(cand$CHR))) {
    sub <- cand[CHR == chr, .(SNP, P = pval.exp)]
    in_f  <- file.path(td, sprintf("c%d.txt", chr))
    out_p <- file.path(td, sprintf("c%d_out", chr))
    bfile <- file.path(plink_dir, sprintf("1000G.EUR.QC.%d", chr))
    fwrite(sub, in_f, sep = "\t")
    cmd <- sprintf('"%s" --bfile "%s" --clump "%s" --clump-p1 %g --clump-r2 %g --clump-kb %d --out "%s" --silent',
                   plink_bin, bfile, in_f, p_thresh, r2, kb, out_p)
    system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
    cf <- paste0(out_p, ".clumped")
    if (file.exists(cf)) {
      cl_dt <- fread(cf, select = "SNP")
      kept <- c(kept, cl_dt$SNP)
    }
  }
  unique(kept)
}

run_mrapss_pair <- function(f_exp, f_out, name_exp, name_out, p_thresh = 5e-5) {
  message(sprintf("\n=== MR-APSS: %s -> %s ===", name_exp, name_out))
  d1 <- prep_mrapss_dt(f_exp)
  d2 <- prep_mrapss_dt(f_out)

  # 1) 使用 MRAPSS::est_paras 估计全局背景参数 (Omega, C)
  paras <- MRAPSS::est_paras(
    dat1 = d1[, .(SNP, A1, A2, Z, N)],
    dat2 = d2[, .(SNP, A1, A2, Z, N)],
    trait1.name = name_exp,
    trait2.name = name_out,
    ldscore.dir = eur_ld
  )

  # 2) 构建格式化数据并完成 LD clumping
  dat_fmt <- as.data.table(paras$dat)
  dat_fmt <- merge(dat_fmt, ld_map, by = "SNP")
  keep_snps <- clump_by_chr(dat_fmt, p_thresh = p_thresh, r2 = 0.001, kb = 10000)
  mr_dat <- as.data.frame(dat_fmt[SNP %in% keep_snps])
  message(sprintf("Clumped IVs (P < %g, r2 < 0.001): %d SNPs", p_thresh, nrow(mr_dat)))

  # 3) 运行 MR-APSS 核心拟合
  fit <- MRAPSS::MRAPSS(
    MRdat     = mr_dat,
    exposure  = name_exp,
    outcome   = name_out,
    C         = paras$C,
    Omega     = paras$Omega,
    Cor.SelectionBias = TRUE
  )

  data.table(
    Exposure = name_exp, Outcome = name_out, P_thresh = p_thresh, N_IVs = nrow(mr_dat),
    beta = as.numeric(fit$beta), se = as.numeric(fit$beta.se), pval = as.numeric(fit$pvalue),
    tau_sq = as.numeric(fit$tau.sq), pi0 = as.numeric(fit$pi0),
    sigma_sq = as.numeric(fit$sigma.sq),
    Omega11 = paras$Omega[1, 1], Omega12 = paras$Omega[1, 2], Omega22 = paras$Omega[2, 2],
    C12 = paras$C[1, 2]
  )
}

# 运行核心零重叠主对 + 高功效敏感性对（若 sumstats 目录已有 TAA_FinnGen.sumstats.gz，自动加跑阴性对照）
pair_specs <- list(
  c("CAD_FinnGen.sumstats.gz", "AAA_MVP.sumstats.gz",    "CAD_FinnGen", "AAA_MVP"),
  c("AAA_MVP.sumstats.gz",     "CAD_FinnGen.sumstats.gz","AAA_MVP",     "CAD_FinnGen"),
  c("CAD_FinnGen.sumstats.gz", "AAA_AAAgen.sumstats.gz", "CAD_FinnGen", "AAA_AAAgen"),
  c("AAA_AAAgen.sumstats.gz",  "CAD_FinnGen.sumstats.gz","AAA_AAAgen",  "CAD_FinnGen")
)
if (file.exists(file.path(sum_dir, "TAA_FinnGen.sumstats.gz"))) {
  pair_specs[[length(pair_specs) + 1L]] <- c("CAD_MVP.sumstats.gz", "TAA_FinnGen.sumstats.gz", "CAD_MVP", "TAA_FinnGen")
  pair_specs[[length(pair_specs) + 1L]] <- c("TAA_FinnGen.sumstats.gz", "CAD_MVP.sumstats.gz", "TAA_FinnGen", "CAD_MVP")
}

prep_mrapss_dt <- function(gz_path) {
  d <- fread(gz_path, select = c("SNP", "A1", "A2", "Z", "N"))
  d <- merge(d, ld_map, by = "SNP")
  d[, `:=`(
    chi2 = Z^2,
    P    = 2 * pnorm(-abs(Z))
  )]
  d[, .(SNP, A1, A2, Z, N, chi2, P, CHR, BP)]
}

run_mrapss_pair <- function(f_exp, f_out, name_exp, name_out, p_thresh = 5e-5) {
  message(sprintf("\n=== MR-APSS: %s -> %s ===", name_exp, name_out))
  d1 <- prep_mrapss_dt(f_exp)
  d2 <- prep_mrapss_dt(f_out)
  
  paras <- MRAPSS::est_paras(
    dat1 = as.data.frame(d1[, .(SNP, A1, A2, Z, N, chi2, P)]),
    dat2 = as.data.frame(d2[, .(SNP, A1, A2, Z, N, chi2, P)]),
    trait1.name = name_exp,
    trait2.name = name_out,
    ldscore.dir = eur_ld
  )
  
  dat_fmt <- as.data.table(paras$dat)
  dat_fmt <- merge(dat_fmt, ld_map, by = "SNP")
  keep_snps <- clump_by_chr(dat_fmt, p_thresh = p_thresh, r2 = 0.001, kb = 10000)
  mr_dat <- as.data.frame(dat_fmt[SNP %in% keep_snps])
  message(sprintf("Clumped IVs (P < %g, r2 < 0.001): %d SNPs", p_thresh, nrow(mr_dat)))
  
  # 动态匹配本机 MRAPSS() 实际形参
  fmls <- names(formals(MRAPSS::MRAPSS))
  args_list <- list(
    MRdat             = mr_dat,
    exposure          = name_exp,
    outcome           = name_out,
    C                 = paras$C,
    Omega             = paras$Omega,
    Cor.SelectionBias = TRUE
  )
  if ("Threshold" %in% fmls) {
    args_list$Threshold <- p_thresh
  } else if ("threshold" %in% fmls) {
    args_list$threshold <- p_thresh
  }
  args_list <- args_list[names(args_list) %in% fmls]
  
  fit <- do.call(MRAPSS::MRAPSS, args_list)
  
  get_num <- function(x, nm) {
    if (!is.null(x[[nm]]) && length(x[[nm]]) >= 1L) as.numeric(x[[nm]][1]) else NA_real_
  }
  
  data.table(
    Exposure = name_exp, Outcome = name_out, P_thresh = p_thresh, N_IVs = nrow(mr_dat),
    beta = get_num(fit, "beta"), se = get_num(fit, "beta.se"), pval = get_num(fit, "pvalue"),
    tau_sq = get_num(fit, "tau.sq"), pi0 = get_num(fit, "pi0"),
    sigma_sq = get_num(fit, "sigma.sq"),
    Omega11 = paras$Omega[1, 1], Omega12 = paras$Omega[1, 2], Omega22 = paras$Omega[2, 2],
    C12 = paras$C[1, 2]
  )
}

mrapss_res <- rbindlist(lapply(pair_specs, function(sp) {
  run_mrapss_pair(file.path(sum_dir, sp[1]), file.path(sum_dir, sp[2]), sp[3], sp[4])
}))
print(mrapss_res)
fwrite(mrapss_res, file.path(out_dir, "P1_MRAPSS_Bidirectional_Results.tsv"), sep = "\t")
