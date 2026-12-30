library(data.table)
library(MRAPSS)

sum_dir   <- path.expand("~/slsdsc_work/sumstats")
eur_ld    <- "~/CAD/eur_w_ld_chr/"
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
out_dir   <- path.expand("~/slsdsc_work/p0_results")

plink_bin <- Sys.which("plink")
if (!nzchar(plink_bin) && requireNamespace("genetics.binaRies", quietly = TRUE)) {
  plink_bin <- genetics.binaRies::get_plink_binary()
}
stopifnot(nzchar(plink_bin))

ld_map <- rbindlist(lapply(1:22, function(chr) {
  fread(file.path(eur_ld, sprintf("%d.l2.ldscore.gz", chr)), select = c("CHR", "SNP", "BP"))
}))

# 6 个核心大效应共享寡基因位点 (GRCh37 宽窗口：5 个 +-2 Mb，LPA +-3 Mb)
major6 <- data.table(
  Locus = c("1p32_PCSK9", "1p13_SORT1", "6q25_LPA", "9p21_CDKN2B-AS1", "19p13_LDLR", "19q13_APOE"),
  CHR   = c(1L, 1L, 6L, 9L, 19L, 19L),
  START = c(53500000L, 107800000L, 158000000L, 20100000L,  9200000L, 43400000L),
  STOP  = c(57500000L, 111800000L, 164000000L, 24100000L, 13200000L, 47400000L)
)

prep_dt <- function(gz_path) {
  d <- fread(gz_path, select = c("SNP", "A1", "A2", "Z", "N"))
  d <- merge(d, ld_map, by = "SNP")
  d[, `:=`(chi2 = Z^2, P = 2 * pnorm(-abs(Z)))]
  d[, .(SNP, A1, A2, Z, N, chi2, P, CHR, BP)]
}

clump_by_chr <- function(dat, p_thresh = 5e-5, r2 = 0.001, kb = 10000) {
  cand <- dat[pval.exp < p_thresh]
  if (nrow(cand) == 0L) return(character(0))
  td <- tempfile("mrapss_sens_")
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
    if (file.exists(cf)) kept <- c(kept, fread(cf, select = "SNP")$SNP)
  }
  unique(kept)
}

fit_mrapss_safe <- function(mr_dat, name_exp, name_out, paras, p_thresh = 5e-5) {
  fmls <- names(formals(MRAPSS::MRAPSS))
  args_list <- list(MRdat = as.data.frame(mr_dat), exposure = name_exp, outcome = name_out,
                    C = paras$C, Omega = paras$Omega, Cor.SelectionBias = TRUE)
  if ("Threshold" %in% fmls) args_list$Threshold <- p_thresh
  else if ("threshold" %in% fmls) args_list$threshold <- p_thresh
  args_list <- args_list[names(args_list) %in% fmls]
  do.call(MRAPSS::MRAPSS, args_list)
}

in_regions <- function(dt, reg) {
  if (nrow(reg) == 0L) return(rep(FALSE, nrow(dt)))
  flag <- rep(FALSE, nrow(dt))
  for (i in seq_len(nrow(reg))) {
    flag <- flag | (dt$CHR == reg$CHR[i] & dt$BP >= reg$START[i] & dt$BP <= reg$STOP[i])
  }
  flag
}

run_sens_pair <- function(f_exp, f_out, name_exp, name_out, p_thresh = 5e-5) {
  message(sprintf("\n=== MR-APSS Sensitivity: %s -> %s ===", name_exp, name_out))
  d1 <- prep_dt(f_exp); d2 <- prep_dt(f_out)
  paras <- MRAPSS::est_paras(
    dat1 = as.data.frame(d1[, .(SNP, A1, A2, Z, N, chi2, P)]),
    dat2 = as.data.frame(d2[, .(SNP, A1, A2, Z, N, chi2, P)]),
    trait1.name = name_exp, trait2.name = name_out, ldscore.dir = eur_ld
  )
  dat_fmt <- merge(as.data.table(paras$dat), ld_map, by = "SNP")

  # 构建两层剔除窗口：1) 仅 6 大位点；2) 所有双病同向 GWS 位点 (+-1 Mb)
  conc_gws <- dat_fmt[pval.exp < 5e-8 & pval.out < 5e-8 & (b.exp * b.out > 0), .(CHR, BP)]
  conc_reg <- if (nrow(conc_gws) > 0L) conc_gws[, .(CHR, START = pmax(1L, BP - 1000000L), STOP = BP + 1000000L)] else data.table(CHR=integer(), START=integer(), STOP=integer())
  # 合并重叠区间减少循环
  if (nrow(conc_reg) > 0L) {
    setorder(conc_reg, CHR, START)
    conc_reg <- conc_reg[, {
      st <- START[1]; en <- STOP[1]; res_s <- integer(); res_e <- integer()
      for (k in seq_len(.N)) {
        if (START[k] <= en) { en <- max(en, STOP[k]) }
        else { res_s <- c(res_s, st); res_e <- c(res_e, en); st <- START[k]; en <- STOP[k] }
      }
      .(START = c(res_s, st), STOP = c(res_e, en))
    }, by = CHR]
  }

  subsets <- list(
    Excl_6_Major            = dat_fmt[!in_regions(dat_fmt, major6)],
    Excl_All_Concordant_GWS = dat_fmt[!in_regions(dat_fmt, conc_reg)]
  )

  rbindlist(lapply(names(subsets), function(mode_nm) {
    sub_dt <- subsets[[mode_nm]]
    keep_snps <- clump_by_chr(sub_dt, p_thresh = p_thresh, r2 = 0.001, kb = 10000)
    mr_dat <- sub_dt[SNP %in% keep_snps]
    fit <- fit_mrapss_safe(mr_dat, name_exp, name_out, paras, p_thresh = p_thresh)
    data.table(
      Exposure = name_exp, Outcome = name_out, Mode = mode_nm, N_IVs = nrow(mr_dat),
      beta = as.numeric(fit$beta[1]), se = as.numeric(fit$beta.se[1]), pval = as.numeric(fit$pvalue[1]),
      pi0 = as.numeric(fit$pi0[1]), tau_sq = as.numeric(fit$tau.sq[1])
    )
  }))
}

pairs <- list(
  c("CAD_FinnGen.sumstats.gz", "AAA_MVP.sumstats.gz",    "CAD_FinnGen", "AAA_MVP"),
  c("AAA_MVP.sumstats.gz",     "CAD_FinnGen.sumstats.gz","AAA_MVP",     "CAD_FinnGen"),
  c("CAD_FinnGen.sumstats.gz", "AAA_AAAgen.sumstats.gz", "CAD_FinnGen", "AAA_AAAgen"),
  c("AAA_AAAgen.sumstats.gz",  "CAD_FinnGen.sumstats.gz","AAA_AAAgen",  "CAD_FinnGen")
)

sens_res <- rbindlist(lapply(pairs, function(sp) {
  run_sens_pair(file.path(sum_dir, sp[1]), file.path(sum_dir, sp[2]), sp[3], sp[4])
}))
print(sens_res)
fwrite(sens_res, file.path(out_dir, "P1_MRAPSS_ExclMajorLoci_Sensitivity.tsv"), sep = "\t")