library(data.table)

raw_dir   <- "~/CAD/raw"
sum_dir   <- path.expand("~/slsdsc_work/sumstats")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
hm3_f     <- "~/CAD/w_hm3.snplist"
out_dir   <- path.expand("~/slsdsc_work/p0_results/glycemic_ext")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

hm3 <- fread(hm3_f)
setnames(hm3, c("SNP", "A1_hm3", "A2_hm3"))

# 1. 构建 GRCh37 (CHR, BP) -> HapMap3 rsID 映射表（专供无 rsid 的 PROInoBMI / PROIadjBMI）
message("Building GRCh37 HapMap3 rsID map from 1000G EUR bim...")
bim_all <- rbindlist(lapply(1:22, function(chr) {
  b <- fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
             header = FALSE, col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
  b[SNP %in% hm3$SNP, .(CHR, BP, SNP, A1_ref, A2_ref)]
}))
bim_all <- bim_all[!duplicated(paste(CHR, BP))]

# 2. 标准化写入 LDSC .sumstats.gz（强制过滤低样本量尾部 N >= 0.67 * P90）
prep_ldsc_ss <- function(filepath, tag, has_rsid = TRUE) {
  out_f <- file.path(sum_dir, paste0(tag, ".sumstats.gz"))
  if (file.exists(out_f)) {
    message("  Already exists: ", out_f); return(out_f)
  }
  message("Processing ", tag, "...")
  if (has_rsid) {
    dt <- fread(filepath, select = c("variant", "effect_allele", "other_allele", "beta", "standard_error", "sample_size"))
    setnames(dt, c("SNP", "A1", "A2", "BETA", "SE", "N"))
    dt <- merge(dt, hm3, by = "SNP")
  } else {
    dt <- fread(filepath, select = c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "sample_size"))
    setnames(dt, c("CHR", "BP", "A1", "A2", "BETA", "SE", "N"))
    dt <- merge(dt, bim_all, by = c("CHR", "BP"))
    dt <- merge(dt, hm3, by = "SNP")
  }
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2),
            BETA = as.numeric(BETA), SE = as.numeric(SE), N = as.numeric(N))]
  dt <- dt[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(N) & N > 0]
  # 严格等位基因匹配（保留正向或翻转匹配）
  dt <- dt[(A1 == A1_hm3 & A2 == A2_hm3) | (A1 == A2_hm3 & A2 == A1_hm3)]
  # 过滤低样本量尾部
  n_thr <- 0.67 * quantile(dt$N, 0.90, na.rm = TRUE)
  dt <- dt[N >= n_thr]
  dt <- dt[!duplicated(SNP)]
  dt[, Z := BETA / SE]
  fwrite(dt[, .(SNP, A1, A2, Z, N)], out_f, sep = "\t", compress = "gzip")
  message(sprintf("  Saved %s: %d HM3 SNPs (median N = %.0f, min N = %.0f)",
                  basename(out_f), nrow(dt), median(dt$N), min(dt$N)))
  return(out_f)
}

traits_cfg <- list(
  list(file = "MAGIC1000G_FG_EUR.tsv.gz",                 tag = "FG_adjBMI",       has_rsid = TRUE),
  list(file = "MAGIC1000G_2hGlu_EUR.tsv.gz",              tag = "TwoHGlu_adjBMI",  has_rsid = TRUE),
  list(file = "MAGIC1000G_HbA1c_EUR.tsv.gz",              tag = "HbA1c_noBMI",     has_rsid = TRUE),
  list(file = "MAGIC1000G_FI_EUR.tsv.gz",                 tag = "FI_adjBMI",       has_rsid = TRUE),
  list(file = "PROInoBMI_META_GWAS_CAT_20221113.tsv.gz",  tag = "PROI_noBMI",      has_rsid = FALSE),
  list(file = "PROIadjBMI_META_GWAS_CAT_20221113.tsv.gz", tag = "PROI_adjBMI",     has_rsid = FALSE)
)

for (cfg in traits_cfg) prep_ldsc_ss(file.path(raw_dir, cfg$file), cfg$tag, cfg$has_rsid)

# 3. 直接调用 ldsc_py3 跑全部 6 项性状 x 6 套结局（Discovery / MVP / FinnGen）的 --rg
py_bin   <- "~/miniconda3/envs/ldsc_py3/bin/python"
ldsc_py  <- path.expand("~/slsdsc_work/ldsc/ldsc.py")
ld_dir   <- "~/CAD/eur_w_ld_chr/"
outcomes <- c("AAA_AAAgen", "CAD_Aragam", "AAA_MVP", "CAD_MVP", "AAA_FinnGen", "CAD_FinnGen")
out_paths <- file.path(sum_dir, paste0(outcomes, ".sumstats.gz"))

parse_ldsc_rg <- function(log_f, trait_tag) {
  lines <- readLines(log_f, warn = FALSE)
  # 提取 Trait1 自身 h2 与 SE
  h1_idx <- grep("^Heritability of phenotype 1$", lines)[1]
  h1_ln  <- lines[h1_idx + 2]
  m1 <- regmatches(h1_ln, regexec("h2:\\s*([-0-9.]+)\\s*\\(([-0-9.]+)\\)", h1_ln))[[1]]
  h2_tr <- as.numeric(m1[2]); h2_se_tr <- as.numeric(m1[3])
  # 提取 Summary of Genetic Correlation Results
  s_idx <- grep("^Summary of Genetic Correlation Results$", lines)[1]
  e_idx <- grep("^Analysis finished", lines)[1]
  tbl_lines <- lines[(s_idx + 1):(e_idx - 1)]
  tbl_lines <- tbl_lines[nzchar(trimws(tbl_lines))]
  dt <- fread(text = paste(tbl_lines, collapse = "\n"))
  dt[, `:=`(
    Trait = trait_tag,
    Outcome = sub("\\.sumstats\\.gz$", "", basename(p2)),
    h2_trait = h2_tr, h2_trait_se = h2_se_tr, h2_trait_Z = h2_tr / h2_se_tr,
    p_exact = 2 * pnorm(-abs(z))
  )]
  dt[, .(Trait, Outcome, h2_trait, h2_trait_se, h2_trait_Z, rg, se, z, p_exact, gcov_int)]
}

rg_list <- list()
for (cfg in traits_cfg) {
  tag <- cfg$tag
  tr_ss <- file.path(sum_dir, paste0(tag, ".sumstats.gz"))
  pfx   <- file.path(out_dir, paste0("LDSC_rg_", tag))
  cmd <- sprintf("%s %s --rg %s --ref-ld-chr %s --w-ld-chr %s --out %s",
                 shQuote(py_bin), shQuote(ldsc_py),
                 paste(c(tr_ss, out_paths), collapse = ","),
                 shQuote(ld_dir), shQuote(ld_dir), shQuote(pfx))
  system(cmd, ignore.stdout = TRUE)
  rg_list[[tag]] <- parse_ldsc_rg(paste0(pfx, ".log"), tag)
}

rg_dt <- rbindlist(rg_list)
fwrite(rg_dt, file.path(out_dir, "P0_Glycemic6_LDSC_rg_3Arms.tsv"), sep = "\t")

# 生成 AAA vs CAD 跨病 Z_diff 汇总（Discovery / MVP / FinnGen）
arms <- list(
  Discovery = c("AAA_AAAgen", "CAD_Aragam"),
  MVP_EUR   = c("AAA_MVP", "CAD_MVP"),
  FinnGen   = c("AAA_FinnGen", "CAD_FinnGen")
)
cmp_dt <- rbindlist(lapply(names(arms), function(an) {
  a <- rg_dt[Outcome == arms[[an]][1]]
  c <- rg_dt[Outcome == arms[[an]][2]]
  m <- merge(a, c, by = c("Trait", "h2_trait", "h2_trait_se", "h2_trait_Z"), suffixes = c("_AAA", "_CAD"))
  m[, `:=`(
    Arm = an,
    Z_diff = (rg_AAA - rg_CAD) / sqrt(se_AAA^2 + se_CAD^2)
  )]
  m[, P_diff := 2 * pnorm(-abs(Z_diff))]
  m[, .(Arm, Trait, h2_Z = round(h2_trait_Z, 2),
        rg_AAA = round(rg_AAA, 4), P_AAA = signif(p_exact_AAA, 3),
        rg_CAD = round(rg_CAD, 4), P_CAD = signif(p_exact_CAD, 3),
        Z_diff = round(Z_diff, 2), P_diff = signif(P_diff, 3))]
}))
fwrite(cmp_dt, file.path(out_dir, "P0_Glycemic6_AAA_vs_CAD_rg_Diff.tsv"), sep = "\t")
print(cmp_dt)

# 4. 顺手列出本地完整 GWAS 文件路径（供接下来 MR / MVMR / 共定位脚本直连）
cat("\n=== Files in ~/CAD/raw ===\n")
print(list.files("~/CAD/raw"))
cat("\n=== Files in ~/slsdsc_work/raw ===\n")
print(list.files(path.expand("~/slsdsc_work/raw")))
raw_dir   <- "~/CAD/raw"
sum_dir   <- path.expand("~/slsdsc_work/sumstats")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
hm3_f     <- "~/CAD/w_hm3.snplist"
out_dir   <- path.expand("~/slsdsc_work/p0_results/glycemic_ext")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

hm3 <- fread(hm3_f)
setnames(hm3, c("SNP", "A1_hm3", "A2_hm3"))

if (!exists("bim_all")) {
  bim_all <- rbindlist(lapply(1:22, function(chr) {
    b <- fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
               header = FALSE, col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
    b[SNP %in% hm3$SNP, .(CHR = as.integer(CHR), BP = as.integer(BP), SNP, A1_ref, A2_ref)]
  }))
  bim_all <- bim_all[!duplicated(paste(CHR, BP))]
}

prep_ldsc_ss <- function(filepath, tag, has_rsid = TRUE) {
  out_f <- file.path(sum_dir, paste0(tag, ".sumstats.gz"))
  if (file.exists(out_f)) {
    message("  Already exists (skipped): ", basename(out_f)); return(out_f)
  }
  message("Processing ", tag, "...")
  if (has_rsid) {
    dt <- fread(filepath, select = c("variant", "effect_allele", "other_allele", "beta", "standard_error", "sample_size"))
    setnames(dt, c("SNP", "A1", "A2", "BETA", "SE", "N"))
    dt <- merge(dt, hm3, by = "SNP")
  } else {
    dt <- fread(filepath, select = c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "sample_size"))
    setnames(dt, c("CHR", "BP", "A1", "A2", "BETA", "SE", "N"))
    dt[, `:=`(CHR = suppressWarnings(as.integer(CHR)), BP = suppressWarnings(as.integer(BP)))]
    dt <- dt[!is.na(CHR) & CHR >= 1L & CHR <= 22L & !is.na(BP)]
    dt <- merge(dt, bim_all, by = c("CHR", "BP"))
    dt <- merge(dt, hm3, by = "SNP")
  }
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2),
            BETA = as.numeric(BETA), SE = as.numeric(SE), N = as.numeric(N))]
  dt <- dt[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(N) & N > 0]
  dt <- dt[(A1 == A1_hm3 & A2 == A2_hm3) | (A1 == A2_hm3 & A2 == A1_hm3)]
  n_thr <- 0.67 * quantile(dt$N, 0.90, na.rm = TRUE)
  dt <- dt[N >= n_thr]
  dt <- dt[!duplicated(SNP)]
  dt[, Z := BETA / SE]
  fwrite(dt[, .(SNP, A1, A2, Z, N)], out_f, sep = "\t", compress = "gzip")
  message(sprintf("  Saved %s: %d HM3 SNPs (median N = %.0f, min N = %.0f)",
                  basename(out_f), nrow(dt), median(dt$N), min(dt$N)))
  return(out_f)
}

traits_cfg <- list(
  list(file = "MAGIC1000G_FG_EUR.tsv.gz",                 tag = "FG_adjBMI",       has_rsid = TRUE),
  list(file = "MAGIC1000G_2hGlu_EUR.tsv.gz",              tag = "TwoHGlu_adjBMI",  has_rsid = TRUE),
  list(file = "MAGIC1000G_HbA1c_EUR.tsv.gz",              tag = "HbA1c_noBMI",     has_rsid = TRUE),
  list(file = "MAGIC1000G_FI_EUR.tsv.gz",                 tag = "FI_adjBMI",       has_rsid = TRUE),
  list(file = "PROInoBMI_META_GWAS_CAT_20221113.tsv.gz",  tag = "PROI_noBMI",      has_rsid = FALSE),
  list(file = "PROIadjBMI_META_GWAS_CAT_20221113.tsv.gz", tag = "PROI_adjBMI",     has_rsid = FALSE)
)
for (cfg in traits_cfg) prep_ldsc_ss(file.path(raw_dir, cfg$file), cfg$tag, cfg$has_rsid)

py_bin    <- "~/miniconda3/envs/ldsc_py3/bin/python"
ldsc_py   <- path.expand("~/slsdsc_work/ldsc/ldsc.py")
ld_dir    <- "~/CAD/eur_w_ld_chr/"
outcomes  <- c("AAA_AAAgen", "CAD_Aragam", "AAA_MVP", "CAD_MVP", "AAA_FinnGen", "CAD_FinnGen")
out_paths <- file.path(sum_dir, paste0(outcomes, ".sumstats.gz"))

parse_ldsc_rg <- function(log_f, trait_tag) {
  lines <- readLines(log_f, warn = FALSE)
  h1_idx <- grep("^Heritability of phenotype 1$", lines)[1]
  h1_ln  <- lines[h1_idx + 2]
  m1 <- regmatches(h1_ln, regexec("h2:\\s*([-0-9.]+)\\s*\\(([-0-9.]+)\\)", h1_ln))[[1]]
  h2_tr <- as.numeric(m1[2]); h2_se_tr <- as.numeric(m1[3])
  s_idx <- grep("^Summary of Genetic Correlation Results$", lines)[1]
  e_idx <- grep("^Analysis finished", lines)[1]
  tbl_lines <- lines[(s_idx + 1):(e_idx - 1)]
  tbl_lines <- tbl_lines[nzchar(trimws(tbl_lines))]
  dt <- fread(text = paste(tbl_lines, collapse = "\n"))
  dt[, `:=`(
    Trait = trait_tag,
    Outcome = sub("\\.sumstats\\.gz$", "", basename(p2)),
    h2_trait = h2_tr, h2_trait_se = h2_se_tr, h2_trait_Z = h2_tr / h2_se_tr,
    p_exact = 2 * pnorm(-abs(z))
  )]
  dt[, .(Trait, Outcome, h2_trait, h2_trait_se, h2_trait_Z, rg, se, z, p_exact, gcov_int)]
}

rg_list <- list()
for (cfg in traits_cfg) {
  tag <- cfg$tag
  tr_ss <- file.path(sum_dir, paste0(tag, ".sumstats.gz"))
  pfx   <- file.path(out_dir, paste0("LDSC_rg_", tag))
  cmd <- sprintf("%s %s --rg %s --ref-ld-chr %s --w-ld-chr %s --out %s",
                 shQuote(py_bin), shQuote(ldsc_py),
                 paste(c(tr_ss, out_paths), collapse = ","),
                 shQuote(ld_dir), shQuote(ld_dir), shQuote(pfx))
  system(cmd, ignore.stdout = TRUE)
  rg_list[[tag]] <- parse_ldsc_rg(paste0(pfx, ".log"), tag)
}

rg_dt <- rbindlist(rg_list)
fwrite(rg_dt, file.path(out_dir, "P0_Glycemic6_LDSC_rg_3Arms.tsv"), sep = "\t")

arms <- list(Discovery = c("AAA_AAAgen", "CAD_Aragam"), MVP_EUR = c("AAA_MVP", "CAD_MVP"), FinnGen = c("AAA_FinnGen", "CAD_FinnGen"))
cmp_dt <- rbindlist(lapply(names(arms), function(an) {
  a <- rg_dt[Outcome == arms[[an]][1]]
  c <- rg_dt[Outcome == arms[[an]][2]]
  m <- merge(a, c, by = c("Trait", "h2_trait", "h2_trait_se", "h2_trait_Z"), suffixes = c("_AAA", "_CAD"))
  m[, `:=`(Arm = an, Z_diff = (rg_AAA - rg_CAD) / sqrt(se_AAA^2 + se_CAD^2))]
  m[, P_diff := 2 * pnorm(-abs(Z_diff))]
  m[, .(Arm, Trait, h2_Z = round(h2_trait_Z, 2),
        rg_AAA = round(rg_AAA, 4), P_AAA = signif(p_exact_AAA, 3),
        rg_CAD = round(rg_CAD, 4), P_CAD = signif(p_exact_CAD, 3),
        Z_diff = round(Z_diff, 2), P_diff = signif(P_diff, 3))]
}))
fwrite(cmp_dt, file.path(out_dir, "P0_Glycemic6_AAA_vs_CAD_rg_Diff.tsv"), sep = "\t")
print(cmp_dt)

# 打印 BMI 表头及本地完整结局/ApoB/血压 GWAS 文件路径
bmi_f <- list.files(raw_dir, pattern = "Locke.*2018", full.names = TRUE)[1]
cat("\n=== BMI header:", basename(bmi_f), "===\n")
print(fread(bmi_f, nrows = 2))
cat("\n=== Files in ~/slsdsc_work/raw ===\n")
print(list.files(path.expand("~/slsdsc_work/raw")))
cat("\n=== Outcome/ApoB files in ~/CAD ===\n")
print(list.files("~/CAD", pattern = "gz$|tsv$|txt$", ignore.case = TRUE))