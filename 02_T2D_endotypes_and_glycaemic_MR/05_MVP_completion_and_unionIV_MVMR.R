library(data.table)
suppressPackageStartupMessages({
  library(coloc)
  has_hypr <- requireNamespace("hyprcoloc", quietly = TRUE)
})

raw_dir   <- "~/CAD/raw"
p0_dir    <- path.expand("~/slsdsc_work/p0_results")
out_dir   <- file.path(p0_dir, "glycemic_ext")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
plink_bin <- path.expand("~/slsdsc_work/plink2_mac_arm64_20261107/plink2")

path_dt <- fread(file.path(out_dir, "Detected_Outcome_GWAS_Paths.tsv"))
outcome_paths <- setNames(path_dt$Path, path_dt$Outcome)

# 先核对一下 MVP 前两行，确认 SE / CI 列格式并写入日志
mvp_chk <- capture.output({
  cat("=== AAA_MVP head(2) ===\n"); print(fread(outcome_paths[["AAA_MVP"]], nrows = 2))
  cat("=== CAD_MVP head(2) ===\n"); print(fread(outcome_paths[["CAD_MVP"]], nrows = 2))
})
writeLines(mvp_chk, file.path(out_dir, "MVP_Head_Check.txt"))

# 准备 1000G EUR bim（GRCh37 坐标与 rsID 互查）
if (!exists("bim_full")) {
  message("Loading 1000G EUR bim (chr1-22)...")
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg)]
  }))
}

# ==============================================================================
# 通用高兼容 GWAS 读取器（支持 beta/Effectsize/odds_ratio + CI/P 还原 SE + 多 rsID/坐标匹配）
# ==============================================================================
read_gwas_snps <- function(filepath, target_snps, target_pos_dt = NULL) {
  hdr <- names(fread(filepath, nrows = 0))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  snp_cands <- c("rsid", "rsids", "hm_rsid", "snp", "variant", "variant_id", "markername", "id")
  c_snps <- hdr[tolower(hdr) %in% snp_cands]
  c_chr  <- pick(c("chromosome", "chrom", "#chrom", "chr", "hm_chrom"))
  c_bp   <- pick(c("base_pair_location", "pos", "bp", "position", "hm_pos"))
  c_ea   <- pick(c("hm_effect_allele", "effect_allele", "a1", "ea", "alt", "tested_allele"))
  c_nea  <- pick(c("hm_other_allele", "other_allele", "non_effect_allele", "a2", "nea", "ref"))
  c_b    <- pick(c("hm_beta", "beta", "b", "effect", "effectsize", "log_odds", "logor"))
  c_or   <- pick(c("hm_odds_ratio", "odds_ratio", "or"))
  c_se   <- pick(c("standard_error", "se", "sebeta", "stderr", "effectsize_sd"))
  c_lo   <- pick(c("ci_lower", "hm_ci_lower"))
  c_hi   <- pick(c("ci_upper", "hm_ci_upper"))
  c_p    <- pick(c("p_value", "pval", "p", "pvalue"))
  c_eaf  <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "af_alt", "eaf", "af", "freq_tested_allele_in_hrs"))

  use_or <- is.na(c_b) && !is.na(c_or)
  if (use_or) c_b <- c_or
  sel <- na.omit(unique(c(c_snps, c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_lo, c_hi, c_p, c_eaf)))
  dt <- fread(filepath, select = sel)
  setnames(dt, old = c(c_ea, c_nea, c_b), new = c("EA", "NEA", "BETA_raw"))
  if (!is.na(c_se))  setnames(dt, c_se,  "SE_raw")  else dt[, SE_raw := NA_real_]
  if (!is.na(c_lo))  setnames(dt, c_lo,  "CI_lo")   else dt[, CI_lo := NA_real_]
  if (!is.na(c_hi))  setnames(dt, c_hi,  "CI_hi")   else dt[, CI_hi := NA_real_]
  if (!is.na(c_p))   setnames(dt, c_p,   "P_raw")   else dt[, P_raw := NA_real_]
  if (!is.na(c_eaf)) setnames(dt, c_eaf, "EAF_raw") else dt[, EAF_raw := NA_real_]
  if (!is.na(c_chr)) setnames(dt, c_chr, "CHR_raw")
  if (!is.na(c_bp))  setnames(dt, c_bp,  "BP_raw")

  matched <- data.table()
  for (sc in c_snps) {
    if (!(sc %in% names(dt))) next
    s_vec <- sub(",.*$", "", as.character(dt[[sc]]))
    idx <- which(s_vec %in% target_snps)
    if (length(idx) >= 20L) {
      matched <- copy(dt[idx]); matched[, SNP := s_vec[idx]]; break
    }
  }
  if (nrow(matched) < 20L && !is.null(target_pos_dt) && all(c("CHR_raw", "BP_raw") %in% names(dt))) {
    if ("SNP" %in% names(dt)) dt[, SNP := NULL]
    dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR_raw), ignore.case = TRUE))),
              BP  = suppressWarnings(as.integer(BP_raw)))]
    matched <- merge(dt[CHR %in% 1:22 & !is.na(BP)], target_pos_dt, by = c("CHR", "BP"))
  }

  matched[, `:=`(
    EA   = toupper(as.character(EA)),
    NEA  = toupper(as.character(NEA)),
    BETA = if (use_or) suppressWarnings(log(as.numeric(BETA_raw))) else suppressWarnings(as.numeric(BETA_raw)),
    SE   = suppressWarnings(as.numeric(SE_raw)),
    P    = suppressWarnings(as.numeric(P_raw)),
    EAF  = suppressWarnings(as.numeric(EAF_raw)),
    CI_lo = suppressWarnings(as.numeric(CI_lo)),
    CI_hi = suppressWarnings(as.numeric(CI_hi))
  )]

  # 关键修复：若 MVP 文件 SE 缺失或为 NA，用 CI (log scale) 还原 SE，再用 |BETA / Z_P| 兜底
  need_se <- !is.finite(matched$SE) | matched$SE <= 0
  if (any(need_se)) {
    if (use_or) {
      ok_ci <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_lo > 0 & matched$CI_hi > matched$CI_lo
      matched[ok_ci, SE := (log(CI_hi) - log(CI_lo)) / (2 * qnorm(0.975))]
    } else {
      ok_ci <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_hi > matched$CI_lo
      matched[ok_ci, SE := (CI_hi - CI_lo) / (2 * qnorm(0.975))]
    }
    need_se2 <- (!is.finite(matched$SE) | matched$SE <= 0) & is.finite(matched$BETA) & abs(matched$BETA) > 0 & is.finite(matched$P) & matched$P > 0 & matched$P < 1
    matched[need_se2, SE := abs(BETA / qnorm(P / 2, lower.tail = FALSE))]
  }

  matched <- matched[is.finite(BETA) & is.finite(SE) & SE > 0 & !is.na(EA) & !is.na(NEA)]
  matched[!is.finite(P), P := 2 * pnorm(-abs(BETA / SE))]
  matched <- matched[order(P)][!duplicated(SNP)]
  message(sprintf("  [%s] matched %d / %d SNPs (median SE = %.4f)", basename(filepath), nrow(matched), length(target_snps), median(matched$SE)))
  matched[, .(SNP, EA, NEA, BETA, SE, P, EAF)]
}

is_pal <- function(a1, a2) (a1=="A"&a2=="T")|(a1=="T"&a2=="A")|(a1=="C"&a2=="G")|(a1=="G"&a2=="C")

harmonize_mr <- function(exp_dt, out_dt) {
  m <- merge(exp_dt, out_dt[, .(SNP, EA_out = EA, NEA_out = NEA, BETA_out = BETA, SE_out = SE, EAF_out = EAF)], by = "SNP")
  if (nrow(m) == 0L) return(m)
  m[, pal := is_pal(EA, NEA)]
  m <- m[!pal | (!is.na(EAF) & !is.na(EAF_out) & (EAF < 0.42 | EAF > 0.58) & (EAF_out < 0.42 | EAF_out > 0.58))]
  m[, align := fifelse(EA == EA_out & NEA == NEA_out, 1L, fifelse(EA == NEA_out & NEA == EA_out, -1L, 0L))]
  m[pal == TRUE & align != 0L, align := fifelse((EAF < 0.5) == (EAF_out < 0.5), 1L, -1L)]
  m <- m[align != 0L]
  m[, `:=`(bx = BETA, bxse = SE, by = align * BETA_out, byse = SE_out)]
  neg <- m$bx < 0; if (any(neg)) m[neg, `:=`(bx = -bx, by = -by)]
  m
}

run_mr_estimators <- function(dat) {
  n <- nrow(dat); if (n == 0L) return(NULL)
  bx <- dat$bx; bxse <- dat$bxse; by <- dat$by; byse <- dat$byse
  f_med <- median((bx / bxse)^2); f_min <- min((bx / bxse)^2)
  if (n == 1L) {
    b <- by / bx; se <- byse / abs(bx)
    return(data.table(n_ivs = 1L, median_F = f_med, min_F = f_min, ivw_beta = b, ivw_se = se,
                      ivw_or = exp(b), or_lo = exp(b - 1.96*se), or_hi = exp(b + 1.96*se),
                      ivw_p = 2*pnorm(-abs(b/se)), wm_beta = NA_real_, wm_p = NA_real_,
                      egger_beta = NA_real_, egger_p = NA_real_, egger_int = NA_real_, egger_int_p = NA_real_,
                      Q = NA_real_, Q_p = NA_real_))
  }
  w <- 1 / (byse^2); b_ivw <- sum(w * bx * by) / sum(w * bx^2)
  Q_val <- sum(w * (by - b_ivw * bx)^2); Q_p <- pchisq(Q_val, df = n - 1, lower.tail = FALSE)
  se_ivw <- sqrt(max(1, Q_val / (n - 1)) / sum(w * bx^2)); p_ivw <- 2 * pnorm(-abs(b_ivw / se_ivw))
  wm_b <- wm_p <- eg_b <- eg_p <- eg_int <- eg_int_p <- NA_real_
  if (n >= 3L) {
    w_wm <- (bx^2) / (byse^2); w_wm <- w_wm / sum(w_wm)
    wm_fn <- function(rat, wt) { o <- order(rat); approx(cumsum(wt[o]) - 0.5*wt[o], rat[o], xout = 0.5, rule = 2)$y }
    wm_b <- wm_fn(by / bx, w_wm)
    set.seed(2026); wm_se <- sd(replicate(1000L, wm_fn(rnorm(n, by, byse)/rnorm(n, bx, bxse), w_wm)), na.rm = TRUE)
    if (is.finite(wm_se) && wm_se > 0) wm_p <- 2 * pnorm(-abs(wm_b / wm_se))
    fit_eg <- lm(by ~ bx, weights = w); sm_eg <- summary(fit_eg)
    cov_eg <- vcov(fit_eg) * (max(1, sm_eg$sigma)^2 / (sm_eg$sigma^2))
    eg_int <- coef(fit_eg)[1]; eg_b <- coef(fit_eg)[2]
    eg_int_p <- 2 * pt(-abs(eg_int / sqrt(cov_eg[1, 1])), df = n - 2)
    eg_p     <- 2 * pt(-abs(eg_b   / sqrt(cov_eg[2, 2])), df = n - 2)
  }
  data.table(n_ivs = n, median_F = f_med, min_F = f_min, ivw_beta = b_ivw, ivw_se = se_ivw,
             ivw_or = exp(b_ivw), or_lo = exp(b_ivw - 1.96*se_ivw), or_hi = exp(b_ivw + 1.96*se_ivw),
             ivw_p = p_ivw, wm_beta = wm_b, wm_p = wm_p, egger_beta = eg_b, egger_p = eg_p,
             egger_int = eg_int, egger_int_p = eg_int_p, Q = Q_val, Q_p = Q_p)
}

# ==============================================================================
# PART 1: 补齐 MVP_EUR 的 Res1 (连续血糖) & Res2 (Mahajan noUKBB 0%重叠验证) 并回写完整三臂表
# ==============================================================================
message("\n=== PART 1: Patching MVP_EUR into Res1 & Res2 ===")
glyc_ivs    <- fread(file.path(out_dir, "Glycemic_Clumped_IVs.tsv"))
suz_mah_all <- fread(file.path(out_dir, "Suzuki_Mahajan2018_noUKBB_Clumped_IVs.tsv"))
all_target_snps <- unique(c(glyc_ivs$SNP, suz_mah_all$Index_SNV))
target_pos_dt   <- bim_full[SNP_1kg %in% all_target_snps, .(CHR, BP, SNP = SNP_1kg)][!duplicated(paste(CHR, BP))]

mvp_cache <- list(
  AAA = read_gwas_snps(outcome_paths[["AAA_MVP"]], all_target_snps, target_pos_dt),
  CAD = read_gwas_snps(outcome_paths[["CAD_MVP"]], all_target_snps, target_pos_dt)
)

# 补跑 Res1 MVP_EUR
res1_old <- fread(file.path(out_dir, "Res1_Glycemic_MR_Full.tsv"))[Arm != "MVP_EUR"]
res1_mvp <- rbindlist(lapply(unique(glyc_ivs$Trait), function(tr) {
  exp_d <- glyc_ivs[Trait == tr, .(SNP, EA, NEA, EAF, BETA, SE)]
  rbindlist(lapply(c("AAA", "CAD"), function(dis) {
    st <- run_mr_estimators(harmonize_mr(exp_d, mvp_cache[[dis]]))
    if (!is.null(st)) st[, `:=`(Arm = "MVP_EUR", Trait = tr, Outcome = dis)]
    st
  }))
}))
res1_full <- rbindlist(list(res1_old, res1_mvp), fill = TRUE)
setcolorder(res1_full, c("Arm", "Trait", "Outcome"))
fwrite(res1_full, file.path(out_dir, "Res1_Glycemic_MR_Full.tsv"), sep = "\t")

res1_cmp <- merge(
  res1_full[Outcome == "AAA", .(Arm, Trait, n_ivs_AAA = n_ivs, median_F = round(median_F, 1),
                                beta_AAA = ivw_beta, se_AAA = ivw_se, or_AAA = ivw_or, p_AAA = ivw_p,
                                wm_p_AAA = wm_p, egger_int_p_AAA = egger_int_p)],
  res1_full[Outcome == "CAD", .(Arm, Trait, n_ivs_CAD = n_ivs,
                                beta_CAD = ivw_beta, se_CAD = ivw_se, or_CAD = ivw_or, p_CAD = ivw_p,
                                wm_p_CAD = wm_p, egger_int_p_CAD = egger_int_p)],
  by = c("Arm", "Trait")
)
res1_cmp[, `:=`(Z_diff = (beta_AAA - beta_CAD) / sqrt(se_AAA^2 + se_CAD^2))]
res1_cmp[, P_diff := 2 * pnorm(-abs(Z_diff))]
fwrite(res1_cmp, file.path(out_dir, "Res1_Glycemic_MR_AAA_vs_CAD.tsv"), sep = "\t")

# 补跑 Res2 MVP_EUR
res2_old <- fread(file.path(out_dir, "Res2_Mahajan2018_noUKBB_Cluster_MR_Full.tsv"))[Arm != "MVP_EUR"]
res2_mvp_list <- list()
for (f_mode in c("All_Clumped", "Strong_F10")) {
  sub_all <- if (f_mode == "Strong_F10") suz_mah_all[F_Mah >= 10] else suz_mah_all
  for (cl_nm in unique(sub_all$Cluster)) {
    subsets <- if (cl_nm %in% c("Beta cell +PI", "All_T2D_Pooled")) c("Full", "Excl_TCF7L2") else "Full"
    for (ss in subsets) {
      d_exp <- sub_all[Cluster == cl_nm]
      if (ss == "Excl_TCF7L2") d_exp <- d_exp[!(Chr == 10L & Pos_b37 >= 114000000L & Pos_b37 <= 115500000L)]
      exp_d <- d_exp[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele, EAF = EUR_EAF, BETA = Beta_Mah_aligned, SE = SE_noUKB)]
      for (dis in c("AAA", "CAD")) {
        st <- run_mr_estimators(harmonize_mr(exp_d, mvp_cache[[dis]]))
        if (!is.null(st)) { st[, `:=`(Weight_Filter = f_mode, Arm = "MVP_EUR", Cluster = cl_nm, Subset = ss, Outcome = dis)]; res2_mvp_list[[length(res2_mvp_list) + 1L]] <- st }
      }
    }
  }
}
res2_full <- rbindlist(list(res2_old, rbindlist(res2_mvp_list)), fill = TRUE)
setcolorder(res2_full, c("Weight_Filter", "Arm", "Cluster", "Subset", "Outcome"))
fwrite(res2_full, file.path(out_dir, "Res2_Mahajan2018_noUKBB_Cluster_MR_Full.tsv"), sep = "\t")

res2_cmp <- merge(
  res2_full[Outcome == "AAA", .(Weight_Filter, Arm, Cluster, Subset, n_ivs_AAA = n_ivs, median_F = round(median_F, 1),
                                beta_AAA = ivw_beta, se_AAA = ivw_se, or_AAA = ivw_or, p_AAA = ivw_p,
                                wm_p_AAA = wm_p, egger_int_p_AAA = egger_int_p)],
  res2_full[Outcome == "CAD", .(Weight_Filter, Arm, Cluster, Subset, n_ivs_CAD = n_ivs,
                                beta_CAD = ivw_beta, se_CAD = ivw_se, or_CAD = ivw_or, p_CAD = ivw_p,
                                wm_p_CAD = wm_p, egger_int_p_CAD = egger_int_p)],
  by = c("Weight_Filter", "Arm", "Cluster", "Subset")
)
res2_cmp[, `:=`(Z_diff = (beta_AAA - beta_CAD) / sqrt(se_AAA^2 + se_CAD^2))]
res2_cmp[, P_diff := 2 * pnorm(-abs(Z_diff))]
fwrite(res2_cmp, file.path(out_dir, "Res2_Mahajan2018_noUKBB_AAA_vs_CAD.tsv"), sep = "\t")

# ==============================================================================
# PART 2 (Res3): 分簇逐一校正 BMI / ApoB / DBP / SBP 的 MVMR（含 Sanderson-Windmeijer 条件 F）
# ==============================================================================
message("\n=== PART 2: Running Cluster-by-Cluster Pleiotropy-Adjusted MVMR (Res3) ===")
search_roots <- unique(c("~/CAD", path.expand("~/slsdsc_work")))
all_files <- unlist(lapply(search_roots, function(rt) if (dir.exists(rt)) list.files(rt, recursive = TRUE, full.names = TRUE) else character(0)))
cand_files <- all_files[!grepl("\\.sumstats\\.gz$|/ldsc/|/scRNA/|/ref/|/plink|\\.log$|\\.rds$|/glycemic_ext/", all_files)]
cand_files <- cand_files[file.info(cand_files)$size > 5e6 & !is.na(file.info(cand_files)$size)]
pick_cov <- function(pat) { h <- cand_files[grepl(pat, basename(cand_files), ignore.case = TRUE)]; if (length(h) == 0L) NA_character_ else h[which.max(file.info(h)$size)] }

cov_paths <- list(
  BMI  = file.path(raw_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz"),
  ApoB = pick_cov("GCST90449370|EST_ApoB|ApoB.*tsv|ApoB.*gz"),
  DBP  = path.expand("~/slsdsc_work/raw/GCST90310295.h.tsv.gz"),
  SBP  = path.expand("~/slsdsc_work/raw/GCST90310294.h.tsv.gz")
)
cov_dt <- data.table(Covariate = names(cov_paths), Path = unlist(cov_paths), Exists = file.exists(unlist(cov_paths)))
fwrite(cov_dt, file.path(out_dir, "Detected_Covariate_GWAS_Paths.tsv"), sep = "\t")
cov_paths <- cov_paths[cov_dt$Exists]

extract_cov_gws_clumped <- function(filepath, tag) {
  message("  Clumping GWS IVs for covariate: ", tag)
  hdr <- names(fread(filepath, nrows = 0))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  c_snp <- pick(c("rsid", "hm_rsid", "snp", "variant", "variant_id"))
  c_chr <- pick(c("chromosome", "chr", "hm_chrom"))
  c_p   <- pick(c("p_value", "p", "pval", "pvalue"))
  dt <- fread(filepath, select = na.omit(unique(c(c_snp, c_chr, c_p))))
  setnames(dt, old = c(c_snp, c_chr, c_p), new = c("SNP", "CHR", "P"))
  dt[, `:=`(CHR = suppressWarnings(as.integer(CHR)), P = as.numeric(P))]
  gws <- dt[CHR %in% 1:22 & !is.na(SNP) & nzchar(SNP) & is.finite(P) & P < 5e-8][order(P)][!duplicated(SNP)]
  td <- tempfile(paste0("cov_", tag, "_")); dir.create(td)
  kept <- character(0)
  for (chr in sort(unique(gws$CHR))) {
    sub <- gws[CHR == chr, .(ID = SNP, P = P)]
    in_f <- file.path(td, sprintf("c%d.txt", chr)); out_p <- file.path(td, sprintf("c%d_out", chr))
    fwrite(sub, in_f, sep = "\t")
    system(sprintf("%s --bfile %s --clump %s --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000 --out %s",
                   shQuote(plink_bin), shQuote(file.path(plink_dir, sprintf("1000G.EUR.QC.%d", chr))),
                   shQuote(in_f), shQuote(out_p)), ignore.stdout = TRUE, ignore.stderr = TRUE)
    cf <- paste0(out_p, ".clumps")
    if (file.exists(cf) && file.info(cf)$size > 0) {
      cl <- fread(cf); id_col <- intersect(c("ID", "SNP"), names(cl))[1]
      kept <- c(kept, as.character(cl[[id_col]]))
    }
  }
  unlink(td, recursive = TRUE)
  message(sprintf("    %s: %d independent GWS IVs", tag, length(kept)))
  gws[SNP %in% kept, .(SNP, CHR, P)]
}

library(data.table)
suppressPackageStartupMessages({
  library(coloc)
  has_hypr <- requireNamespace("hyprcoloc", quietly = TRUE)
})

raw_dir   <- "~/CAD/raw"
p0_dir    <- path.expand("~/slsdsc_work/p0_results")
out_dir   <- file.path(p0_dir, "glycemic_ext")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
plink_bin <- path.expand("~/slsdsc_work/plink2_mac_arm64_20261107/plink2")

path_dt <- fread(file.path(out_dir, "Detected_Outcome_GWAS_Paths.tsv"))
outcome_paths <- setNames(path_dt$Path, path_dt$Outcome)

if (!exists("bim_full")) {
  message("Loading 1000G EUR bim (chr1-22)...")
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg)]
  }))
}
bim_pos <- bim_full[!duplicated(paste(CHR, BP))]

# ==============================================================================
# 1. 探测并打印 4 个 MVMR 协变量真实路径与表头
# ==============================================================================
search_roots <- unique(c("~/CAD", path.expand("~/slsdsc_work")))
all_files <- unlist(lapply(search_roots, function(rt) if (dir.exists(rt)) list.files(rt, recursive = TRUE, full.names = TRUE) else character(0)))
cand_files <- all_files[!grepl("\\.sumstats\\.gz$|/ldsc/|/scRNA/|/ref/|/plink|\\.log$|\\.rds$|/glycemic_ext/", all_files)]
cand_files <- cand_files[file.info(cand_files)$size > 5e6 & !is.na(file.info(cand_files)$size)]
pick_cov <- function(pat) { h <- cand_files[grepl(pat, basename(cand_files), ignore.case = TRUE)]; if (length(h) == 0L) NA_character_ else h[which.max(file.info(h)$size)] }

cov_paths <- list(
  BMI  = file.path(raw_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz"),
  ApoB = pick_cov("GCST90449370|EST_ApoB|ApoB.*tsv|ApoB.*gz"),
  DBP  = path.expand("~/slsdsc_work/raw/GCST90310295.h.tsv.gz"),
  SBP  = path.expand("~/slsdsc_work/raw/GCST90310294.h.tsv.gz")
)
cov_dt <- data.table(Covariate = names(cov_paths), Path = unlist(cov_paths), Exists = file.exists(unlist(cov_paths)))
fwrite(cov_dt, file.path(out_dir, "Detected_Covariate_GWAS_Paths.tsv"), sep = "\t")
cov_paths <- cov_paths[cov_dt$Exists]

cov_hdr_lines <- vapply(names(cov_paths), function(cn) {
  sprintf("[%s] %s: %s", cn, basename(cov_paths[[cn]]),
          paste(names(fread(cov_paths[[cn]], nrows = 0)), collapse = ", "))
}, character(1))
writeLines(cov_hdr_lines, file.path(out_dir, "Detected_Covariate_Headers.txt"))
cat("=== Detected Covariate Headers ===\n")
cat(cov_hdr_lines, sep = "\n")

# ==============================================================================
# 2. 全兼容工具读取器（兼容无 rsID 坐标映射、LOG10P/mlogp、OR->logOR、CI 还原 SE）
# ==============================================================================
read_gwas_snps <- function(filepath, target_snps, target_pos_dt = NULL) {
  hdr <- names(fread(filepath, nrows = 0))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  snp_cands <- c("rsid", "rsids", "hm_rsid", "snp", "variant", "variant_id", "markername", "id")
  c_snps <- hdr[tolower(hdr) %in% snp_cands]
  c_chr  <- pick(c("chromosome", "chrom", "#chrom", "chr", "hm_chrom"))
  c_bp   <- pick(c("base_pair_location", "pos", "bp", "genpos", "position", "hm_pos"))
  c_ea   <- pick(c("hm_effect_allele", "effect_allele", "a1", "ea", "alt", "allele1", "tested_allele"))
  c_nea  <- pick(c("hm_other_allele", "other_allele", "non_effect_allele", "a2", "nea", "ref", "allele0", "allele2"))
  c_b    <- pick(c("hm_beta", "beta", "b", "effect", "effectsize", "log_odds", "logor"))
  c_or   <- pick(c("hm_odds_ratio", "odds_ratio", "or"))
  c_se   <- pick(c("standard_error", "se", "sebeta", "stderr", "effectsize_sd"))
  c_lo   <- pick(c("ci_lower", "hm_ci_lower"))
  c_hi   <- pick(c("ci_upper", "hm_ci_upper"))
  c_p    <- pick(c("p_value", "pval", "p", "pvalue", "p_bolt_lmm"))
  c_mlp  <- pick(c("neg_log_10_p_value", "log10p", "mlogp", "minus_log10_p"))
  c_eaf  <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "af_alt", "eaf", "af", "a1freq", "freq_tested_allele_in_hrs"))
  
  use_or <- is.na(c_b) && !is.na(c_or)
  if (use_or) c_b <- c_or
  if (is.na(c_ea) || is.na(c_nea) || is.na(c_b)) {
    stop(sprintf("文件 %s 缺少 EA/NEA/BETA 列，表头：%s", basename(filepath), paste(hdr, collapse = ", ")))
  }
  
  sel <- na.omit(unique(c(c_snps, c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_lo, c_hi, c_p, c_mlp, c_eaf)))
  dt <- fread(filepath, select = sel)
  setnames(dt, old = c(c_ea, c_nea, c_b), new = c("EA", "NEA", "BETA_raw"))
  if (!is.na(c_se))  setnames(dt, c_se,  "SE_raw")  else dt[, SE_raw := NA_real_]
  if (!is.na(c_lo))  setnames(dt, c_lo,  "CI_lo")   else dt[, CI_lo := NA_real_]
  if (!is.na(c_hi))  setnames(dt, c_hi,  "CI_hi")   else dt[, CI_hi := NA_real_]
  if (!is.na(c_p))   setnames(dt, c_p,   "P_raw")   else dt[, P_raw := NA_real_]
  if (!is.na(c_mlp)) setnames(dt, c_mlp, "MLP_raw") else dt[, MLP_raw := NA_real_]
  if (!is.na(c_eaf)) setnames(dt, c_eaf, "EAF_raw") else dt[, EAF_raw := NA_real_]
  if (!is.na(c_chr)) setnames(dt, c_chr, "CHR_raw")
  if (!is.na(c_bp))  setnames(dt, c_bp,  "BP_raw")
  
  matched <- data.table()
  for (sc in c_snps) {
    if (!(sc %in% names(dt))) next
    s_vec <- sub(",.*$", "", as.character(dt[[sc]]))
    idx <- which(s_vec %in% target_snps)
    if (length(idx) >= 20L) {
      matched <- copy(dt[idx]); matched[, SNP := s_vec[idx]]; break
    }
  }
  if (nrow(matched) < 20L && !is.null(target_pos_dt) && all(c("CHR_raw", "BP_raw") %in% names(dt))) {
    if ("SNP" %in% names(dt)) dt[, SNP := NULL]
    dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR_raw), ignore.case = TRUE))),
              BP  = suppressWarnings(as.integer(BP_raw)))]
    matched <- merge(dt[CHR %in% 1:22 & !is.na(BP)], target_pos_dt, by = c("CHR", "BP"))
  }
  
  matched[, `:=`(
    EA   = toupper(as.character(EA)),
    NEA  = toupper(as.character(NEA)),
    BETA = if (use_or) suppressWarnings(log(as.numeric(BETA_raw))) else suppressWarnings(as.numeric(BETA_raw)),
    SE   = suppressWarnings(as.numeric(SE_raw)),
    P    = suppressWarnings(as.numeric(P_raw)),
    MLP  = suppressWarnings(as.numeric(MLP_raw)),
    EAF  = suppressWarnings(as.numeric(EAF_raw)),
    CI_lo = suppressWarnings(as.numeric(CI_lo)),
    CI_hi = suppressWarnings(as.numeric(CI_hi))
  )]
  matched[!is.finite(P) & is.finite(MLP), P := 10^(-MLP)]
  
  need_se <- !is.finite(matched$SE) | matched$SE <= 0
  if (any(need_se)) {
    if (use_or) {
      ok_ci <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_lo > 0 & matched$CI_hi > matched$CI_lo
      matched[ok_ci, SE := (log(CI_hi) - log(CI_lo)) / (2 * qnorm(0.975))]
    } else {
      ok_ci <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_hi > matched$CI_lo
      matched[ok_ci, SE := (CI_hi - CI_lo) / (2 * qnorm(0.975))]
    }
    need_se2 <- (!is.finite(matched$SE) | matched$SE <= 0) & is.finite(matched$BETA) & abs(matched$BETA) > 0 & is.finite(matched$P) & matched$P > 0 & matched$P < 1
    matched[need_se2, SE := abs(BETA / qnorm(P / 2, lower.tail = FALSE))]
  }
  
  matched <- matched[is.finite(BETA) & is.finite(SE) & SE > 0 & !is.na(EA) & !is.na(NEA)]
  matched[!is.finite(P), P := 2 * pnorm(-abs(BETA / SE))]
  matched <- matched[order(P)][!duplicated(SNP)]
  message(sprintf("  [%s] matched %d / %d SNPs (median SE = %.4f)", basename(filepath), nrow(matched), length(target_snps), median(matched$SE)))
  matched[, .(SNP, EA, NEA, BETA, SE, P, EAF)]
}

# 防御版协变量 GWS 聚并函数（无 NA setnames；支持无 rsID 坐标映射 + LOG10P）
extract_cov_gws_clumped <- function(filepath, tag) {
  message("  Clumping GWS IVs for covariate: ", tag)
  hdr <- names(fread(filepath, nrows = 0))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  c_snp <- pick(c("rsid", "hm_rsid", "rsids", "snp", "variant", "variant_id", "id"))
  c_chr <- pick(c("chromosome", "chr", "chrom", "#chrom", "hm_chrom"))
  c_bp  <- pick(c("base_pair_location", "pos", "bp", "genpos", "position", "hm_pos"))
  c_p   <- pick(c("p_value", "p", "pval", "pvalue", "p_bolt_lmm"))
  c_mlp <- pick(c("neg_log_10_p_value", "log10p", "mlogp", "minus_log10_p"))
  c_b   <- pick(c("hm_beta", "beta", "b", "effect"))
  c_se  <- pick(c("standard_error", "se", "sebeta", "stderr"))
  
  if (is.na(c_chr) || (is.na(c_p) && is.na(c_mlp) && (is.na(c_b) || is.na(c_se)))) {
    stop(sprintf("协变量 %s (%s) 缺少染色体或 P 值列！表头：%s", tag, basename(filepath), paste(hdr, collapse = ", ")))
  }
  
  sel <- na.omit(unique(c(c_snp, c_chr, c_bp, c_p, c_mlp, c_b, c_se)))
  dt <- fread(filepath, select = sel)
  setnames(dt, c_chr, "CHR")
  if (!is.na(c_snp)) setnames(dt, c_snp, "SNP") else dt[, SNP := NA_character_]
  if (!is.na(c_bp))  setnames(dt, c_bp,  "BP")  else dt[, BP := NA_integer_]
  if (!is.na(c_p))   setnames(dt, c_p,   "P")   else dt[, P := NA_real_]
  if (!is.na(c_mlp)) {
    setnames(dt, c_mlp, "MLP")
    dt[, P := fifelse(is.finite(as.numeric(P)), as.numeric(P), 10^(-as.numeric(MLP)))]
  } else {
    dt[, P := suppressWarnings(as.numeric(P))]
  }
  if (all(is.na(dt$P)) && !is.na(c_b) && !is.na(c_se)) {
    dt[, P := 2 * pnorm(-abs(as.numeric(get(c_b)) / as.numeric(get(c_se))))]
  }
  
  dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR), ignore.case = TRUE))),
            BP  = suppressWarnings(as.integer(BP)))]
  gws <- dt[CHR %in% 1:22 & is.finite(P) & P < 5e-8]
  if (nrow(gws) == 0L) return(data.table(SNP = character(0), CHR = integer(0), P = numeric(0)))
  
  # 检查 SNP 是否为 1000G rsID；若缺失或命中极少则通过 (CHR, BP) 映射到 1000G bim
  gws[, SNP := sub(",.*$", "", as.character(SNP))]
  in_bim <- !is.na(gws$SNP) & (gws$SNP %in% bim_full$SNP_1kg)
  if (mean(in_bim) < 0.2 && any(!is.na(gws$BP))) {
    message("    -> Mapping ", tag, " GWS variants to 1000G rsIDs via GRCh37 (CHR, BP)...")
    gws[, SNP := NULL]
    gws <- merge(gws[!is.na(BP)], bim_pos[, .(CHR, BP, SNP = SNP_1kg)], by = c("CHR", "BP"))
  } else {
    gws <- gws[in_bim]
  }
  gws <- gws[order(P)][!duplicated(SNP)]
  
  td <- tempfile(paste0("cov_", tag, "_")); dir.create(td)
  kept <- character(0)
  for (chr in sort(unique(gws$CHR))) {
    sub <- gws[CHR == chr, .(ID = SNP, P = P)]
    in_f <- file.path(td, sprintf("c%d.txt", chr)); out_p <- file.path(td, sprintf("c%d_out", chr))
    fwrite(sub, in_f, sep = "\t")
    system(sprintf("%s --bfile %s --clump %s --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000 --out %s",
                   shQuote(plink_bin), shQuote(file.path(plink_dir, sprintf("1000G.EUR.QC.%d", chr))),
                   shQuote(in_f), shQuote(out_p)), ignore.stdout = TRUE, ignore.stderr = TRUE)
    cf <- paste0(out_p, ".clumps")
    if (file.exists(cf) && file.info(cf)$size > 0) {
      cl <- fread(cf); id_col <- intersect(c("ID", "SNP"), names(cl))[1]
      kept <- c(kept, as.character(cl[[id_col]]))
    }
  }
  unlink(td, recursive = TRUE)
  message(sprintf("    %s: %d independent GWS IVs", tag, length(kept)))
  gws[SNP %in% kept, .(SNP, CHR, P)]
}

# ==============================================================================
# PART 2 (Res3): 分簇逐一校正 BMI / ApoB / DBP / SBP 的 MVMR（含 Sanderson-Windmeijer 条件 F）
# ==============================================================================
message("\n=== PART 2: Running Cluster-by-Cluster Pleiotropy-Adjusted MVMR (Res3) ===")
suz_mah_all <- fread(file.path(out_dir, "Suzuki_Mahajan2018_noUKBB_Clumped_IVs.tsv"))

cov_ivs_list <- lapply(names(cov_paths), function(cn) extract_cov_gws_clumped(cov_paths[[cn]], cn))
names(cov_ivs_list) <- names(cov_paths)

union_mvmr_snps <- unique(c(suz_mah_all$Index_SNV, unlist(lapply(cov_ivs_list, `[[`, "SNP"))))
union_pos_dt    <- bim_full[SNP_1kg %in% union_mvmr_snps, .(CHR, BP, SNP = SNP_1kg)][!duplicated(paste(CHR, BP))]
message(sprintf("MVMR union SNP pool: %d variants. Loading covariate, T2D, and 6 outcome stats...", length(union_mvmr_snps)))


suppressPackageStartupMessages({
  library(coloc)
  has_hypr <- requireNamespace("hyprcoloc", quietly = TRUE)
})

raw_dir   <- "~/CAD/raw"
p0_dir    <- path.expand("~/slsdsc_work/p0_results")
out_dir   <- file.path(p0_dir, "glycemic_ext")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
plink_bin <- path.expand("~/slsdsc_work/plink2_mac_arm64_20261107/plink2")

path_dt <- fread(file.path(out_dir, "Detected_Outcome_GWAS_Paths.tsv"))
outcome_paths <- setNames(path_dt$Path, path_dt$Outcome)

if (!exists("bim_full")) {
  message("Loading 1000G EUR bim (chr1-22)...")
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg)]
  }))
}
bim_pos <- bim_full[!duplicated(paste(CHR, BP))]

# ==============================================================================
# 1. 探测协变量文件（若本地存在 EstBB ApoB GCST90449370 则优先于 deCODE APOB）
# ==============================================================================
search_roots <- unique(c("~/CAD", path.expand("~/slsdsc_work")))
all_files <- unlist(lapply(search_roots, function(rt) if (dir.exists(rt)) list.files(rt, recursive = TRUE, full.names = TRUE) else character(0)))
cand_files <- all_files[!grepl("\\.sumstats\\.gz$|/ldsc/|/scRNA/|/ref/|/plink|\\.log$|\\.rds$|/glycemic_ext/", all_files)]
cand_files <- cand_files[file.info(cand_files)$size > 5e6 & !is.na(file.info(cand_files)$size)]
pick_cov <- function(pat, exclude = "^$") {
  h <- cand_files[grepl(pat, basename(cand_files), ignore.case = TRUE) & !grepl(exclude, basename(cand_files), ignore.case = TRUE)]
  if (length(h) == 0L) NA_character_ else h[which.max(file.info(h)$size)]
}

apob_estbb <- pick_cov("GCST90449370|EST_ApoB|ApoB_EUR|Meta.*ApoB", exclude = "2797_56")
apob_file  <- if (!is.na(apob_estbb)) apob_estbb else pick_cov("2797_56_APOB|ApoB")

cov_paths <- list(
  BMI  = file.path(raw_dir, "Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt.gz"),
  ApoB = apob_file,
  DBP  = path.expand("~/slsdsc_work/raw/GCST90310295.h.tsv.gz"),
  SBP  = path.expand("~/slsdsc_work/raw/GCST90310294.h.tsv.gz")
)
cov_dt <- data.table(Covariate = names(cov_paths), Path = unlist(cov_paths), Exists = file.exists(unlist(cov_paths)))
fwrite(cov_dt, file.path(out_dir, "Detected_Covariate_GWAS_Paths.tsv"), sep = "\t")
cov_paths <- cov_paths[cov_dt$Exists]

cov_hdr_lines <- vapply(names(cov_paths), function(cn) {
  sprintf("[%s] %s: %s", cn, basename(cov_paths[[cn]]),
          paste(names(fread(cov_paths[[cn]], nrows = 0)), collapse = ", "))
}, character(1))
writeLines(cov_hdr_lines, file.path(out_dir, "Detected_Covariate_Headers.txt"))
cat("=== Final Covariate Files & Headers ===\n")
cat(cov_hdr_lines, sep = "\n")

# ==============================================================================
# 2. 完整兼容版读取器（新增驼峰 effectAllele/otherAllele/minus_log10_pval/ImpMAF）
# ==============================================================================
read_gwas_snps <- function(filepath, target_snps, target_pos_dt = NULL) {
  hdr <- names(fread(filepath, nrows = 0))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  snp_cands <- c("rsid", "rsids", "hm_rsid", "snp", "variant", "variant_id", "markername", "id")
  c_snps <- hdr[tolower(hdr) %in% snp_cands]
  c_chr  <- pick(c("chromosome", "chrom", "#chrom", "chr", "hm_chrom"))
  c_bp   <- pick(c("base_pair_location", "pos", "bp", "genpos", "position", "hm_pos"))
  c_ea   <- pick(c("hm_effect_allele", "effect_allele", "effectallele", "a1", "ea", "alt", "allele1", "tested_allele", "risk_allele"))
  c_nea  <- pick(c("hm_other_allele", "other_allele", "otherallele", "non_effect_allele", "noneffect_allele", "a2", "nea", "oa", "ref", "allele0", "allele2"))
  c_b    <- pick(c("hm_beta", "beta", "b", "effect", "effectsize", "effect_size", "log_odds", "logor"))
  c_or   <- pick(c("hm_odds_ratio", "odds_ratio", "or"))
  c_se   <- pick(c("standard_error", "se", "sebeta", "se_beta", "stderr", "effectsize_sd"))
  c_lo   <- pick(c("ci_lower", "hm_ci_lower"))
  c_hi   <- pick(c("ci_upper", "hm_ci_upper"))
  c_p    <- pick(c("p_value", "pval", "p", "pvalue", "p_bolt_lmm"))
  c_mlp  <- pick(c("neg_log_10_p_value", "log10p", "mlogp", "minus_log10_p", "minus_log10_pval"))
  c_eaf  <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "af_alt", "eaf", "af", "a1freq", "impmaf", "freq_tested_allele_in_hrs"))
  
  use_or <- is.na(c_b) && !is.na(c_or)
  if (use_or) c_b <- c_or
  if (is.na(c_ea) || is.na(c_nea) || is.na(c_b)) {
    stop(sprintf("文件 %s 缺少 EA/NEA/BETA 列，表头：%s", basename(filepath), paste(hdr, collapse = ", ")))
  }
  
  sel <- na.omit(unique(c(c_snps, c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_lo, c_hi, c_p, c_mlp, c_eaf)))
  dt <- fread(filepath, select = sel)
  setnames(dt, old = c(c_ea, c_nea, c_b), new = c("EA", "NEA", "BETA_raw"))
  if (!is.na(c_se))  setnames(dt, c_se,  "SE_raw")  else dt[, SE_raw := NA_real_]
  if (!is.na(c_lo))  setnames(dt, c_lo,  "CI_lo")   else dt[, CI_lo := NA_real_]
  if (!is.na(c_hi))  setnames(dt, c_hi,  "CI_hi")   else dt[, CI_hi := NA_real_]
  if (!is.na(c_p))   setnames(dt, c_p,   "P_raw")   else dt[, P_raw := NA_real_]
  if (!is.na(c_mlp)) setnames(dt, c_mlp, "MLP_raw") else dt[, MLP_raw := NA_real_]
  if (!is.na(c_eaf)) setnames(dt, c_eaf, "EAF_raw") else dt[, EAF_raw := NA_real_]
  if (!is.na(c_chr)) setnames(dt, c_chr, "CHR_raw")
  if (!is.na(c_bp))  setnames(dt, c_bp,  "BP_raw")
  
  matched <- data.table()
  for (sc in c_snps) {
    if (!(sc %in% names(dt))) next
    s_vec <- sub(",.*$", "", as.character(dt[[sc]]))
    idx <- which(s_vec %in% target_snps)
    if (length(idx) >= 20L) {
      matched <- copy(dt[idx]); matched[, SNP := s_vec[idx]]; break
    }
  }
  if (nrow(matched) < 20L && !is.null(target_pos_dt) && all(c("CHR_raw", "BP_raw") %in% names(dt))) {
    if ("SNP" %in% names(dt)) dt[, SNP := NULL]
    dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR_raw), ignore.case = TRUE))),
              BP  = suppressWarnings(as.integer(BP_raw)))]
    matched <- merge(dt[CHR %in% 1:22 & !is.na(BP)], target_pos_dt, by = c("CHR", "BP"))
  }
  
  matched[, `:=`(
    EA   = toupper(as.character(EA)),
    NEA  = toupper(as.character(NEA)),
    BETA = if (use_or) suppressWarnings(log(as.numeric(BETA_raw))) else suppressWarnings(as.numeric(BETA_raw)),
    SE   = suppressWarnings(as.numeric(SE_raw)),
    P    = suppressWarnings(as.numeric(P_raw)),
    MLP  = suppressWarnings(as.numeric(MLP_raw)),
    EAF  = suppressWarnings(as.numeric(EAF_raw)),
    CI_lo = suppressWarnings(as.numeric(CI_lo)),
    CI_hi = suppressWarnings(as.numeric(CI_hi))
  )]
  matched[!is.finite(P) & is.finite(MLP), P := 10^(-MLP)]
  
  need_se <- !is.finite(matched$SE) | matched$SE <= 0
  if (any(need_se)) {
    if (use_or) {
      ok_ci <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_lo > 0 & matched$CI_hi > matched$CI_lo
      matched[ok_ci, SE := (log(CI_hi) - log(CI_lo)) / (2 * qnorm(0.975))]
    } else {
      ok_ci <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_hi > matched$CI_lo
      matched[ok_ci, SE := (CI_hi - CI_lo) / (2 * qnorm(0.975))]
    }
    need_se2 <- (!is.finite(matched$SE) | matched$SE <= 0) & is.finite(matched$BETA) & abs(matched$BETA) > 0 & is.finite(matched$P) & matched$P > 0 & matched$P < 1
    matched[need_se2, SE := abs(BETA / qnorm(P / 2, lower.tail = FALSE))]
  }
  
  matched <- matched[is.finite(BETA) & is.finite(SE) & SE > 0 & !is.na(EA) & !is.na(NEA)]
  matched[!is.finite(P), P := 2 * pnorm(-abs(BETA / SE))]
  matched <- matched[order(P)][!duplicated(SNP)]
  message(sprintf("  [%s] matched %d / %d SNPs (median SE = %.4f)", basename(filepath), nrow(matched), length(target_snps), median(matched$SE)))
  matched[, .(SNP, EA, NEA, BETA, SE, P, EAF)]
}

extract_cov_gws_clumped <- function(filepath, tag) {
  message("  Clumping GWS IVs for covariate: ", tag, " (", basename(filepath), ")")
  hdr <- names(fread(filepath, nrows = 0))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  c_snp <- pick(c("rsid", "hm_rsid", "rsids", "snp", "variant", "variant_id", "id"))
  c_chr <- pick(c("chromosome", "chr", "chrom", "#chrom", "hm_chrom"))
  c_bp  <- pick(c("base_pair_location", "pos", "bp", "genpos", "position", "hm_pos"))
  c_p   <- pick(c("p_value", "p", "pval", "pvalue", "p_bolt_lmm"))
  c_mlp <- pick(c("neg_log_10_p_value", "log10p", "mlogp", "minus_log10_p", "minus_log10_pval"))
  sel <- na.omit(unique(c(c_snp, c_chr, c_bp, c_p, c_mlp)))
  dt <- fread(filepath, select = sel)
  setnames(dt, c_chr, "CHR")
  if (!is.na(c_snp)) setnames(dt, c_snp, "SNP") else dt[, SNP := NA_character_]
  if (!is.na(c_bp))  setnames(dt, c_bp,  "BP")  else dt[, BP := NA_integer_]
  if (!is.na(c_p))   setnames(dt, c_p,   "P")   else dt[, P := NA_real_]
  if (!is.na(c_mlp)) {
    setnames(dt, c_mlp, "MLP")
    dt[, P := fifelse(is.finite(suppressWarnings(as.numeric(P))), suppressWarnings(as.numeric(P)), 10^(-suppressWarnings(as.numeric(MLP))))]
  } else {
    dt[, P := suppressWarnings(as.numeric(P))]
  }
  dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR), ignore.case = TRUE))),
            BP  = suppressWarnings(as.integer(BP)))]
  gws <- dt[CHR %in% 1:22 & is.finite(P) & P < 5e-8]
  gws[, SNP := sub(",.*$", "", as.character(SNP))]
  in_bim <- !is.na(gws$SNP) & (gws$SNP %in% bim_full$SNP_1kg)
  if (mean(in_bim) < 0.2 && any(!is.na(gws$BP))) {
    gws[, SNP := NULL]
    gws <- merge(gws[!is.na(BP)], bim_pos[, .(CHR, BP, SNP = SNP_1kg)], by = c("CHR", "BP"))
  } else {
    gws <- gws[in_bim]
  }
  gws <- gws[order(P)][!duplicated(SNP)]
  td <- tempfile(paste0("cov_", tag, "_")); dir.create(td)
  kept <- character(0)
  for (chr in sort(unique(gws$CHR))) {
    sub <- gws[CHR == chr, .(ID = SNP, P = P)]
    in_f <- file.path(td, sprintf("c%d.txt", chr)); out_p <- file.path(td, sprintf("c%d_out", chr))
    fwrite(sub, in_f, sep = "\t")
    system(sprintf("%s --bfile %s --clump %s --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000 --out %s",
                   shQuote(plink_bin), shQuote(file.path(plink_dir, sprintf("1000G.EUR.QC.%d", chr))),
                   shQuote(in_f), shQuote(out_p)), ignore.stdout = TRUE, ignore.stderr = TRUE)
    cf <- paste0(out_p, ".clumps")
    if (file.exists(cf) && file.info(cf)$size > 0) {
      cl <- fread(cf); id_col <- intersect(c("ID", "SNP"), names(cl))[1]
      kept <- c(kept, as.character(cl[[id_col]]))
    }
  }
  unlink(td, recursive = TRUE)
  message(sprintf("    %s: %d independent GWS IVs", tag, length(kept)))
  gws[SNP %in% kept, .(SNP, CHR, P)]
}

# ==============================================================================
# PART 2 (Res3): 复用已有 cov_ivs_list（若 ApoB 切到 EstBB 则仅重聚 ApoB）并完成 MVMR
# ==============================================================================
message("\n=== PART 2: Completing Cluster-by-Cluster Pleiotropy-Adjusted MVMR (Res3) ===")
suz_mah_all <- fread(file.path(out_dir, "Suzuki_Mahajan2018_noUKBB_Clumped_IVs.tsv"))

if (!exists("cov_ivs_list") || !all(names(cov_paths) %in% names(cov_ivs_list))) {
  cov_ivs_list <- lapply(names(cov_paths), function(cn) extract_cov_gws_clumped(cov_paths[[cn]], cn))
  names(cov_ivs_list) <- names(cov_paths)
} else if (!is.na(apob_estbb)) {
  message("  Found EstBB ApoB (", basename(apob_estbb), ") -> re-clumping ApoB only...")
  cov_ivs_list[["ApoB"]] <- extract_cov_gws_clumped(cov_paths[["ApoB"]], "ApoB")
} else {
  message("  Reusing already-clumped cov_ivs_list from memory: ",
          paste(sprintf("%s=%d", names(cov_ivs_list), sapply(cov_ivs_list, nrow)), collapse = ", "))
}

union_mvmr_snps <- unique(c(suz_mah_all$Index_SNV, unlist(lapply(cov_ivs_list, `[[`, "SNP"))))
union_pos_dt    <- bim_full[SNP_1kg %in% union_mvmr_snps, .(CHR, BP, SNP = SNP_1kg)][!duplicated(paste(CHR, BP))]
message(sprintf("MVMR union SNP pool: %d variants. Loading covariate, T2D, and 6 outcome stats...", length(union_mvmr_snps)))

cov_stats <- lapply(names(cov_paths), function(cn) read_gwas_snps(cov_paths[[cn]], union_mvmr_snps, union_pos_dt))
names(cov_stats) <- names(cov_paths)

mah_zip   <- file.path(raw_dir, "Mahajan.NatGenet2018b.T2D-noUKBB.European.zip")
mah_entry <- unzip(mah_zip, list = TRUE)$Name
mah_entry <- mah_entry[grepl("\\.txt$|\\.tsv$", mah_entry) & !grepl("^__MACOSX", mah_entry)][1]

# 1. 仅给 read_gwas_snps 补入 "chromsome" 与 "noneffectallele" 两个别名
read_gwas_snps <- function(filepath, target_snps, target_pos_dt = NULL) {
  hdr <- names(fread(filepath, nrows = 0))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  snp_cands <- c("rsid", "rsids", "hm_rsid", "snp", "variant", "variant_id", "markername", "id")
  c_snps <- hdr[tolower(hdr) %in% snp_cands]
  c_chr  <- pick(c("chromosome", "chromsome", "chrom", "#chrom", "chr", "hm_chrom"))
  c_bp   <- pick(c("base_pair_location", "pos", "bp", "genpos", "position", "hm_pos"))
  c_ea   <- pick(c("hm_effect_allele", "effect_allele", "effectallele", "a1", "ea", "alt", "allele1", "tested_allele", "risk_allele"))
  c_nea  <- pick(c("hm_other_allele", "other_allele", "otherallele", "non_effect_allele", "noneffect_allele", "noneffectallele", "a2", "nea", "oa", "ref", "allele0", "allele2"))
  c_b    <- pick(c("hm_beta", "beta", "b", "effect", "effectsize", "effect_size", "log_odds", "logor"))
  c_or   <- pick(c("hm_odds_ratio", "odds_ratio", "or"))
  c_se   <- pick(c("standard_error", "se", "sebeta", "se_beta", "stderr", "effectsize_sd"))
  c_lo   <- pick(c("ci_lower", "hm_ci_lower"))
  c_hi   <- pick(c("ci_upper", "hm_ci_upper"))
  c_p    <- pick(c("p_value", "pval", "p", "pvalue", "p_bolt_lmm"))
  c_mlp  <- pick(c("neg_log_10_p_value", "log10p", "mlogp", "minus_log10_p", "minus_log10_pval"))
  c_eaf  <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "af_alt", "eaf", "af", "a1freq", "impmaf", "freq_tested_allele_in_hrs"))
  
  use_or <- is.na(c_b) && !is.na(c_or)
  if (use_or) c_b <- c_or
  if (is.na(c_ea) || is.na(c_nea) || is.na(c_b)) {
    stop(sprintf("文件 %s 缺少 EA/NEA/BETA 列，表头：%s", basename(filepath), paste(hdr, collapse = ", ")))
  }
  
  sel <- na.omit(unique(c(c_snps, c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_lo, c_hi, c_p, c_mlp, c_eaf)))
  dt <- fread(filepath, select = sel)
  setnames(dt, old = c(c_ea, c_nea, c_b), new = c("EA", "NEA", "BETA_raw"))
  if (!is.na(c_se))  setnames(dt, c_se,  "SE_raw")  else dt[, SE_raw := NA_real_]
  if (!is.na(c_lo))  setnames(dt, c_lo,  "CI_lo")   else dt[, CI_lo := NA_real_]
  if (!is.na(c_hi))  setnames(dt, c_hi,  "CI_hi")   else dt[, CI_hi := NA_real_]
  if (!is.na(c_p))   setnames(dt, c_p,   "P_raw")   else dt[, P_raw := NA_real_]
  if (!is.na(c_mlp)) setnames(dt, c_mlp, "MLP_raw") else dt[, MLP_raw := NA_real_]
  if (!is.na(c_eaf)) setnames(dt, c_eaf, "EAF_raw") else dt[, EAF_raw := NA_real_]
  if (!is.na(c_chr)) setnames(dt, c_chr, "CHR_raw")
  if (!is.na(c_bp))  setnames(dt, c_bp,  "BP_raw")
  
  matched <- data.table()
  for (sc in c_snps) {
    if (!(sc %in% names(dt))) next
    s_vec <- sub(",.*$", "", as.character(dt[[sc]]))
    idx <- which(s_vec %in% target_snps)
    if (length(idx) >= 20L) {
      matched <- copy(dt[idx]); matched[, SNP := s_vec[idx]]; break
    }
  }
  if (nrow(matched) < 20L && !is.null(target_pos_dt) && all(c("CHR_raw", "BP_raw") %in% names(dt))) {
    if ("SNP" %in% names(dt)) dt[, SNP := NULL]
    dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR_raw), ignore.case = TRUE))),
              BP  = suppressWarnings(as.integer(BP_raw)))]
    matched <- merge(dt[CHR %in% 1:22 & !is.na(BP)], target_pos_dt, by = c("CHR", "BP"))
  }
  
  matched[, `:=`(
    EA   = toupper(as.character(EA)),
    NEA  = toupper(as.character(NEA)),
    BETA = if (use_or) suppressWarnings(log(as.numeric(BETA_raw))) else suppressWarnings(as.numeric(BETA_raw)),
    SE   = suppressWarnings(as.numeric(SE_raw)),
    P    = suppressWarnings(as.numeric(P_raw)),
    MLP  = suppressWarnings(as.numeric(MLP_raw)),
    EAF  = suppressWarnings(as.numeric(EAF_raw)),
    CI_lo = suppressWarnings(as.numeric(CI_lo)),
    CI_hi = suppressWarnings(as.numeric(CI_hi))
  )]
  matched[!is.finite(P) & is.finite(MLP), P := 10^(-MLP)]
  
  need_se <- !is.finite(matched$SE) | matched$SE <= 0
  if (any(need_se)) {
    if (use_or) {
      ok_ci <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_lo > 0 & matched$CI_hi > matched$CI_lo
      matched[ok_ci, SE := (log(CI_hi) - log(CI_lo)) / (2 * qnorm(0.975))]
    } else {
      ok_ci <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_hi > matched$CI_lo
      matched[ok_ci, SE := (CI_hi - CI_lo) / (2 * qnorm(0.975))]
    }
    need_se2 <- (!is.finite(matched$SE) | matched$SE <= 0) & is.finite(matched$BETA) & abs(matched$BETA) > 0 & is.finite(matched$P) & matched$P > 0 & matched$P < 1
    matched[need_se2, SE := abs(BETA / qnorm(P / 2, lower.tail = FALSE))]
  }
  
  matched <- matched[is.finite(BETA) & is.finite(SE) & SE > 0 & !is.na(EA) & !is.na(NEA)]
  matched[!is.finite(P), P := 2 * pnorm(-abs(BETA / SE))]
  matched <- matched[order(P)][!duplicated(SNP)]
  message(sprintf("  [%s] matched %d / %d SNPs (median SE = %.4f)", basename(filepath), nrow(matched), length(target_snps), median(matched$SE)))
  matched[, .(SNP, EA, NEA, BETA, SE, P, EAF)]
}

# 2. 接续读取 Suzuki T2D 联合池与 6 套结局，完成 Res3 (MVMR)
t2d_pool <- read_gwas_snps(suz_t2d_full_f, union_mvmr_snps, union_pos_dt)
t2d_src  <- basename(suz_t2d_full_f)

out_mvmr <- lapply(names(outcome_paths), function(nm) read_gwas_snps(outcome_paths[[nm]], union_mvmr_snps, union_pos_dt))
names(out_mvmr) <- names(outcome_paths)

is_pal <- function(a1, a2) (a1=="A"&a2=="T")|(a1=="T"&a2=="A")|(a1=="C"&a2=="G")|(a1=="G"&a2=="C")

align_to_ref <- function(ref_dt, add_dt, pfx) {
  m <- merge(ref_dt, add_dt, by = "SNP", suffixes = c("", "_add"))
  m[, al := fifelse(EA == EA_add & NEA == NEA_add, 1L, fifelse(EA == NEA_add & NEA == EA_add, -1L, 0L))]
  m <- m[al != 0L & !is_pal(EA, NEA)]
  m[, (paste0("b_", pfx))  := al * BETA_add]
  m[, (paste0("se_", pfx)) := SE_add]
  m[, c("EA_add", "NEA_add", "BETA_add", "SE_add", "P_add", "EAF_add", "al") := NULL]
  m
}

run_mvmr_sw <- function(B_exp, SE_exp, b_out, se_out) {
  L <- nrow(B_exp); K <- ncol(B_exp)
  if (L <= K + 1L) return(NULL)
  F_cond <- numeric(K)
  for (k in seq_len(K)) {
    y_k <- B_exp[, k]; s_yk <- SE_exp[, k]
    X_o <- B_exp[, -k, drop = FALSE]; S_o <- SE_exp[, -k, drop = FALSE]
    w_cur <- 1 / (s_yk^2); delta <- rep(0, K - 1L)
    for (it in 1:15) {
      XtW <- t(X_o) * rep(w_cur, each = K - 1L)
      delta_new <- tryCatch(as.numeric(solve(XtW %*% X_o, XtW %*% y_k)), error = function(e) delta)
      w_cur <- 1 / (s_yk^2 + as.numeric((S_o^2) %*% (delta_new^2)))
      if (max(abs(delta_new - delta)) < 1e-7) { delta <- delta_new; break }
      delta <- delta_new
    }
    resid_k <- y_k - as.numeric(X_o %*% delta)
    v_k <- s_yk^2 + as.numeric((S_o^2) %*% (delta^2))
    F_cond[k] <- sum((resid_k^2) / v_k) / (L - (K - 1L))
  }
  w_y <- 1 / (se_out^2); BtW <- t(B_exp) * rep(w_y, each = K)
  inv_info <- tryCatch(solve(BtW %*% B_exp), error = function(e) NULL)
  if (is.null(inv_info)) return(NULL)
  beta_hat <- as.numeric(inv_info %*% (BtW %*% b_out))
  Q_A <- sum(w_y * (b_out - as.numeric(B_exp %*% beta_hat))^2)
  Q_A_p <- pchisq(Q_A, df = L - K, lower.tail = FALSE)
  se_hat <- sqrt(diag(inv_info) * max(1, Q_A / (L - K)))
  list(n_ivs = L, K = K, beta1 = beta_hat[1], se1 = se_hat[1], p1 = 2 * pnorm(-abs(beta_hat[1] / se_hat[1])),
       F_cond_cluster = F_cond[1], F_cond_cov_min = min(F_cond[-1]), Q_A = Q_A, Q_A_p = Q_A_p)
}

prune_union_1mb <- function(snps_pri, snps_sec) {
  d <- union_pos_dt[SNP %in% unique(c(snps_pri, snps_sec))]
  d[, pri := fifelse(SNP %in% snps_pri, 1L, 2L)]
  d <- d[order(pri, CHR, BP)]
  keep <- logical(nrow(d))
  for (i in seq_len(nrow(d))) {
    prev <- which(keep)
    if (length(prev) == 0L) { keep[i] <- TRUE; next }
    sc <- d$CHR[prev] == d$CHR[i]
    if (!any(sc) || all(abs(d$BP[prev[sc]] - d$BP[i]) >= 1000000L)) keep[i] <- TRUE
  }
  d$SNP[keep]
}

target_clusters <- c("Beta cell +PI", "Beta cell -PI", "Residual glycaemic",
                     "Metabolic syndrome", "Body fat", "Obesity", "Lipodystrophy", "All_T2D_Pooled")
arms_cfg <- list(Discovery = c(AAA = "AAA_Disc", CAD = "CAD_Disc"),
                 MVP_EUR   = c(AAA = "AAA_MVP",  CAD = "CAD_MVP"),
                 FinnGen   = c(AAA = "AAA_FG",   CAD = "CAD_FG"))
cov_models <- c(as.list(names(cov_paths)), list(Joint_All = names(cov_paths)))
names(cov_models) <- c(names(cov_paths), "Joint_All")

mvmr_rows <- list()
# 1. 修复 align_to_ref：合并前先显式重命名 add_dt 列，避免 merge 后缀依赖冲突
align_to_ref <- function(ref_dt, add_dt, pfx) {
  add_sub <- add_dt[, .(SNP, EA_add = EA, NEA_add = NEA, BETA_add = BETA, SE_add = SE)]
  m <- merge(ref_dt, add_sub, by = "SNP")
  m[, al := fifelse(EA == EA_add & NEA == NEA_add, 1L, fifelse(EA == NEA_add & NEA == EA_add, -1L, 0L))]
  m <- m[al != 0L & !is_pal(EA, NEA)]
  m[, (paste0("b_", pfx))  := al * BETA_add]
  m[, (paste0("se_", pfx)) := SE_add]
  m[, c("EA_add", "NEA_add", "BETA_add", "SE_add", "al") := NULL]
  m
}

# 2. 直接续跑 PART 2 (Res3: 分簇逐一校正 BMI / ApoB / DBP / SBP 的 MVMR)
mvmr_rows <- list()
apob_src_lbl <- if ("ApoB" %in% names(cov_paths)) basename(cov_paths[["ApoB"]]) else NA_character_

for (cl_nm in target_clusters) {
  subsets <- if (cl_nm == "Beta cell +PI") c("Full", "Excl_TCF7L2") else "Full"
  for (ss in subsets) {
    cl_d <- suz_mah_all[Cluster == cl_nm]
    if (ss == "Excl_TCF7L2") cl_d <- cl_d[!(Chr == 10L & Pos_b37 >= 114000000L & Pos_b37 <= 115500000L)]
    cl_snps <- unique(cl_d$Index_SNV)
    cl_ref <- cl_d[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele,
                       BETA = as.numeric(EUR_Beta_T2D), SE = as.numeric(EUR_SE_T2D),
                       P = as.numeric(EUR_P_T2D), EAF = as.numeric(EUR_EAF))]
    cl_ref <- cl_ref[is.finite(BETA) & is.finite(SE) & SE > 0][!duplicated(SNP)]
    for (m_nm in names(cov_models)) {
      c_vec <- cov_models[[m_nm]]
      sec_snps <- unique(unlist(lapply(c_vec, function(cn) cov_ivs_list[[cn]]$SNP)))
      use_snps <- prune_union_1mb(cl_snps, sec_snps)
      t2d_base <- rbindlist(list(cl_ref[SNP %in% use_snps], t2d_pool[SNP %in% setdiff(use_snps, cl_ref$SNP)]), fill = TRUE)
      t2d_base <- t2d_base[is.finite(BETA) & is.finite(SE) & SE > 0][!duplicated(SNP)]
      dat <- copy(t2d_base[, .(SNP, EA, NEA, b_T2D = BETA, se_T2D = SE)])
      for (cn in c_vec) dat <- align_to_ref(dat, cov_stats[[cn]], cn)
      if (nrow(dat) <= length(c_vec) + 2L) next
      for (an in names(arms_cfg)) {
        for (dis in c("AAA", "CAD")) {
          d_out <- align_to_ref(dat, out_mvmr[[arms_cfg[[an]][[dis]]]], "OUT")
          if (nrow(d_out) <= length(c_vec) + 2L) next
          b_cols <- c("b_T2D", paste0("b_", c_vec)); se_cols <- c("se_T2D", paste0("se_", c_vec))
          res <- run_mvmr_sw(as.matrix(d_out[, ..b_cols]), as.matrix(d_out[, ..se_cols]), d_out$b_OUT, d_out$se_OUT)
          if (!is.null(res)) {
            mvmr_rows[[length(mvmr_rows) + 1L]] <- data.table(
              Arm = an, Cluster = cl_nm, Subset = ss, Covariate_Model = m_nm,
              ApoB_Source = apob_src_lbl, T2D_Pool_Source = t2d_src,
              Outcome = dis, n_ivs_total = res$n_ivs, n_cluster_ivs = sum(d_out$SNP %in% cl_snps),
              F_cond_cluster = res$F_cond_cluster, F_cond_cov_min = res$F_cond_cov_min,
              mvmr_beta = res$beta1, mvmr_se = res$se1, mvmr_or = exp(res$beta1),
              or_lo = exp(res$beta1 - 1.96 * res$se1), or_hi = exp(res$beta1 + 1.96 * res$se1),
              mvmr_p = res$p1, Q_A = res$Q_A, Q_A_p = res$Q_A_p
            )
          }
        }
      }
    }
  }
}

res3_full <- rbindlist(mvmr_rows)
fwrite(res3_full, file.path(out_dir, "Res3_Cluster_MVMR_Full.tsv"), sep = "\t")
res3_cmp <- merge(
  res3_full[Outcome == "AAA", .(Arm, Cluster, Subset, Covariate_Model, n_ivs = n_ivs_total,
                                F_cond_cl = round(F_cond_cluster, 1), F_cond_cov = round(F_cond_cov_min, 1),
                                beta_AAA = mvmr_beta, se_AAA = mvmr_se, or_AAA = mvmr_or, p_AAA = mvmr_p, Q_A_p_AAA = Q_A_p)],
  res3_full[Outcome == "CAD", .(Arm, Cluster, Subset, Covariate_Model,
                                beta_CAD = mvmr_beta, se_CAD = mvmr_se, or_CAD = mvmr_or, p_CAD = mvmr_p, Q_A_p_CAD = Q_A_p)],
  by = c("Arm", "Cluster", "Subset", "Covariate_Model")
)
res3_cmp[, `:=`(Z_diff = (beta_AAA - beta_CAD) / sqrt(se_AAA^2 + se_CAD^2))]
res3_cmp[, P_diff := 2 * pnorm(-abs(Z_diff))]
fwrite(res3_cmp, file.path(out_dir, "Res3_Cluster_MVMR_AAA_vs_CAD.tsv"), sep = "\t")
message(sprintf("Saved Res3 MVMR tables (%d comparisons).", nrow(res3_cmp)))

# 3. 运行 PART 3 (Res4): 96 个 LD 独立 Q_het 位点 T2D 分簇 + 5 血糖性状注释与共定位
message("\n=== PART 3: Running 96 Q_het Loci T2D/Glycemic Annotation & Coloc (Res4) ===")
q101 <- fread(file.path(p0_dir, "P0_Q101_GenomicSEM_CrossVal_and_LDClump.tsv"))
ov_f <- file.path(p0_dir, "P0_QSNP101_Smoking_SBP_T2D_Overlap.tsv")
if (file.exists(ov_f)) {
  ov_hdr  <- names(fread(ov_f, nrows = 0))
  ov_keep <- intersect(c("SNP", "locus", "CHR", "BP", "qsnp_class", "qhet_class"), ov_hdr)
  if ("SNP" %in% ov_keep && length(ov_keep) > 1L) {
    ov_meta   <- fread(ov_f, select = ov_keep)[!duplicated(SNP)]
    miss_cols <- setdiff(ov_keep, names(q101))
    if (length(miss_cols) > 0L) q101 <- merge(q101, ov_meta[, c("SNP", miss_cols), with = FALSE], by = "SNP", all.x = TRUE)
  }
}
if (!all(c("CHR", "BP") %in% names(q101))) {
  q101 <- merge(q101, bim_full[, .(SNP = SNP_1kg, CHR, BP)][!duplicated(SNP)], by = "SNP", all.x = TRUE)
}

p_col   <- intersect(c("P_Q_Analytic", "P_Q_Disc", "P_Qhet_Disc", "P_Q_GenomicSEM", "P_Q"), names(q101))[1]
cls_col <- intersect(c("qsnp_class", "qhet_class"), names(q101))[1]
za_col  <- intersect(c("Z_AAA", "Z_AAA_Disc"), names(q101))[1]
zc_col  <- intersect(c("Z_CAD", "Z_CAD_Disc"), names(q101))[1]

mhc_sub  <- q101[as.logical(in_MHC) == TRUE]
mhc_lead <- if (!is.na(p_col)) mhc_sub[which.min(as.numeric(get(p_col))), SNP] else mhc_sub[which.max(as.numeric(Q_GenomicSEM)), SNP]
q96 <- q101[as.logical(in_clump500) == TRUE & (!as.logical(in_MHC) | SNP == mhc_lead)]
q96[, `:=`(CHR = as.integer(CHR), BP = as.integer(BP))]
message(sprintf("  Confirmed %d LD-independent Q_het loci (MHC lead = %s)", nrow(q96), mhc_lead))

suz_all <- fread(file.path(p0_dir, "Suzuki2024_T2D_8Clusters_EUR_IVs.tsv"))
suz_all[, `:=`(Chr = as.integer(Chr), Pos_b37 = as.integer(Pos_b37))]

q96_ann <- rbindlist(lapply(seq_len(nrow(q96)), function(i) {
  r <- q96[i]
  sc <- suz_all[Chr == r$CHR & abs(Pos_b37 - r$BP) <= 500000L]
  base_dt <- data.table(
    SNP = r$SNP,
    locus = if ("locus" %in% names(r)) r$locus else NA_integer_,
    CHR = r$CHR, BP = r$BP,
    qhet_class = if (!is.na(cls_col)) r[[cls_col]] else NA_character_,
    Z_AAA = if (!is.na(za_col)) as.numeric(r[[za_col]]) else NA_real_,
    Z_CAD = if (!is.na(zc_col)) as.numeric(r[[zc_col]]) else NA_real_,
    P_Q = if (!is.na(p_col)) as.numeric(r[[p_col]]) else NA_real_
  )
  if (nrow(sc) == 0L) {
    return(cbind(base_dt, data.table(
      Suzuki_Hit_500kb = FALSE, Suzuki_Hit_100kb = FALSE, Nearest_Suzuki_SNP = NA_character_,
      Nearest_Locus = NA_character_, Dist_kb = NA_real_, Nearest_Cluster = NA_character_, All_Clusters_500kb = NA_character_)))
  }
  sc[, dist_bp := abs(Pos_b37 - r$BP)]
  sc <- sc[order(dist_bp)]
  cbind(base_dt, data.table(
    Suzuki_Hit_500kb = TRUE, Suzuki_Hit_100kb = sc$dist_bp[1] <= 100000L,
    Nearest_Suzuki_SNP = sc$Index_SNV[1], Nearest_Locus = sc$Locus[1],
    Dist_kb = round(sc$dist_bp[1] / 1000, 1), Nearest_Cluster = sc$Cluster[1],
    All_Clusters_500kb = paste(sort(unique(sc$Cluster)), collapse = "; ")))
}))

q96_win <- q96[, .(SNP_lead = SNP, CHR = as.integer(CHR),
                   START = as.integer(pmax(1L, BP - 250000L)),
                   STOP  = as.integer(BP + 250000L))]
setkey(q96_win, CHR, START, STOP)

bim_win <- copy(bim_full[, .(CHR = as.integer(CHR), BP = as.integer(BP), SNP = SNP_1kg,
                             START = as.integer(BP), STOP = as.integer(BP))])
bim_win <- foverlaps(bim_win, q96_win, by.x = c("CHR", "START", "STOP"), nomatch = 0L)
bim_win_map <- unique(bim_win[, .(SNP, CHR, BP, SNP_lead, key_pos = paste0(CHR, ":", BP))])

message("  Extracting 96 +-250kb windows for AAA_Disc (GRCh37) & CAD_Disc (via rsid -> GRCh37)...")
dtA <- fread(outcome_paths[["AAA_Disc"]], select = c("chr", "pos", "alt", "ref", "Effectsize", "Effectsize_SD", "pvalue", "AF"))
setnames(dtA, c("CHR", "BP", "EA", "NEA", "BETA", "SE", "P", "EAF"))
dtA[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR), ignore.case = TRUE))),
           BP = suppressWarnings(as.integer(BP)),
           BETA = suppressWarnings(as.numeric(BETA)), SE = suppressWarnings(as.numeric(SE)),
           P = suppressWarnings(as.numeric(P)), EAF = suppressWarnings(as.numeric(EAF)))]
dtA <- dtA[CHR %in% 1:22 & !is.na(BP) & is.finite(BETA) & is.finite(SE) & SE > 0]
dtA[, `:=`(START = as.integer(BP), STOP = as.integer(BP), N = 1125328)]
reg_AAA <- foverlaps(dtA, q96_win, by.x = c("CHR", "START", "STOP"), nomatch = 0L)
reg_AAA[, `:=`(EA = toupper(EA), NEA = toupper(NEA), key_pos = paste0(CHR, ":", BP))]

dtC <- fread(outcome_paths[["CAD_Disc"]], select = c("rsid", "effect_allele", "other_allele", "beta", "standard_error", "p_value", "effect_allele_frequency"))
setnames(dtC, c("SNP", "EA", "NEA", "BETA", "SE", "P", "EAF"))
dtC[, `:=`(BETA = suppressWarnings(as.numeric(BETA)), SE = suppressWarnings(as.numeric(SE)),
           P = suppressWarnings(as.numeric(P)), EAF = suppressWarnings(as.numeric(EAF)))]
dtC <- dtC[SNP %in% bim_win_map$SNP & is.finite(BETA) & is.finite(SE) & SE > 0]
reg_CAD <- merge(dtC, bim_win_map, by = "SNP", allow.cartesian = TRUE)
reg_CAD[, `:=`(EA = toupper(EA), NEA = toupper(NEA), N = 1165690)]

read_b37_region <- function(filepath) {
  hdr <- names(fread(filepath, nrows = 0))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  c_chr <- pick(c("chromosome", "chromsome", "chr")); c_bp <- pick(c("base_pair_location", "pos", "position"))
  c_ea  <- pick(c("effect_allele", "effectallele", "ea")); c_nea <- pick(c("other_allele", "otherallele", "noneffectallele", "nea"))
  c_b   <- pick(c("beta")); c_se <- pick(c("standard_error", "se")); c_p <- pick(c("p_value", "pvalue", "pval"))
  c_n   <- pick(c("sample_size", "neff")); c_eaf <- pick(c("effect_allele_frequency", "eaf"))
  dt <- fread(filepath, select = na.omit(c(c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_p, c_n, c_eaf)))
  setnames(dt, old = c(c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_p), new = c("CHR", "BP", "EA", "NEA", "BETA", "SE", "P"))
  if (!is.na(c_n))   setnames(dt, c_n, "N")     else dt[, N := NA_real_]
  if (!is.na(c_eaf)) setnames(dt, c_eaf, "EAF") else dt[, EAF := NA_real_]
  dt[, `:=`(CHR = suppressWarnings(as.integer(CHR)), BP = suppressWarnings(as.integer(BP)),
            BETA = suppressWarnings(as.numeric(BETA)), SE = suppressWarnings(as.numeric(SE)),
            P = suppressWarnings(as.numeric(P)), N = suppressWarnings(as.numeric(N)),
            EAF = suppressWarnings(as.numeric(EAF)))]
  dt <- dt[CHR %in% 1:22 & !is.na(BP) & is.finite(BETA) & is.finite(SE) & SE > 0]
  dt[, `:=`(START = as.integer(BP), STOP = as.integer(BP))]
  ov <- foverlaps(dt, q96_win, by.x = c("CHR", "START", "STOP"), nomatch = 0L)
  ov[, `:=`(EA = toupper(EA), NEA = toupper(NEA), key_pos = paste0(CHR, ":", BP))]
  ov
}

glyc_files <- list(
  FG_adjBMI      = file.path(raw_dir, "MAGIC1000G_FG_EUR.tsv.gz"),
  TwoHGlu_adjBMI = file.path(raw_dir, "MAGIC1000G_2hGlu_EUR.tsv.gz"),
  HbA1c_noBMI    = file.path(raw_dir, "MAGIC1000G_HbA1c_EUR.tsv.gz"),
  FI_adjBMI      = file.path(raw_dir, "MAGIC1000G_FI_EUR.tsv.gz"),
  PROI_noBMI     = file.path(raw_dir, "PROInoBMI_META_GWAS_CAT_20221113.tsv.gz")
)
reg_glyc <- lapply(names(glyc_files), function(gn) { message("  Scanning ", gn); read_b37_region(glyc_files[[gn]]) })
names(reg_glyc) <- names(glyc_files)

mah_reg <- fread(cmd = sprintf("unzip -p %s %s", shQuote(mah_zip), shQuote(mah_entry)),
                 select = c("Chr", "Pos", "EA", "NEA", "EAF", "Beta", "SE", "Pvalue"))
setnames(mah_reg, c("CHR", "BP", "EA", "NEA", "EAF", "BETA", "SE", "P"))
mah_reg[, `:=`(CHR = suppressWarnings(as.integer(CHR)), BP = suppressWarnings(as.integer(BP)),
               BETA = suppressWarnings(as.numeric(BETA)), SE = suppressWarnings(as.numeric(SE)),
               P = suppressWarnings(as.numeric(P)), EAF = suppressWarnings(as.numeric(EAF)), N = 452244)]
mah_reg <- mah_reg[CHR %in% 1:22 & !is.na(BP) & is.finite(BETA) & is.finite(SE) & SE > 0]
mah_reg[, `:=`(START = as.integer(BP), STOP = as.integer(BP))]
reg_glyc[["T2D_noUKBB"]] <- foverlaps(mah_reg, q96_win, by.x = c("CHR", "START", "STOP"), nomatch = 0L)[, `:=`(
  EA = toupper(EA), NEA = toupper(NEA), key_pos = paste0(CHR, ":", BP))]

run_pair_coloc <- function(d1, d2, type1, type2) {
  d1 <- d1[!duplicated(key_pos)]; d2 <- d2[!duplicated(key_pos)]
  m <- merge(d1[, .(key_pos, EA1 = EA, NEA1 = NEA, b1 = BETA, se1 = SE, n1 = N, eaf1 = EAF)],
             d2[, .(key_pos, EA2 = EA, NEA2 = NEA, b2 = BETA, se2 = SE, n2 = N, eaf2 = EAF)], by = "key_pos")
  m[, al := fifelse(EA1 == EA2 & NEA1 == NEA2, 1L, fifelse(EA1 == NEA2 & NEA1 == EA2, -1L, 0L))]
  m <- m[al != 0L & !is_pal(EA1, NEA1)]
  if (nrow(m) < 20L) return(list(nsnps = nrow(m), PP.H3 = NA_real_, PP.H4 = NA_real_))
  m[, b2 := al * b2]
  mk_ds <- function(b, se, tp, n_vec, eaf_vec) {
    ds <- list(snp = m$key_pos, beta = b, varbeta = se^2, type = tp)
    if (tp == "quant") {
      maf <- pmin(eaf_vec, 1 - eaf_vec); ok <- is.finite(maf) & maf > 0.005 & maf < 0.5
      if (mean(ok) >= 0.8 && any(is.finite(n_vec))) {
        ds$MAF <- pmin(pmax(fifelse(ok, maf, median(maf[ok], na.rm = TRUE)), 1e-4), 0.4999)
        ds$N   <- median(n_vec, na.rm = TRUE)
      } else ds$sdY <- 1
    }
    ds
  }
  res <- suppressMessages(suppressWarnings(tryCatch(coloc.abf(mk_ds(m$b1, m$se1, type1, m$n1, m$eaf1),
                                                              mk_ds(m$b2, m$se2, type2, m$n2, m$eaf2)), error = function(e) NULL)))
  if (is.null(res)) return(list(nsnps = nrow(m), PP.H3 = NA_real_, PP.H4 = NA_real_))
  list(nsnps = nrow(m), PP.H3 = as.numeric(res$summary["PP.H3.abf"]), PP.H4 = as.numeric(res$summary["PP.H4.abf"]))
}

coloc_rows <- list()
for (gn in names(reg_glyc)) {
  gt <- reg_glyc[[gn]]; g_type <- if (gn == "T2D_noUKBB") "cc" else "quant"
  gt_100 <- merge(gt, q96[, .(SNP_lead = SNP, BP_lead = BP)], by = "SNP_lead")[abs(BP - BP_lead) <= 100000L]
  top_100 <- gt_100[, .(min_P_100kb = min(P, na.rm = TRUE)), by = SNP_lead]
  q96_ann[, (paste0("minP100k_", gn)) := top_100$min_P_100kb[match(SNP, top_100$SNP_lead)]]
  
  for (sl in top_100[min_P_100kb < 1e-5, SNP_lead]) {
    r_q <- q96_ann[SNP == sl][1]
    dA <- reg_AAA[SNP_lead == sl]; dC <- reg_CAD[SNP_lead == sl]; dG <- gt[SNP_lead == sl]
    cA <- run_pair_coloc(dA, dG, "cc", g_type); cC <- run_pair_coloc(dC, dG, "cc", g_type)
    hp_traits <- NA_character_; hp_pp <- NA_real_; hp_cand <- NA_character_
    if (has_hypr) {
      m3 <- merge(dA[!duplicated(key_pos), .(key_pos, EA_A = EA, NEA_A = NEA, bA = BETA, seA = SE)],
                  dC[!duplicated(key_pos), .(key_pos, EA_C = EA, NEA_C = NEA, bC = BETA, seC = SE)], by = "key_pos")
      m3 <- merge(m3, dG[!duplicated(key_pos), .(key_pos, EA_G = EA, NEA_G = NEA, bG = BETA, seG = SE)], by = "key_pos")
      m3[, `:=`(alC = fifelse(EA_C == EA_A & NEA_C == NEA_A, 1L, fifelse(EA_C == NEA_A & NEA_C == EA_A, -1L, 0L)),
                alG = fifelse(EA_G == EA_A & NEA_G == NEA_A, 1L, fifelse(EA_G == NEA_A & NEA_G == EA_A, -1L, 0L)))]
      m3 <- m3[alC != 0L & alG != 0L & !is_pal(EA_A, NEA_A)]
      if (nrow(m3) >= 20L) {
        bm <- as.matrix(m3[, .(AAA = bA, CAD = alC * bC, Trait = alG * bG)])
        sm <- as.matrix(m3[, .(AAA = seA, CAD = seC, Trait = seG)])
        rownames(bm) <- rownames(sm) <- m3$key_pos
        hp <- tryCatch(hyprcoloc::hyprcoloc(bm, sm, trait.names = c("AAA", "CAD", gn), snp.id = m3$key_pos), error = function(e) NULL)
        if (!is.null(hp) && !is.null(hp$results)) {
          hr <- hp$results[1, ]; hp_traits <- as.character(hr$traits); hp_pp <- as.numeric(hr$posterior_prob); hp_cand <- as.character(hr$candidate_snp)
        }
      }
    }
    coloc_rows[[length(coloc_rows) + 1L]] <- data.table(
      SNP = sl, locus = r_q$locus, CHR = r_q$CHR, BP = r_q$BP, qhet_class = r_q$qhet_class,
      Nearest_Locus = r_q$Nearest_Locus, Nearest_Cluster = r_q$Nearest_Cluster,
      Glycemic_Trait = gn, min_P_100kb = top_100[SNP_lead == sl, min_P_100kb],
      nsnps_AAA = cA$nsnps, PPH4_AAA = cA$PP.H4, PPH3_AAA = cA$PP.H3,
      nsnps_CAD = cC$nsnps, PPH4_CAD = cC$PP.H4, PPH3_CAD = cC$PP.H3,
      HyPr_Cluster = hp_traits, HyPr_PP = hp_pp, HyPr_CandPos = hp_cand
    )
  }
}

res4_coloc <- rbindlist(coloc_rows)
fwrite(q96_ann,    file.path(out_dir, "Res4_Q96_T2D_Glycemic_Annotation.tsv"), sep = "\t")
fwrite(res4_coloc, file.path(out_dir, "Res4_Q96_T2D_Glycemic_Coloc.tsv"), sep = "\t")

# 4. 写入最终全量汇总报告
res1_cmp <- fread(file.path(out_dir, "Res1_Glycemic_MR_AAA_vs_CAD.tsv"))
res2_cmp <- fread(file.path(out_dir, "Res2_Mahajan2018_noUKBB_AAA_vs_CAD.tsv"))

sink(file.path(out_dir, "Step3_All_Final_Summary_Report.txt"))
cat("=== RES 1 (MVP_EUR Patched): Continuous Glycemic & Islet-Function MR ===\n")
print(res1_cmp[Arm == "MVP_EUR", .(Arm, Trait, nA = n_ivs_AAA, medF = median_F,
                                   OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                                   OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3),
                                   Z_diff = round(Z_diff, 2), P_diff = signif(P_diff, 3))])
cat("\n=== RES 2 (MVP_EUR Patched, 0% Overlap): Mahajan 2018b T2D-noUKBB ===\n")
print(res2_cmp[Weight_Filter == "All_Clumped" & Arm == "MVP_EUR",
               .(Arm, Cluster, Subset, nA = n_ivs_AAA, medF = median_F,
                 OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                 OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3),
                 Z_diff = round(Z_diff, 2), P_diff = signif(P_diff, 3))])
cat("\n=== RES 3: Cluster-by-Cluster Pleiotropy-Adjusted MVMR (Key Clusters) ===\n")
print(res3_cmp[Cluster %in% c("Beta cell +PI", "Metabolic syndrome", "Obesity", "Lipodystrophy", "All_T2D_Pooled"),
               .(Arm, Cluster, Subset, Cov = Covariate_Model, F_cl = F_cond_cl, F_cov = F_cond_cov,
                 OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                 OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3), P_diff = signif(P_diff, 3))])
cat("\n=== RES 4: Q96 Loci Colocalizing With T2D or Glycemic Traits (PPH4 >= 0.70 or HyPr >= 0.70) ===\n")
print(res4_coloc[(PPH4_AAA >= 0.70 | PPH4_CAD >= 0.70 | (!is.na(HyPr_PP) & HyPr_PP >= 0.70)),
                 .(SNP, CHR, qhet_class, Nearest_Locus, Nearest_Cluster, Glycemic_Trait,
                   PPH4_AAA = round(PPH4_AAA, 3), PPH4_CAD = round(PPH4_CAD, 3),
                   HyPr_Cluster, HyPr_PP = round(HyPr_PP, 3))][order(-pmax(PPH4_AAA, PPH4_CAD, na.rm = TRUE))])
sink()

message("ALL DONE! Full tables and summary saved to: ", out_dir)