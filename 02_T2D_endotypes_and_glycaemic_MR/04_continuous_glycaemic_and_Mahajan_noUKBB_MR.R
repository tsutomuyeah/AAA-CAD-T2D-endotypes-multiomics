library(data.table)

out_dir   <- path.expand("~/slsdsc_work/p0_results/glycemic_ext")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")

path_dt <- fread(file.path(out_dir, "Detected_Outcome_GWAS_Paths.tsv"))
outcome_paths <- setNames(path_dt$Path, path_dt$Outcome)

# 1. 先打印 6 套结局文件的真实表头（方便一眼核验）
cat("=== Headers of 6 detected outcome GWAS files ===\n")
for (nm in names(outcome_paths)) {
  cat(sprintf("  [%s] %s:\n    %s\n", nm, basename(outcome_paths[[nm]]),
              paste(names(fread(outcome_paths[[nm]], nrows = 0)), collapse = ", ")))
}

# 2. 准备 1000G EUR bim（供无 rsID 或 ID 为 chr:pos 的文件按坐标回退映射）
if (!exists("bim_full")) {
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg)]
  }))
}

# 3. 增强版结局读取器（全别名 + OR->logOR + CHR:BP 坐标兜底）
read_outcome_snps <- function(filepath, target_snps, target_pos_dt) {
  hdr <- names(fread(filepath, nrows = 0))
  pick_col <- function(cands) {
    m <- hdr[tolower(hdr) %in% tolower(cands)]
    if (length(m) > 0L) m[1] else NA_character_
  }
  c_snp <- pick_col(c("hm_rsid", "rsid", "rsids", "rs_id", "rs_number", "snp", "snps", "variant", "variant_id", "markername", "marker", "id"))
  c_chr <- pick_col(c("hm_chrom", "chromosome", "chrom", "#chrom", "chr"))
  c_bp  <- pick_col(c("hm_pos", "base_pair_location", "pos", "bp", "genpos", "position"))
  c_ea  <- pick_col(c("hm_effect_allele", "effect_allele", "a1", "ea", "alt", "allele1", "tested_allele", "effectallele", "risk_allele"))
  c_nea <- pick_col(c("hm_other_allele", "other_allele", "non_effect_allele", "noneffect_allele", "oa", "a2", "nea", "ref", "allele2", "allele0", "otherallele"))
  c_b   <- pick_col(c("hm_beta", "beta", "b", "effect", "log_odds", "logor", "log_or", "beta_fixed", "beta_meta", "effect_weight"))
  c_or  <- pick_col(c("hm_odds_ratio", "odds_ratio", "or"))
  c_se  <- pick_col(c("standard_error", "se", "sebeta", "se_beta", "stderr", "se_fixed", "se_meta", "se_logor", "stderr_meta", "s.e."))
  c_p   <- pick_col(c("p_value", "pval", "p", "pvalue", "p_fixed", "p-value", "p_meta", "pval_meta"))
  c_eaf <- pick_col(c("hm_effect_allele_frequency", "effect_allele_frequency", "af_alt", "eaf", "freq", "freq1", "a1freq", "frq", "af"))
  
  use_or <- is.na(c_b) && !is.na(c_or)
  if (use_or) c_b <- c_or
  
  missing_req <- c(EA = c_ea, NEA = c_nea, BETA_or_OR = c_b, SE = c_se)
  if (any(is.na(missing_req)) || (is.na(c_snp) && (is.na(c_chr) || is.na(c_bp)))) {
    stop(sprintf("文件 %s 仍缺少必要列：%s\n实际表头：%s",
                 basename(filepath),
                 paste(names(missing_req)[is.na(missing_req)], collapse = ", "),
                 paste(hdr, collapse = ", ")))
  }
  
  sel <- na.omit(unique(c(c_snp, c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_p, c_eaf)))
  dt <- fread(filepath, select = sel)
  setnames(dt, old = c(c_ea, c_nea, c_b, c_se), new = c("EA_out", "NEA_out", "BETA_raw", "SE_out"))
  if (!is.na(c_snp)) setnames(dt, c_snp, "SNP_raw")
  if (!is.na(c_chr)) setnames(dt, c_chr, "CHR_raw")
  if (!is.na(c_bp))  setnames(dt, c_bp,  "BP_raw")
  if (!is.na(c_p))   setnames(dt, c_p,   "P_out")   else dt[, P_out := NA_real_]
  if (!is.na(c_eaf)) setnames(dt, c_eaf, "EAF_out") else dt[, EAF_out := NA_real_]
  
  # 优先按 rsID 匹配；若命中率低（如 ID 为 chr:pos），自动改用 (CHR, BP) 匹配
  matched <- data.table()
  if ("SNP_raw" %in% names(dt)) {
    dt[, SNP := sub(",.*$", "", as.character(SNP_raw))]
    matched <- dt[SNP %in% target_snps]
  }
  if (nrow(matched) < 50L && all(c("CHR_raw", "BP_raw") %in% names(dt))) {
    message("    -> Switching to (CHR, BP) matching for ", basename(filepath))
    dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR_raw), ignore.case = TRUE))),
              BP  = suppressWarnings(as.integer(BP_raw)))]
    matched <- merge(dt[CHR %in% 1:22 & !is.na(BP)], target_pos_dt, by = c("CHR", "BP"))
  }
  
  matched[, `:=`(
    EA_out  = toupper(EA_out), NEA_out = toupper(NEA_out),
    BETA_out = if (use_or) log(as.numeric(BETA_raw)) else as.numeric(BETA_raw),
    SE_out   = as.numeric(SE_out),
    P_out    = as.numeric(P_out),
    EAF_out  = as.numeric(EAF_out)
  )]
  matched <- matched[is.finite(BETA_out) & is.finite(SE_out) & SE_out > 0]
  matched[is.na(P_out), P_out := 2 * pnorm(-abs(BETA_out / SE_out))]
  matched <- matched[order(P_out)][!duplicated(SNP)]
  message(sprintf("    -> Matched %d / %d target IVs", nrow(matched), length(target_snps)))
  matched[, .(SNP, EA_out, NEA_out, BETA_out, SE_out, P_out, EAF_out)]
}

is_palindromic <- function(a1, a2) {
  (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") |
    (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
}

harmonize_mr <- function(exp_dt, out_dt) {
  m <- merge(exp_dt, out_dt, by = "SNP")
  if (nrow(m) == 0L) return(m)
  m[, pal := is_palindromic(EA, NEA)]
  m <- m[!pal | (!is.na(EAF) & !is.na(EAF_out) & (EAF < 0.42 | EAF > 0.58) & (EAF_out < 0.42 | EAF_out > 0.58))]
  m[, align := fifelse(EA == EA_out & NEA == NEA_out,  1L,
                       fifelse(EA == NEA_out & NEA == EA_out, -1L, 0L))]
  m[pal == TRUE & align != 0L, align := fifelse((EAF < 0.5) == (EAF_out < 0.5), 1L, -1L)]
  m <- m[align != 0L]
  m[, `:=`(bx = BETA, bxse = SE, by = align * BETA_out, byse = SE_out)]
  neg <- m$bx < 0
  if (any(neg)) m[neg, `:=`(bx = -bx, by = -by)]
  m
}

run_mr_estimators <- function(dat) {
  n <- nrow(dat)
  if (n == 0L) return(NULL)
  bx <- dat$bx; bxse <- dat$bxse; by <- dat$by; byse <- dat$byse
  f_med <- median((bx / bxse)^2); f_min <- min((bx / bxse)^2)
  if (n == 1L) {
    b <- by / bx; se <- byse / abs(bx)
    return(data.table(n_ivs = 1L, median_F = f_med, min_F = f_min,
                      ivw_beta = b, ivw_se = se, ivw_or = exp(b),
                      or_lo = exp(b - 1.96 * se), or_hi = exp(b + 1.96 * se),
                      ivw_p = 2 * pnorm(-abs(b / se)),
                      wm_beta = NA_real_, wm_p = NA_real_,
                      egger_beta = NA_real_, egger_p = NA_real_,
                      egger_int = NA_real_, egger_int_p = NA_real_,
                      Q = NA_real_, Q_p = NA_real_))
  }
  w <- 1 / (byse^2)
  b_ivw <- sum(w * bx * by) / sum(w * bx^2)
  Q_val <- sum(w * (by - b_ivw * bx)^2)
  Q_p   <- pchisq(Q_val, df = n - 1, lower.tail = FALSE)
  phi   <- max(1, Q_val / (n - 1))
  se_ivw <- sqrt(phi / sum(w * bx^2))
  p_ivw  <- 2 * pnorm(-abs(b_ivw / se_ivw))
  
  wm_b <- NA_real_; wm_p <- NA_real_
  eg_b <- NA_real_; eg_p <- NA_real_; eg_int <- NA_real_; eg_int_p <- NA_real_
  if (n >= 3L) {
    w_wm <- (bx^2) / (byse^2); w_wm <- w_wm / sum(w_wm)
    wm_fn <- function(rat, wt) {
      ord <- order(rat); rat <- rat[ord]; wt <- wt[ord]
      cw <- cumsum(wt) - 0.5 * wt
      approx(x = cw, y = rat, xout = 0.5, rule = 2)$y
    }
    wm_b <- wm_fn(by / bx, w_wm)
    set.seed(2026)
    boot_wm <- replicate(1000L, wm_fn(rnorm(n, by, byse) / rnorm(n, bx, bxse), w_wm))
    wm_se <- sd(boot_wm, na.rm = TRUE)
    if (is.finite(wm_se) && wm_se > 0) wm_p <- 2 * pnorm(-abs(wm_b / wm_se))
    
    fit_eg <- lm(by ~ bx, weights = w); sm_eg <- summary(fit_eg)
    sigma_eg <- max(1, sm_eg$sigma)
    cov_eg <- vcov(fit_eg) * (sigma_eg^2 / (sm_eg$sigma^2))
    eg_int <- coef(fit_eg)[1]; eg_int_se <- sqrt(cov_eg[1, 1])
    eg_b   <- coef(fit_eg)[2]; eg_b_se   <- sqrt(cov_eg[2, 2])
    eg_int_p <- 2 * pt(-abs(eg_int / eg_int_se), df = n - 2)
    eg_p     <- 2 * pt(-abs(eg_b / eg_b_se), df = n - 2)
  }
  data.table(n_ivs = n, median_F = f_med, min_F = f_min,
             ivw_beta = b_ivw, ivw_se = se_ivw, ivw_or = exp(b_ivw),
             or_lo = exp(b_ivw - 1.96 * se_ivw), or_hi = exp(b_ivw + 1.96 * se_ivw),
             ivw_p = p_ivw, wm_beta = wm_b, wm_p = wm_p,
             egger_beta = eg_b, egger_p = eg_p,
             egger_int = eg_int, egger_int_p = eg_int_p,
             Q = Q_val, Q_p = Q_p)
}

# 4. 加载已保存的 IV 列表并抽取 6 套结局
glyc_ivs    <- fread(file.path(out_dir, "Glycemic_Clumped_IVs.tsv"))
suz_mah_all <- fread(file.path(out_dir, "Suzuki_Mahajan2018_noUKBB_Clumped_IVs.tsv"))

all_target_snps <- unique(c(glyc_ivs$SNP, suz_mah_all$Index_SNV))
target_pos_dt   <- bim_full[SNP_1kg %in% all_target_snps, .(CHR, BP, SNP = SNP_1kg)][!duplicated(paste(CHR, BP))]

library(data.table)

library(data.table)

out_dir   <- path.expand("~/slsdsc_work/p0_results/glycemic_ext")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")

path_dt <- fread(file.path(out_dir, "Detected_Outcome_GWAS_Paths.tsv"))
outcome_paths <- setNames(path_dt$Path, path_dt$Outcome)

hdr_lines <- vapply(names(outcome_paths), function(nm) {
  sprintf("[%s] %s: %s", nm, basename(outcome_paths[[nm]]),
          paste(names(fread(outcome_paths[[nm]], nrows = 0)), collapse = ", "))
}, character(1))
writeLines(hdr_lines, file.path(out_dir, "Detected_Outcome_Headers.txt"))
cat("=== Headers of 6 detected outcome GWAS files ===\n")
cat(hdr_lines, sep = "\n")

if (!exists("bim_full")) {
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg)]
  }))
}

# 修复版结局读取器：合并多个 rsID 候选列 + 回退坐标匹配前先删旧 SNP 列 + 优先 GRCh37 坐标
read_outcome_snps <- function(filepath, target_snps, target_pos_dt) {
  hdr <- names(fread(filepath, nrows = 0))
  pick_col <- function(cands) {
    m <- hdr[tolower(hdr) %in% tolower(cands)]
    if (length(m) > 0L) m[1] else NA_character_
  }
  # 收集所有可能的 rsID 列（避免 hm_rsid 为空时漏掉 rsid）
  snp_cands <- c("rsid", "rsids", "hm_rsid", "rs_id", "rs_number", "snp", "snps", "variant", "markername", "marker", "variant_id", "id")
  c_snps <- hdr[tolower(hdr) %in% snp_cands]
  
  # 优先原版 GRCh37 坐标，其次才用 hm_chrom/hm_pos
  c_chr <- pick_col(c("chromosome", "chrom", "#chrom", "chr", "hm_chrom"))
  c_bp  <- pick_col(c("base_pair_location", "pos", "bp", "genpos", "position", "hm_pos"))
  
  c_ea  <- pick_col(c("hm_effect_allele", "effect_allele", "a1", "ea", "alt", "allele1", "tested_allele", "effectallele", "risk_allele"))
  c_nea <- pick_col(c("hm_other_allele", "other_allele", "non_effect_allele", "noneffect_allele", "oa", "a2", "nea", "ref", "allele2", "allele0", "otherallele"))
  c_b   <- pick_col(c("hm_beta", "beta", "b", "effect", "effectsize", "effect_size", "log_odds", "logor", "log_or", "beta_fixed", "beta_meta", "effect_weight"))
  c_or  <- pick_col(c("hm_odds_ratio", "odds_ratio", "or"))
  c_se  <- pick_col(c("standard_error", "se", "sebeta", "se_beta", "stderr", "effectsize_sd", "effect_size_sd", "se_fixed", "se_meta", "se_logor", "stderr_meta", "s.e."))
  c_p   <- pick_col(c("p_value", "pval", "p", "pvalue", "p_fixed", "p-value", "p_meta", "pval_meta"))
  c_eaf <- pick_col(c("hm_effect_allele_frequency", "effect_allele_frequency", "af_alt", "eaf", "freq", "freq1", "a1freq", "frq", "af"))
  
  use_or <- is.na(c_b) && !is.na(c_or)
  if (use_or) c_b <- c_or
  
  missing_req <- c(EA = c_ea, NEA = c_nea, BETA_or_OR = c_b, SE = c_se)
  if (any(is.na(missing_req)) || (length(c_snps) == 0L && (is.na(c_chr) || is.na(c_bp)))) {
    stop(sprintf("文件 %s 缺少必要列：%s\n实际表头：%s",
                 basename(filepath), paste(names(missing_req)[is.na(missing_req)], collapse = ", "),
                 paste(hdr, collapse = ", ")))
  }
  
  sel <- na.omit(unique(c(c_snps, c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_p, c_eaf)))
  dt <- fread(filepath, select = sel)
  setnames(dt, old = c(c_ea, c_nea, c_b, c_se), new = c("EA_out", "NEA_out", "BETA_raw", "SE_out"))
  if (!is.na(c_chr)) setnames(dt, c_chr, "CHR_raw")
  if (!is.na(c_bp))  setnames(dt, c_bp,  "BP_raw")
  if (!is.na(c_p))   setnames(dt, c_p,   "P_out")   else dt[, P_out := NA_real_]
  if (!is.na(c_eaf)) setnames(dt, c_eaf, "EAF_out") else dt[, EAF_out := NA_real_]
  
  # 1) 依次尝试各 rsID 列匹配
  matched <- data.table()
  for (sc in c_snps) {
    if (!(sc %in% names(dt))) next
    s_vec <- sub(",.*$", "", as.character(dt[[sc]]))
    idx <- which(s_vec %in% target_snps)
    if (length(idx) >= 50L) {
      matched <- copy(dt[idx])
      matched[, SNP := s_vec[idx]]
      message(sprintf("    -> Matched by column '%s': %d rows", sc, nrow(matched)))
      break
    }
  }
  
  # 2) 若无 rsID 列或命中 <50，则按 GRCh37 (CHR, BP) 匹配（先清理旧 SNP 列避免 SNP.x/SNP.y）
  if (nrow(matched) < 50L && all(c("CHR_raw", "BP_raw") %in% names(dt))) {
    message("    -> Matching by GRCh37 (CHR, BP) for ", basename(filepath))
    if ("SNP" %in% names(dt)) dt[, SNP := NULL]
    dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR_raw), ignore.case = TRUE))),
              BP  = suppressWarnings(as.integer(BP_raw)))]
    matched <- merge(dt[CHR %in% 1:22 & !is.na(BP)], target_pos_dt, by = c("CHR", "BP"))
  }
  
  if (nrow(matched) == 0L) stop("文件 ", basename(filepath), " 匹配到 0 个目标位点，请检查坐标版本或列名！")
  
  matched[, `:=`(
    EA_out   = toupper(EA_out), NEA_out = toupper(NEA_out),
    BETA_out = if (use_or) log(as.numeric(BETA_raw)) else as.numeric(BETA_raw),
    SE_out   = as.numeric(SE_out),
    P_out    = as.numeric(P_out),
    EAF_out  = as.numeric(EAF_out)
  )]
  matched <- matched[is.finite(BETA_out) & is.finite(SE_out) & SE_out > 0]
  matched[is.na(P_out), P_out := 2 * pnorm(-abs(BETA_out / SE_out))]
  matched <- matched[order(P_out)][!duplicated(SNP)]
  message(sprintf("    -> Final unique matched IVs: %d / %d", nrow(matched), length(target_snps)))
  matched[, .(SNP, EA_out, NEA_out, BETA_out, SE_out, P_out, EAF_out)]
}

is_palindromic <- function(a1, a2) {
  (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") |
    (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
}

harmonize_mr <- function(exp_dt, out_dt) {
  m <- merge(exp_dt, out_dt, by = "SNP")
  if (nrow(m) == 0L) return(m)
  m[, pal := is_palindromic(EA, NEA)]
  m <- m[!pal | (!is.na(EAF) & !is.na(EAF_out) & (EAF < 0.42 | EAF > 0.58) & (EAF_out < 0.42 | EAF_out > 0.58))]
  m[, align := fifelse(EA == EA_out & NEA == NEA_out,  1L,
                       fifelse(EA == NEA_out & NEA == EA_out, -1L, 0L))]
  m[pal == TRUE & align != 0L, align := fifelse((EAF < 0.5) == (EAF_out < 0.5), 1L, -1L)]
  m <- m[align != 0L]
  m[, `:=`(bx = BETA, bxse = SE, by = align * BETA_out, byse = SE_out)]
  neg <- m$bx < 0
  if (any(neg)) m[neg, `:=`(bx = -bx, by = -by)]
  m
}

run_mr_estimators <- function(dat) {
  n <- nrow(dat)
  if (n == 0L) return(NULL)
  bx <- dat$bx; bxse <- dat$bxse; by <- dat$by; byse <- dat$byse
  f_med <- median((bx / bxse)^2); f_min <- min((bx / bxse)^2)
  if (n == 1L) {
    b <- by / bx; se <- byse / abs(bx)
    return(data.table(n_ivs = 1L, median_F = f_med, min_F = f_min,
                      ivw_beta = b, ivw_se = se, ivw_or = exp(b),
                      or_lo = exp(b - 1.96 * se), or_hi = exp(b + 1.96 * se),
                      ivw_p = 2 * pnorm(-abs(b / se)),
                      wm_beta = NA_real_, wm_p = NA_real_,
                      egger_beta = NA_real_, egger_p = NA_real_,
                      egger_int = NA_real_, egger_int_p = NA_real_,
                      Q = NA_real_, Q_p = NA_real_))
  }
  w <- 1 / (byse^2)
  b_ivw <- sum(w * bx * by) / sum(w * bx^2)
  Q_val <- sum(w * (by - b_ivw * bx)^2)
  Q_p   <- pchisq(Q_val, df = n - 1, lower.tail = FALSE)
  phi   <- max(1, Q_val / (n - 1))
  se_ivw <- sqrt(phi / sum(w * bx^2))
  p_ivw  <- 2 * pnorm(-abs(b_ivw / se_ivw))
  
  wm_b <- NA_real_; wm_p <- NA_real_
  eg_b <- NA_real_; eg_p <- NA_real_; eg_int <- NA_real_; eg_int_p <- NA_real_
  if (n >= 3L) {
    w_wm <- (bx^2) / (byse^2); w_wm <- w_wm / sum(w_wm)
    wm_fn <- function(rat, wt) {
      ord <- order(rat); rat <- rat[ord]; wt <- wt[ord]
      cw <- cumsum(wt) - 0.5 * wt
      approx(x = cw, y = rat, xout = 0.5, rule = 2)$y
    }
    wm_b <- wm_fn(by / bx, w_wm)
    set.seed(2026)
    boot_wm <- replicate(1000L, wm_fn(rnorm(n, by, byse) / rnorm(n, bx, bxse), w_wm))
    wm_se <- sd(boot_wm, na.rm = TRUE)
    if (is.finite(wm_se) && wm_se > 0) wm_p <- 2 * pnorm(-abs(wm_b / wm_se))
    
    fit_eg <- lm(by ~ bx, weights = w); sm_eg <- summary(fit_eg)
    sigma_eg <- max(1, sm_eg$sigma)
    cov_eg <- vcov(fit_eg) * (sigma_eg^2 / (sm_eg$sigma^2))
    eg_int <- coef(fit_eg)[1]; eg_int_se <- sqrt(cov_eg[1, 1])
    eg_b   <- coef(fit_eg)[2]; eg_b_se   <- sqrt(cov_eg[2, 2])
    eg_int_p <- 2 * pt(-abs(eg_int / eg_int_se), df = n - 2)
    eg_p     <- 2 * pt(-abs(eg_b / eg_b_se), df = n - 2)
  }
  data.table(n_ivs = n, median_F = f_med, min_F = f_min,
             ivw_beta = b_ivw, ivw_se = se_ivw, ivw_or = exp(b_ivw),
             or_lo = exp(b_ivw - 1.96 * se_ivw), or_hi = exp(b_ivw + 1.96 * se_ivw),
             ivw_p = p_ivw, wm_beta = wm_b, wm_p = wm_p,
             egger_beta = eg_b, egger_p = eg_p,
             egger_int = eg_int, egger_int_p = eg_int_p,
             Q = Q_val, Q_p = Q_p)
}

glyc_ivs    <- fread(file.path(out_dir, "Glycemic_Clumped_IVs.tsv"))
suz_mah_all <- fread(file.path(out_dir, "Suzuki_Mahajan2018_noUKBB_Clumped_IVs.tsv"))

all_target_snps <- unique(c(glyc_ivs$SNP, suz_mah_all$Index_SNV))
target_pos_dt   <- bim_full[SNP_1kg %in% all_target_snps, .(CHR, BP, SNP = SNP_1kg)][!duplicated(paste(CHR, BP))]

out_cache <- lapply(names(outcome_paths), function(nm) {
  message("  Reading ", nm, " (", basename(outcome_paths[[nm]]), ")...")
  read_outcome_snps(outcome_paths[[nm]], all_target_snps, target_pos_dt)
})
names(out_cache) <- names(outcome_paths)

arms_cfg <- list(Discovery = c(AAA = "AAA_Disc", CAD = "CAD_Disc"),
                 MVP_EUR   = c(AAA = "AAA_MVP",  CAD = "CAD_MVP"),
                 FinnGen   = c(AAA = "AAA_FG",   CAD = "CAD_FG"))

res1_list <- list()
for (tr in unique(glyc_ivs$Trait)) {
  exp_d <- glyc_ivs[Trait == tr, .(SNP, EA, NEA, EAF, BETA, SE)]
  for (an in names(arms_cfg)) {
    for (dis in c("AAA", "CAD")) {
      st <- run_mr_estimators(harmonize_mr(exp_d, out_cache[[arms_cfg[[an]][[dis]]]]))
      if (!is.null(st)) { st[, `:=`(Arm = an, Trait = tr, Outcome = dis)]; res1_list[[length(res1_list) + 1L]] <- st }
    }
  }
}
res1_full <- rbindlist(res1_list)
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

res2_list <- list()
for (f_mode in c("All_Clumped", "Strong_F10")) {
  sub_all <- if (f_mode == "Strong_F10") suz_mah_all[F_Mah >= 10] else suz_mah_all
  for (cl_nm in unique(sub_all$Cluster)) {
    subsets <- if (cl_nm %in% c("Beta cell +PI", "All_T2D_Pooled")) c("Full", "Excl_TCF7L2") else "Full"
    for (ss in subsets) {
      d_exp <- sub_all[Cluster == cl_nm]
      if (ss == "Excl_TCF7L2") d_exp <- d_exp[!(Chr == 10L & Pos_b37 >= 114000000L & Pos_b37 <= 115500000L)]
      exp_d <- d_exp[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele,
                         EAF = EUR_EAF, BETA = Beta_Mah_aligned, SE = SE_noUKB)]
      for (an in names(arms_cfg)) {
        for (dis in c("AAA", "CAD")) {
          st <- run_mr_estimators(harmonize_mr(exp_d, out_cache[[arms_cfg[[an]][[dis]]]]))
          if (!is.null(st)) { st[, `:=`(Weight_Filter = f_mode, Arm = an, Cluster = cl_nm, Subset = ss, Outcome = dis)]; res2_list[[length(res2_list) + 1L]] <- st }
        }
      }
    }
  }
}
res2_full <- rbindlist(res2_list)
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

sink(file.path(out_dir, "Step3A_Summary_Report.txt"))
cat("=== RES 1: Continuous Glycemic & Islet-Function MR (AAA vs CAD) ===\n")
print(res1_cmp[, .(Arm, Trait, nA = n_ivs_AAA, medF = median_F,
                   OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                   OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3),
                   Z_diff = round(Z_diff, 2), P_diff = signif(P_diff, 3))])
cat("\n=== RES 2: Mahajan 2018b T2D-noUKBB External-Weight Validation (All_Clumped) ===\n")
print(res2_cmp[Weight_Filter == "All_Clumped",
               .(Arm, Cluster, Subset, nA = n_ivs_AAA, medF = median_F,
                 OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                 OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3),
                 Z_diff = round(Z_diff, 2), P_diff = signif(P_diff, 3))])
sink()

message("Step 3A finished! Saved to: ", out_dir)
cat(readLines(file.path(out_dir, "Step3A_Summary_Report.txt")), sep = "\n")