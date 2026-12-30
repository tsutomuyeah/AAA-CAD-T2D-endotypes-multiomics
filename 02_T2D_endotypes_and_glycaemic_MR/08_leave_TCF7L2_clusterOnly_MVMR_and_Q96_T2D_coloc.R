library(data.table)
suppressPackageStartupMessages({
  library(coloc)
  has_hypr <- requireNamespace("hyprcoloc", quietly = TRUE)
})

p0_dir    <- path.expand("~/slsdsc_work/p0_results")
ext_dir   <- file.path(p0_dir, "glycemic_ext")
fix_dir   <- file.path(ext_dir, "step4_fixes")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
dir.create(fix_dir, showWarnings = FALSE, recursive = TRUE)

path_dt       <- fread(file.path(ext_dir, "Detected_Outcome_GWAS_Paths.tsv"))
outcome_paths <- setNames(path_dt$Path, path_dt$Outcome)
cov_dt        <- fread(file.path(ext_dir, "Detected_Covariate_GWAS_Paths.tsv"))
cov_paths     <- setNames(cov_dt$Path, cov_dt$Covariate)

# 自动定位本地全量 Suzuki 2024 EUR T2D 文件
search_roots <- unique(c("~/CAD", path.expand("~/slsdsc_work")))
all_files <- unlist(lapply(search_roots, function(rt) if (dir.exists(rt)) list.files(rt, recursive = TRUE, full.names = TRUE) else character(0)))
suz_hits <- all_files[grepl("Suzuki.*2024.*T2DGGI.*EUR|T2DGGI.*EUR.*sumstats", basename(all_files), ignore.case = TRUE) &
                      !grepl("\\.sumstats\\.gz$", basename(all_files), ignore.case = TRUE)]
suz_t2d_f <- suz_hits[which.max(file.info(suz_hits)$size)]
stopifnot(length(suz_t2d_f) == 1L, file.exists(suz_t2d_f))
message("Using full Suzuki 2024 EUR T2D: ", suz_t2d_f)

# 读取 1000G EUR bim (GRCh37)
if (!exists("bim_full")) {
  message("Loading 1000G EUR bim (chr1-22)...")
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg)]
  }))
}

# 通用安全 GWAS 读取器（支持 .zip / .gz / 全部已核验别名 / MVP CI 还原 SE）
read_gwas_snps <- function(filepath, target_snps, target_pos_dt = NULL) {
  is_zip <- grepl("\\.zip$", filepath, ignore.case = TRUE)
  read_cmd_or_f <- function(select_cols = NULL, nrows_val = Inf) {
    if (is_zip) {
      zl <- unzip(filepath, list = TRUE)
      ent <- zl$Name[!grepl("^__MACOSX|/$", zl$Name)]
      ent <- ent[which.max(zl$Length[match(ent, zl$Name)])]
      cmd <- sprintf("unzip -p %s %s", shQuote(filepath), shQuote(ent))
      if (is.null(select_cols)) fread(cmd = cmd, nrows = nrows_val) else fread(cmd = cmd, select = select_cols)
    } else {
      if (is.null(select_cols)) fread(filepath, nrows = nrows_val) else fread(filepath, select = select_cols)
    }
  }
  hdr <- names(read_cmd_or_f(nrows_val = 0L))
  pick <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  snp_cands <- c("rsid", "rsids", "hm_rsid", "snp", "variant", "variant_id", "markername", "id")
  c_snps <- hdr[tolower(hdr) %in% snp_cands]
  c_chr  <- pick(c("chromosome", "chromsome", "chrom", "#chrom", "chr", "hm_chrom"))
  c_bp   <- pick(c("base_pair_location", "pos", "bp", "genpos", "position", "hm_pos"))
  c_ea   <- pick(c("hm_effect_allele", "effect_allele", "effectallele", "a1", "ea", "alt", "tested_allele"))
  c_nea  <- pick(c("hm_other_allele", "other_allele", "otherallele", "non_effect_allele", "noneffect_allele", "noneffectallele", "a2", "nea", "ref"))
  c_b    <- pick(c("hm_beta", "beta", "b", "effect", "effectsize", "log_odds", "logor"))
  c_or   <- pick(c("hm_odds_ratio", "odds_ratio", "or"))
  c_se   <- pick(c("standard_error", "se", "sebeta", "stderr", "effectsize_sd"))
  c_lo   <- pick(c("ci_lower", "hm_ci_lower"))
  c_hi   <- pick(c("ci_upper", "hm_ci_upper"))
  c_p    <- pick(c("p_value", "pval", "p", "pvalue"))
  c_mlp  <- pick(c("neg_log_10_p_value", "log10p", "mlogp", "minus_log10_pval"))
  c_eaf  <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "af_alt", "eaf", "af", "freq_tested_allele_in_hrs"))

  use_or <- is.na(c_b) && !is.na(c_or)
  if (use_or) c_b <- c_or
  sel <- na.omit(unique(c(c_snps, c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_lo, c_hi, c_p, c_mlp, c_eaf)))
  dt <- read_cmd_or_f(select_cols = sel)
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
    if (length(idx) >= 20L) { matched <- copy(dt[idx]); matched[, SNP := s_vec[idx]]; break }
  }
  if (nrow(matched) < 20L && !is.null(target_pos_dt) && all(c("CHR_raw", "BP_raw") %in% names(dt))) {
    if ("SNP" %in% names(dt)) dt[, SNP := NULL]
    dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR_raw), ignore.case = TRUE))),
              BP  = suppressWarnings(as.integer(BP_raw)))]
    matched <- merge(dt[CHR %in% 1:22 & !is.na(BP)], target_pos_dt, by = c("CHR", "BP"))
  }

  matched[, `:=`(
    EA   = toupper(as.character(EA)), NEA = toupper(as.character(NEA)),
    BETA = if (use_or) suppressWarnings(log(as.numeric(BETA_raw))) else suppressWarnings(as.numeric(BETA_raw)),
    SE   = suppressWarnings(as.numeric(SE_raw)), P = suppressWarnings(as.numeric(P_raw)),
    MLP  = suppressWarnings(as.numeric(MLP_raw)), EAF = suppressWarnings(as.numeric(EAF_raw)),
    CI_lo = suppressWarnings(as.numeric(CI_lo)), CI_hi = suppressWarnings(as.numeric(CI_hi))
  )]
  matched[!is.finite(P) & is.finite(MLP), P := 10^(-MLP)]
  need_se <- !is.finite(matched$SE) | matched$SE <= 0
  if (any(need_se)) {
    if (use_or) {
      ok <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_lo > 0 & matched$CI_hi > matched$CI_lo
      matched[ok, SE := (log(CI_hi) - log(CI_lo)) / (2 * qnorm(0.975))]
    } else {
      ok <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_hi > matched$CI_lo
      matched[ok, SE := (CI_hi - CI_lo) / (2 * qnorm(0.975))]
    }
    need2 <- (!is.finite(matched$SE) | matched$SE <= 0) & is.finite(matched$BETA) & abs(matched$BETA) > 0 & is.finite(matched$P) & matched$P > 0 & matched$P < 1
    matched[need2, SE := abs(BETA / qnorm(P / 2, lower.tail = FALSE))]
  }
  matched <- matched[is.finite(BETA) & is.finite(SE) & SE > 0 & !is.na(EA) & !is.na(NEA)]
  matched[!is.finite(P), P := 2 * pnorm(-abs(BETA / SE))]
  matched <- matched[order(P)][!duplicated(SNP)]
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
       F_cond_cluster = F_cond[1], F_cond_cov = min(F_cond[-1]), Q_A = Q_A, Q_A_p = Q_A_p)
}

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

# ==============================================================================
# 统一抽取 Fix 1 + Fix 2 所需的目标 SNP 统计量（仅 ~800 SNP，速度极快）
# ==============================================================================
glyc_ivs    <- fread(file.path(ext_dir, "Glycemic_Clumped_IVs.tsv"))
suz_mah_all <- fread(file.path(ext_dir, "Suzuki_Mahajan2018_noUKBB_Clumped_IVs.tsv"))
all_snps    <- unique(c(glyc_ivs$SNP, suz_mah_all$Index_SNV))
pos_dt      <- bim_full[SNP_1kg %in% all_snps, .(CHR, BP, SNP = SNP_1kg)][!duplicated(paste(CHR, BP))]

message("Loading 6 outcome GWAS and 4 covariate GWAS on ", length(all_snps), " IVs...")
out_stats <- lapply(names(outcome_paths), function(nm) read_gwas_snps(outcome_paths[[nm]], all_snps, pos_dt))
names(out_stats) <- names(outcome_paths)

cov_stats_cl <- lapply(names(cov_paths), function(cn) read_gwas_snps(cov_paths[[cn]], all_snps, pos_dt))
names(cov_stats_cl) <- names(cov_paths)

arms_cfg <- list(Discovery = c(AAA = "AAA_Disc", CAD = "CAD_Disc"),
                 MVP_EUR   = c(AAA = "AAA_MVP",  CAD = "CAD_MVP"),
                 FinnGen   = c(AAA = "AAA_FG",   CAD = "CAD_FG"))

# ==============================================================================
# FIX 1: 连续血糖与胰岛功能性状 MR — 剔除 TCF7L2 (chr10:114-115.5 Mb) 敏感性分析
# ==============================================================================
message("\n=== FIX 1: Continuous Glycemic MR Excluding TCF7L2 ===")
glyc_notcf <- glyc_ivs[!(CHR == 10L & BP >= 114000000L & BP <= 115500000L)]
fix1_list <- list()
for (tr in unique(glyc_notcf$Trait)) {
  exp_d <- glyc_notcf[Trait == tr, .(SNP, EA, NEA, EAF, BETA, SE)]
  for (an in names(arms_cfg)) {
    for (dis in c("AAA", "CAD")) {
      st <- run_mr_estimators(harmonize_mr(exp_d, out_stats[[arms_cfg[[an]][[dis]]]]))
      if (!is.null(st)) { st[, `:=`(Arm = an, Trait = tr, Subset = "Excl_TCF7L2", Outcome = dis)]; fix1_list[[length(fix1_list) + 1L]] <- st }
    }
  }
}
fix1_full <- rbindlist(fix1_list)
setcolorder(fix1_full, c("Arm", "Trait", "Subset", "Outcome"))
fwrite(fix1_full, file.path(fix_dir, "Fix1_Glycemic_MR_Excl_TCF7L2_Full.tsv"), sep = "\t")

fix1_cmp <- merge(
  fix1_full[Outcome == "AAA", .(Arm, Trait, Subset, n_ivs_AAA = n_ivs, median_F = round(median_F, 1),
                                beta_AAA = ivw_beta, se_AAA = ivw_se, or_AAA = ivw_or, p_AAA = ivw_p,
                                wm_p_AAA = wm_p, egger_int_p_AAA = egger_int_p)],
  fix1_full[Outcome == "CAD", .(Arm, Trait, Subset, n_ivs_CAD = n_ivs,
                                beta_CAD = ivw_beta, se_CAD = ivw_se, or_CAD = ivw_or, p_CAD = ivw_p,
                                wm_p_CAD = wm_p, egger_int_p_CAD = egger_int_p)],
  by = c("Arm", "Trait", "Subset")
)
fix1_cmp[, `:=`(Z_diff = (beta_AAA - beta_CAD) / sqrt(se_AAA^2 + se_CAD^2))]
fix1_cmp[, P_diff := 2 * pnorm(-abs(Z_diff))]
fwrite(fix1_cmp, file.path(fix_dir, "Fix1_Glycemic_MR_Excl_TCF7L2_AAA_vs_CAD.tsv"), sep = "\t")

# ==============================================================================
# FIX 2: Cluster-Only IV MVMR（仅用分簇自身变异，0 非分簇协变量 IV；Suzuki & Mahajan 双权重）
# ==============================================================================
message("\n=== FIX 2: Cluster-Only IV MVMR (Suzuki2024 & Mahajan2018_noUKBB Weights) ===")
target_clusters <- c("Beta cell +PI", "Beta cell -PI", "Residual glycaemic",
                     "Metabolic syndrome", "Body fat", "Obesity", "Lipodystrophy", "All_T2D_Pooled")
fix2_list <- list()
for (w_src in c("Suzuki2024_EUR", "Mahajan2018_noUKBB")) {
  for (cl_nm in target_clusters) {
    subsets <- if (cl_nm %in% c("Beta cell +PI", "All_T2D_Pooled")) c("Full", "Excl_TCF7L2") else "Full"
    for (ss in subsets) {
      d_cl <- suz_mah_all[Cluster == cl_nm]
      if (ss == "Excl_TCF7L2") d_cl <- d_cl[!(Chr == 10L & Pos_b37 >= 114000000L & Pos_b37 <= 115500000L)]
      if (w_src == "Suzuki2024_EUR") {
        base_d <- d_cl[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele,
                           b_T2D = as.numeric(EUR_Beta_T2D), se_T2D = as.numeric(EUR_SE_T2D))]
      } else {
        base_d <- d_cl[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele,
                           b_T2D = as.numeric(Beta_Mah_aligned), se_T2D = as.numeric(SE_noUKB))]
      }
      base_d <- base_d[is.finite(b_T2D) & is.finite(se_T2D) & se_T2D > 0][!duplicated(SNP)]
      for (cn in names(cov_stats_cl)) {
        dat <- align_to_ref(base_d, cov_stats_cl[[cn]], cn)
        if (nrow(dat) <= 3L) next
        for (an in names(arms_cfg)) {
          for (dis in c("AAA", "CAD")) {
            d_out <- align_to_ref(dat, out_stats[[arms_cfg[[an]][[dis]]]], "OUT")
            if (nrow(d_out) <= 3L) next
            b_cols <- c("b_T2D", paste0("b_", cn)); se_cols <- c("se_T2D", paste0("se_", cn))
            res <- run_mvmr_sw(as.matrix(d_out[, ..b_cols]), as.matrix(d_out[, ..se_cols]), d_out$b_OUT, d_out$se_OUT)
            if (!is.null(res)) {
              fix2_list[[length(fix2_list) + 1L]] <- data.table(
                Weight_Source = w_src, Arm = an, Cluster = cl_nm, Subset = ss, Covariate = cn, Outcome = dis,
                n_cluster_ivs = res$n_ivs, F_cond_cluster = res$F_cond_cluster, F_cond_cov = res$F_cond_cov,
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
}
fix2_full <- rbindlist(fix2_list)
fwrite(fix2_full, file.path(fix_dir, "Fix2_ClusterOnly_MVMR_Full.tsv"), sep = "\t")

fix2_cmp <- merge(
  fix2_full[Outcome == "AAA", .(Weight_Source, Arm, Cluster, Subset, Covariate, n_cl = n_cluster_ivs,
                                F_cl = round(F_cond_cluster, 1), F_cov = round(F_cond_cov, 1),
                                beta_AAA = mvmr_beta, se_AAA = mvmr_se, or_AAA = mvmr_or, p_AAA = mvmr_p, Q_A_p_AAA = Q_A_p)],
  fix2_full[Outcome == "CAD", .(Weight_Source, Arm, Cluster, Subset, Covariate,
                                beta_CAD = mvmr_beta, se_CAD = mvmr_se, or_CAD = mvmr_or, p_CAD = mvmr_p, Q_A_p_CAD = Q_A_p)],
  by = c("Weight_Source", "Arm", "Cluster", "Subset", "Covariate")
)
fix2_cmp[, `:=`(Z_diff = (beta_AAA - beta_CAD) / sqrt(se_AAA^2 + se_CAD^2))]
fix2_cmp[, P_diff := 2 * pnorm(-abs(Z_diff))]
fwrite(fix2_cmp, file.path(fix_dir, "Fix2_ClusterOnly_MVMR_AAA_vs_CAD.tsv"), sep = "\t")

# ==============================================================================
# FIX 3: 96 个独立 Q_het 位点升级为高检验力 Suzuki 2024 EUR T2D 共定位
# ==============================================================================
message("\n=== FIX 3: 96 Q_het Loci Upgraded Colocalization With Full Suzuki 2024 EUR T2D ===")
q96_ann <- fread(file.path(ext_dir, "Res4_Q96_T2D_Glycemic_Annotation.tsv"))
q96_win <- q96_ann[, .(SNP_lead = SNP, CHR = as.integer(CHR),
                       START = as.integer(pmax(1L, BP - 250000L)),
                       STOP  = as.integer(BP + 250000L))]
setkey(q96_win, CHR, START, STOP)

bim_win <- copy(bim_full[, .(CHR = as.integer(CHR), BP = as.integer(BP), SNP = SNP_1kg,
                             START = as.integer(BP), STOP = as.integer(BP))])
bim_win <- foverlaps(bim_win, q96_win, by.x = c("CHR", "START", "STOP"), nomatch = 0L)
bim_win_map <- unique(bim_win[, .(SNP, CHR, BP, SNP_lead, key_pos = paste0(CHR, ":", BP))])

# 提取 AAA_Disc (GRCh37) 与 CAD_Disc (via rsid -> GRCh37)
dtA <- fread(outcome_paths[["AAA_Disc"]], select = c("chr", "pos", "alt", "ref", "Effectsize", "Effectsize_SD", "pvalue", "AF"))
setnames(dtA, c("CHR", "BP", "EA", "NEA", "BETA", "SE", "P", "EAF"))
dtA[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR), ignore.case = TRUE))),
           BP = suppressWarnings(as.integer(BP)), BETA = suppressWarnings(as.numeric(BETA)),
           SE = suppressWarnings(as.numeric(SE)), P = suppressWarnings(as.numeric(P)))]
dtA <- dtA[CHR %in% 1:22 & !is.na(BP) & is.finite(BETA) & is.finite(SE) & SE > 0]
dtA[, `:=`(START = BP, STOP = BP)]
reg_AAA <- foverlaps(dtA, q96_win, by.x = c("CHR", "START", "STOP"), nomatch = 0L)[, `:=`(
  EA = toupper(EA), NEA = toupper(NEA), key_pos = paste0(CHR, ":", BP))]

dtC <- fread(outcome_paths[["CAD_Disc"]], select = c("rsid", "effect_allele", "other_allele", "beta", "standard_error", "p_value"))
setnames(dtC, c("SNP", "EA", "NEA", "BETA", "SE", "P"))
dtC[, `:=`(BETA = suppressWarnings(as.numeric(BETA)), SE = suppressWarnings(as.numeric(SE)), P = suppressWarnings(as.numeric(P)))]
dtC <- dtC[SNP %in% bim_win_map$SNP & is.finite(BETA) & is.finite(SE) & SE > 0]
reg_CAD <- merge(dtC, bim_win_map, by = "SNP", allow.cartesian = TRUE)[, `:=`(EA = toupper(EA), NEA = toupper(NEA))]

# 提取全量 Suzuki 2024 EUR T2D 在 96 个 +-250kb 窗口中的统计量
message("  Reading full Suzuki 2024 EUR T2D in 96 +-250kb windows...")
if (grepl("\\.zip$", suz_t2d_f, ignore.case = TRUE)) {
  zl <- unzip(suz_t2d_f, list = TRUE)
  ent <- zl$Name[!grepl("^__MACOSX|/$", zl$Name)]
  ent <- ent[which.max(zl$Length[match(ent, zl$Name)])]
  suz_raw <- fread(cmd = sprintf("unzip -p %s %s", shQuote(suz_t2d_f), shQuote(ent)),
                   select = c("Chromsome", "Position", "EffectAllele", "NonEffectAllele", "Beta", "SE", "Pval"))
} else {
  suz_raw <- fread(suz_t2d_f, select = c("Chromsome", "Position", "EffectAllele", "NonEffectAllele", "Beta", "SE", "Pval"))
}
setnames(suz_raw, c("CHR", "BP", "EA", "NEA", "BETA", "SE", "P"))
suz_raw[, `:=`(CHR = suppressWarnings(as.integer(CHR)), BP = suppressWarnings(as.integer(BP)),
               BETA = suppressWarnings(as.numeric(BETA)), SE = suppressWarnings(as.numeric(SE)),
               P = suppressWarnings(as.numeric(P)))]
suz_raw <- suz_raw[CHR %in% 1:22 & !is.na(BP) & is.finite(BETA) & is.finite(SE) & SE > 0]
suz_raw[, `:=`(START = BP, STOP = BP)]
reg_SUZ <- foverlaps(suz_raw, q96_win, by.x = c("CHR", "START", "STOP"), nomatch = 0L)[, `:=`(
  EA = toupper(EA), NEA = toupper(NEA), key_pos = paste0(CHR, ":", BP))]

# 计算 +-100kb 内 Suzuki 2024 T2D 最小 P
suz_100 <- merge(reg_SUZ, q96_ann[, .(SNP_lead = SNP, BP_lead = BP)], by = "SNP_lead")[abs(BP - BP_lead) <= 100000L]
top_suz <- suz_100[, .(minP100k_SuzukiT2D = min(P, na.rm = TRUE)), by = SNP_lead]
q96_suz_ann <- merge(q96_ann[, .(SNP, locus, CHR, BP, qhet_class, Z_AAA, Z_CAD, P_Q,
                                 Suzuki_Hit_500kb, Suzuki_Hit_100kb, Nearest_Suzuki_SNP, Nearest_Locus, Dist_kb, Nearest_Cluster)],
                     top_suz, by.x = "SNP", by.y = "SNP_lead", all.x = TRUE)

run_cc_coloc <- function(d1, d2) {
  d1 <- d1[!duplicated(key_pos)]; d2 <- d2[!duplicated(key_pos)]
  m <- merge(d1[, .(key_pos, EA1 = EA, NEA1 = NEA, b1 = BETA, se1 = SE)],
             d2[, .(key_pos, EA2 = EA, NEA2 = NEA, b2 = BETA, se2 = SE)], by = "key_pos")
  m[, al := fifelse(EA1 == EA2 & NEA1 == NEA2, 1L, fifelse(EA1 == NEA2 & NEA1 == EA2, -1L, 0L))]
  m <- m[al != 0L & !is_pal(EA1, NEA1)]
  if (nrow(m) < 20L) return(list(nsnps = nrow(m), PP.H3 = NA_real_, PP.H4 = NA_real_))
  m[, b2 := al * b2]
  res <- suppressMessages(suppressWarnings(tryCatch(
    coloc.abf(list(snp = m$key_pos, beta = m$b1, varbeta = m$se1^2, type = "cc"),
              list(snp = m$key_pos, beta = m$b2, varbeta = m$se2^2, type = "cc")),
    error = function(e) NULL)))
  if (is.null(res)) return(list(nsnps = nrow(m), PP.H3 = NA_real_, PP.H4 = NA_real_))
  list(nsnps = nrow(m), PP.H3 = as.numeric(res$summary["PP.H3.abf"]), PP.H4 = as.numeric(res$summary["PP.H4.abf"]))
}

# 对所有 +-100kb minP < 1e-5 或 Suzuki_Hit_100kb == TRUE 的位点跑 coloc.abf + 3-trait HyPrColoc
test_loci <- q96_suz_ann[(!is.na(minP100k_SuzukiT2D) & minP100k_SuzukiT2D < 1e-5) | Suzuki_Hit_100kb == TRUE, SNP]
message(sprintf("  Testing %d / 96 Q_het loci against full Suzuki 2024 EUR T2D...", length(test_loci)))

fix3_rows <- list()
for (sl in test_loci) {
  rq <- q96_suz_ann[SNP == sl][1]
  dA <- reg_AAA[SNP_lead == sl]; dC <- reg_CAD[SNP_lead == sl]; dT <- reg_SUZ[SNP_lead == sl]
  cA <- run_cc_coloc(dA, dT); cC <- run_cc_coloc(dC, dT)
  hp_tr <- NA_character_; hp_pp <- NA_real_; hp_snp <- NA_character_
  if (has_hypr) {
    m3 <- merge(dA[!duplicated(key_pos), .(key_pos, EA_A = EA, NEA_A = NEA, bA = BETA, seA = SE)],
                dC[!duplicated(key_pos), .(key_pos, EA_C = EA, NEA_C = NEA, bC = BETA, seC = SE)], by = "key_pos")
    m3 <- merge(m3, dT[!duplicated(key_pos), .(key_pos, EA_T = EA, NEA_T = NEA, bT = BETA, seT = SE)], by = "key_pos")
    m3[, `:=`(alC = fifelse(EA_C == EA_A & NEA_C == NEA_A, 1L, fifelse(EA_C == NEA_A & NEA_C == EA_A, -1L, 0L)),
              alT = fifelse(EA_T == EA_A & NEA_T == NEA_A, 1L, fifelse(EA_T == NEA_A & NEA_T == EA_A, -1L, 0L)))]
    m3 <- m3[alC != 0L & alT != 0L & !is_pal(EA_A, NEA_A)]
    if (nrow(m3) >= 20L) {
      bm <- as.matrix(m3[, .(AAA = bA, CAD = alC * bC, Suzuki_T2D = alT * bT)])
      sm <- as.matrix(m3[, .(AAA = seA, CAD = seC, Suzuki_T2D = seT)])
      rownames(bm) <- rownames(sm) <- m3$key_pos
      hp <- tryCatch(hyprcoloc::hyprcoloc(bm, sm, trait.names = c("AAA", "CAD", "Suzuki_T2D"), snp.id = m3$key_pos), error = function(e) NULL)
      if (!is.null(hp) && !is.null(hp$results)) {
        hr <- hp$results[1, ]; hp_tr <- as.character(hr$traits); hp_pp <- as.numeric(hr$posterior_prob); hp_snp <- as.character(hr$candidate_snp)
      }
    }
  }
  fix3_rows[[length(fix3_rows) + 1L]] <- data.table(
    SNP = sl, locus = rq$locus, CHR = rq$CHR, BP = rq$BP, qhet_class = rq$qhet_class,
    Z_AAA = rq$Z_AAA, Z_CAD = rq$Z_CAD,
    Nearest_Locus = rq$Nearest_Locus, Dist_kb = rq$Dist_kb, Nearest_Cluster = rq$Nearest_Cluster,
    minP100k_SuzukiT2D = rq$minP100k_SuzukiT2D,
    nsnps_AAA = cA$nsnps, PPH4_AAA = cA$PP.H4, PPH3_AAA = cA$PP.H3,
    nsnps_CAD = cC$nsnps, PPH4_CAD = cC$PP.H4, PPH3_CAD = cC$PP.H3,
    HyPr_Cluster = hp_tr, HyPr_PP = hp_pp, HyPr_CandPos = hp_snp
  )
}
fix3_coloc <- rbindlist(fix3_rows)
fwrite(q96_suz_ann, file.path(fix_dir, "Fix3_Q96_Suzuki2024_T2D_Annotation.tsv"), sep = "\t")
fwrite(fix3_coloc,  file.path(fix_dir, "Fix3_Q96_Suzuki2024_T2D_Coloc.tsv"), sep = "\t")

# ==============================================================================
# 写入完整可读汇总报告文件
# ==============================================================================
sink(file.path(fix_dir, "Step4_Fixes_Summary_Report.txt"))
cat("=== FIX 1: Continuous Glycemic MR EXCLUDING TCF7L2 (chr10:114-115.5 Mb) ===\n")
print(fix1_cmp[, .(Arm, Trait, nA = n_ivs_AAA, medF = median_F,
                   OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                   OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3),
                   Z_diff = round(Z_diff, 2), P_diff = signif(P_diff, 3))])

cat("\n=== FIX 2A: Cluster-Only IV MVMR (Suzuki2024_EUR Weights, Key Clusters) ===\n")
print(fix2_cmp[Weight_Source == "Suzuki2024_EUR" & Cluster %in% c("Beta cell +PI", "Beta cell -PI", "Metabolic syndrome", "Obesity", "Lipodystrophy"),
               .(Arm, Cluster, Subset, Cov = Covariate, n_cl, F_cl, F_cov,
                 OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                 OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3), P_diff = signif(P_diff, 3))])

cat("\n=== FIX 2B: Cluster-Only IV MVMR (Mahajan2018_noUKBB Weights, Beta cell +PI / -PI / MetS / Lipo / Obesity) ===\n")
print(fix2_cmp[Weight_Source == "Mahajan2018_noUKBB" & Cluster %in% c("Beta cell +PI", "Beta cell -PI", "Metabolic syndrome", "Obesity", "Lipodystrophy"),
               .(Arm, Cluster, Subset, Cov = Covariate, n_cl, F_cl, F_cov,
                 OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                 OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3), P_diff = signif(P_diff, 3))])

cat("\n=== FIX 3: Q96 Colocalization With Full Suzuki 2024 EUR T2D (Tested =", nrow(fix3_coloc), "loci; Showing PPH4 >= 0.50 or HyPr >= 0.50) ===\n")
print(fix3_coloc[PPH4_AAA >= 0.50 | PPH4_CAD >= 0.50 | (!is.na(HyPr_PP) & HyPr_PP >= 0.50),
                 .(SNP, CHR, qhet_class, Nearest_Locus, Nearest_Cluster,
                   minP_T2D = signif(minP100k_SuzukiT2D, 2),
                   PPH4_AAA = round(PPH4_AAA, 3), PPH4_CAD = round(PPH4_CAD, 3),
                   HyPr_Cluster, HyPr_PP = round(HyPr_PP, 3))][order(-pmax(PPH4_AAA, PPH4_CAD, na.rm = TRUE))])
sink()

message("Step 4 fixes complete! All files written to: ", fix_dir)