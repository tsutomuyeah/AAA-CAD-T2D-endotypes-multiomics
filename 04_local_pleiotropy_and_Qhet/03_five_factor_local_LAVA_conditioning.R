library(data.table)
library(GenomicSEM)
library(LAVA, lib.loc = "~/R_LAVA_lib")

# ==================== 0. 路径配置 ====================
proj_dir   <- "~/CAD"
rf_dir     <- file.path(proj_dir, "p0_risk_factors")
ld_dir     <- file.path(proj_dir, "eur_w_ld_chr")
hm3_list   <- file.path(proj_dir, "w_hm3.snplist")
ref_dir    <- file.path(proj_dir, "lava_ref")
loc_file   <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
ref_prefix <- file.path(ref_dir,  "1000G_EUR")

munge_out  <- file.path(proj_dir, "munged_outcomes")
res3a_dir  <- file.path(proj_dir, "results_phase3A_LAVA")
p0_dir     <- file.path(proj_dir, "results_P0_fixes")

rf_hm3_dir <- file.path(p0_dir, "rf_hm3_formatted")
rf_munge   <- file.path(p0_dir, "munged_rf5")
rf_lava5   <- file.path(p0_dir, "lava_rf5_5col")
rf_log_dir <- file.path(p0_dir, "ldsc_rf_logs")

for (d in c(rf_hm3_dir, rf_munge, rf_lava5, rf_log_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(8L, parallel::detectCores() - 1L))

close_ldsc_logs <- function() {
  con_tab <- showConnections(all = FALSE)
  if (nrow(con_tab) > 0) {
    ids <- as.integer(rownames(con_tab)[grepl("_ldsc\\.log$", con_tab[, "description"])])
    for (cid in ids) try(close(getConnection(cid)), silent = TRUE)
  }
}

# 自动查找 5 个风险因素源文件（兼容直接在 p0_risk_factors 或 EUR_stratified 子目录）
find_rf <- function(pat) {
  hits <- list.files(rf_dir, pattern = pat, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  stopifnot("Cannot find risk factor file matching pattern" = length(hits) > 0)
  hits[1]
}
f_sbp    <- find_rf("GCST90310294\\.h\\.tsv\\.gz$")
f_lpa    <- find_rf("GCST90468081\\.tsv\\.gz$")
f_t2d    <- find_rf("Suzuki\\.Nature2024\\.T2DGGI\\.EUR\\.sumstats\\.(zip|txt|tsv|gz)$")
f_cigday <- find_rf("GSCAN_CigDay_2022_GWAS_SUMMARY_STATS_EUR\\.txt\\.gz$")
f_smkinit <- find_rf("GSCAN_SmkInit_2022_GWAS_SUMMARY_STATS_EUR\\.txt\\.gz$")

message("Detected 5 classical risk factor files:")
for (nm in c("SBP", "Lp_a", "T2D", "CigDay", "SmkInit")) {
  message(sprintf("  %-7s -> %s", nm, get(paste0("f_", tolower(sub("_", "", nm))))))
}

# ==================== 1. 读入参考 SNP 表与 100 个目标区块（97 FDR + 旗舰） ====================
hm3_snps <- unique(as.character(fread(hm3_list, select = 1L)[[1]]))
bim      <- fread(paste0(ref_prefix, ".bim"), header = FALSE,
                  col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
bim[, `:=`(A1_ref = toupper(A1_ref), A2_ref = toupper(A2_ref))]
bim_bi   <- bim[CHR %in% 1:22 & nchar(A1_ref) == 1L & nchar(A2_ref) == 1L & !duplicated(SNP)]
ref_id_set <- bim_bi$SNP

loci_all   <- read.loci(loc_file)
p3a        <- fread(file.path(res3a_dir, "Phase3A_LAVA_AAA_vs_CAD_Merged_Summary.tsv"))
phactr_loc <- loci_all$LOC[loci_all$CHR == 6 & loci_all$START <= 12903957 & loci_all$STOP >= 12903957][1]
target_ids <- sort(unique(c(p3a[FDR_bivar < 0.05, locus], 1794L, 2079L, phactr_loc)))
loci_sub   <- loci_all[loci_all$LOC %in% target_ids, ]

target_snps <- unique(unlist(lapply(seq_len(nrow(loci_sub)), function(k) {
  bim_bi[CHR == loci_sub$CHR[k] & BP >= loci_sub$START[k] & BP <= loci_sub$STOP[k], SNP]
})))
message(sprintf("Locked %d target loci (%s SNPs in 1000G_EUR).", nrow(loci_sub), format(length(target_snps), big.mark = ",")))

comp_base <- function(x) chartr("ACGT", "TGCA", x)
alleles_ok <- function(a1, a2, r1, r2) {
  d <- (a1 == r1 & a2 == r2) | (a1 == r2 & a2 == r1)
  c1 <- comp_base(a1); c2 <- comp_base(a2)
  d | (c1 == r1 & c2 == r2) | (c1 == r2 & c2 == r1)
}

# ==================== 2. 统一格式化 5 大风险因素（输出 HM3 供 LDSC + 5列供 LAVA） ====================
save_dual <- function(dt, label) {
  # dt 需包含 SNP, A1, A2, BETA, SE, Z, P, N
  dt <- dt[is.finite(Z) & is.finite(N) & N > 0 & !duplicated(SNP)]
  f_h <- file.path(rf_hm3_dir, paste0(label, "_hm3.tsv.gz"))
  f_l <- file.path(rf_lava5,   paste0(label, ".lava.txt.gz"))
  dt_h <- dt[SNP %chin% hm3_snps, .(SNP, A1, A2, BETA, SE, Z, P, N)]
  dt_l <- dt[SNP %chin% target_snps, .(SNP, A1, A2, Z, N = as.integer(round(N)))]
  fwrite(dt_h, f_h, sep = "\t", compress = "gzip")
  fwrite(dt_l, f_l, sep = "\t", compress = "gzip")
  message(sprintf("  [%s] Saved HM3=%s SNPs | LAVA-100loci=%s SNPs (median N=%.0f)",
                  label, format(nrow(dt_h), big.mark = ","), format(nrow(dt_l), big.mark = ","), median(dt_h$N)))
}

# 2.1 SBP (GCST90310294.h.tsv.gz)
if (!file.exists(file.path(rf_lava5, "SBP.lava.txt.gz"))) {
  message("Formatting SBP (Keaton 2024)...")
  d <- fread(f_sbp, select = c("rsid", "effect_allele", "other_allele", "effect_allele_frequency",
                               "beta", "standard_error", "p_value", "n"),
             na.strings = c("NA", "#NA", "", "NaN"))
  setnames(d, c("SNP", "A1", "A2", "EAF", "BETA", "SE", "P", "N"))
  d <- d[SNP %chin% ref_id_set & nchar(A1) == 1L & nchar(A2) == 1L &
           (is.na(EAF) | (EAF >= 0.01 & EAF <= 0.99)) & is.finite(BETA) & is.finite(SE) & SE > 0]
  d[, `:=`(A1 = toupper(A1), A2 = toupper(A2), Z = BETA / SE)]
  save_dual(d, "SBP"); rm(d); gc(FALSE)
}

# 2.2 Lp(a) (GCST90468081.tsv.gz)
if (!file.exists(file.path(rf_lava5, "Lp_a.lava.txt.gz"))) {
  message("Formatting Lp_a (Loya 2025 UKB field 30790)...")
  d <- fread(f_lpa, select = c("rs_id", "effect_allele", "other_allele", "effect_allele_frequency",
                               "beta", "standard_error", "p_value", "n"),
             na.strings = c("NA", "#NA", "", "NaN"))
  setnames(d, c("SNP", "A1", "A2", "EAF", "BETA", "SE", "P", "N"))
  d <- d[SNP %chin% ref_id_set & nchar(A1) == 1L & nchar(A2) == 1L &
           (is.na(EAF) | (EAF >= 0.01 & EAF <= 0.99)) & is.finite(BETA) & is.finite(SE) & SE > 0]
  d[, `:=`(A1 = toupper(A1), A2 = toupper(A2), Z = BETA / SE)]
  save_dual(d, "Lp_a"); rm(d); gc(FALSE)
}

# 2.3 T2D (Suzuki 2024 EUR: GRCh37 坐标映射 -> 1000G_EUR rsID，注意官方拼写 Chromsome)
if (!file.exists(file.path(rf_lava5, "T2D.lava.txt.gz"))) {
  message("Formatting T2D (Suzuki 2024 EUR, mapping GRCh37 CHR:BP -> 1000G rsID)...")
  d <- fread(f_t2d, select = c("Chromsome", "Position", "EffectAllele", "NonEffectAllele",
                               "Beta", "SE", "EAF", "Pval", "Ncases", "Ncontrols", "Neff"),
             na.strings = c("NA", "#NA", "", "NaN"))
  setnames(d, c("CHR", "BP", "A1", "A2", "BETA", "SE", "EAF", "P", "Ncases", "Ncontrols", "Neff"))
  d <- d[CHR %in% 1:22 & nchar(A1) == 1L & nchar(A2) == 1L &
           is.finite(EAF) & EAF >= 0.01 & EAF <= 0.99 & is.finite(BETA) & is.finite(SE) & SE > 0]
  d[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
  bim_pos <- bim_bi[!duplicated(paste(CHR, BP, sep = ":"))]
  m <- merge(d, bim_pos[, .(CHR, BP, SNP, A1_ref, A2_ref)], by = c("CHR", "BP"))
  m <- m[alleles_ok(A1, A2, A1_ref, A2_ref)]
  stopifnot("T2D GRCh37 mapping matched too few SNPs (<500k) — check genome build!" = nrow(m) > 500000L)
  # 注意：LDSC 用 Neff (配合 sample.prev=0.5)，LAVA 二分类内部根据 info 文件的 cases/controls 缩放，N 填 Ncases+Ncontrols
  m[, `:=`(Z = BETA / SE, N = Neff, N_tot = Ncases + Ncontrols)]
  m <- m[is.finite(Z) & !duplicated(SNP)]
  fwrite(m[SNP %chin% hm3_snps, .(SNP, A1, A2, BETA, SE, Z, P, N = Neff)],
         file.path(rf_hm3_dir, "T2D_hm3.tsv.gz"), sep = "\t", compress = "gzip")
  fwrite(m[SNP %chin% target_snps, .(SNP, A1, A2, Z, N = as.integer(round(N_tot)))],
         file.path(rf_lava5, "T2D.lava.txt.gz"), sep = "\t", compress = "gzip")
  message(sprintf("  [T2D] Mapped %s SNPs -> HM3=%s | LAVA-100loci=%s (median Neff=%.0f)",
                  format(nrow(m), big.mark = ","), format(sum(m$SNP %chin% hm3_snps), big.mark = ","),
                  format(sum(m$SNP %chin% target_snps), big.mark = ","), median(m$Neff)))
  rm(d, m); gc(FALSE)
}

# 2.4 & 2.5 GSCAN CigDay & SmkInit
for (cfg in list(list(nm = "CigDay", fp = f_cigday), list(nm = "SmkInit", fp = f_smkini))) {
  if (!file.exists(file.path(rf_lava5, paste0(cfg$nm, ".lava.txt.gz")))) {
    message("Formatting ", cfg$nm, " (GSCAN 2022 EUR)...")
    d <- fread(cfg$fp, select = c("RSID", "EFFECT_ALLELE", "OTHER_ALLELE", "AF_1000G", "BETA", "SE", "P", "N"),
               na.strings = c("NA", "#NA", "", "NaN"))
    setnames(d, c("SNP", "A1", "A2", "EAF", "BETA", "SE", "P", "N"))
    d <- d[SNP %chin% ref_id_set & nchar(A1) == 1L & nchar(A2) == 1L &
             (is.na(EAF) | (EAF >= 0.01 & EAF <= 0.99)) & is.finite(BETA) & is.finite(SE) & SE > 0]
    d[, `:=`(A1 = toupper(A1), A2 = toupper(A2), Z = BETA / SE)]
    save_dual(d, cfg$nm); rm(d); gc(FALSE)
  }
}

# ==================== 3. Munge 5 大经典风险因素并跑 9 性状联合 LDSC ====================
rf_names <- c("SBP", "Lp_a", "T2D", "CigDay", "SmkInit")
old_wd <- getwd()
setwd(rf_munge)
on.exit(setwd(old_wd), add = TRUE)

todo_rf <- rf_names[!file.exists(file.path(rf_munge, paste0(rf_names, ".sumstats.gz")))]
if (length(todo_rf) > 0) {
  munge(
    files       = file.path(rf_hm3_dir, paste0(todo_rf, "_hm3.tsv.gz")),
    hm3         = hm3_list,
    trait.names = todo_rf,
    N           = NULL,
    maf.filter  = 0.01,
    log.name    = "munge_rf5"
  )
}
setwd(old_wd)

out4_names <- c("AAA_AAAgen", "CAD_Aragam", "AAA_MVP", "CAD_MVP")
all9_names <- c(out4_names, rf_names)
ldsc9_rds  <- file.path(p0_dir, "P0_LDSC_9traits_4Outcomes_5RiskFactors.rds")

if (file.exists(ldsc9_rds)) {
  ldsc9 <- readRDS(ldsc9_rds)
} else {
  message("\n=== Running 9-Trait Joint LDSC (4 Outcomes + 5 Classical Risk Factors) ===")
  setwd(rf_log_dir)
  traits9 <- c(
    file.path(munge_out, paste0(out4_names, ".sumstats.gz")),
    file.path(rf_munge,  paste0(rf_names,   ".sumstats.gz"))
  )
  # T2D 已使用 Neff -> sample.prev = 0.5, population.prev = 0.10
  ldsc9 <- ldsc(
    traits          = traits9,
    sample.prev     = c(0.5, 0.5, 0.5, 0.5, NA, NA, 0.50, NA, NA),
    population.prev = c(0.015, 0.060, 0.015, 0.060, NA, NA, 0.10, NA, NA),
    ld              = ld_dir,
    wld             = ld_dir,
    trait.names     = all9_names,
    stand           = TRUE
  )
  close_ldsc_logs()
  setwd(proj_dir)
  dimnames(ldsc9$S)       <- list(all9_names, all9_names)
  dimnames(ldsc9$S_Stand) <- list(all9_names, all9_names)
  dimnames(ldsc9$I)       <- list(all9_names, all9_names)
  saveRDS(ldsc9, ldsc9_rds)
}

# 3.1 全球 5 大风险因素 Genomic SEM 4 潜因子表（含 T2D-AAA 悖论与吸烟分化直接证据！）
subset_SV3 <- function(obj, keep3) {
  idx <- match(keep3, colnames(obj$S))
  p   <- ncol(obj$S)
  mid <- matrix(0L, p, p)
  mid[lower.tri(mid, diag = TRUE)] <- seq_len(p * (p + 1L) / 2L)
  mid[upper.tri(mid)] <- t(mid)[upper.tri(mid)]
  v_idx <- mid[idx, idx][lower.tri(mid[idx, idx], diag = TRUE)]
  list(S = obj$S[idx, idx], V = obj$V[v_idx, v_idx], I = obj$I[idx, idx])
}

latent_4f <- function(S, V, I) {
  s11 <- S[1,1]; s21 <- S[2,1]; s31 <- S[3,1]; s22 <- S[2,2]; s32 <- S[3,2]; s33 <- S[3,3]
  r12 <- s21 / sqrt(s11 * s22); r13 <- s31 / sqrt(s11 * s33); r23 <- s32 / sqrt(s22 * s33)
  d_sh <- sqrt(2 * (1 + r12)); d_dv <- sqrt(2 * (1 - r12)); den <- sqrt(1 - r12^2)
  rg_sh <- (r13 + r23) / d_sh; rg_div <- (r13 - r23) / d_dv
  rg_au <- (r13 - r12 * r23) / den; rg_cu <- (r23 - r12 * r13) / den
  diff  <- r13 - r23

  dr12 <- c(-0.5*r12/s11, 1/sqrt(s11*s22), 0, -0.5*r12/s22, 0, 0)
  dr13 <- c(-0.5*r13/s11, 0, 1/sqrt(s11*s33), 0, 0, -0.5*r13/s33)
  dr23 <- c(0, 0, 0, -0.5*r23/s22, 1/sqrt(s22*s33), -0.5*r23/s33)

  g_sh <- (dr13 + dr23) / d_sh - 0.5 * ((r13 + r23) / (d_sh * (1 + r12))) * dr12
  g_dv <- (dr13 - dr23) / d_dv + 0.5 * ((r13 - r23) / (d_dv * (1 - r12))) * dr12
  g_au <- (dr13 - r12 * dr23) / den + ((r12 * r13 - r23) / (den^3)) * dr12
  g_cu <- (dr23 - r12 * dr13) / den + ((r12 * r23 - r13) / (den^3)) * dr12
  se <- function(g) sqrt(max(0, as.numeric(t(g) %*% V %*% g)))
  se_aaa <- se(dr13); se_cad <- se(dr23); se_df <- se(dr13 - dr23)
  se_sh  <- se(g_sh); se_dv  <- se(g_dv); se_au <- se(g_au); se_cu <- se(g_cu)

  list(
    rg_AAA = r13, SE_AAA = se_aaa, P_AAA = 2*pnorm(-abs(r13/se_aaa)),
    rg_CAD = r23, SE_CAD = se_cad, P_CAD = 2*pnorm(-abs(r23/se_cad)),
    delta_rg = diff, SE_diff = se_df, P_diff = 2*pnorm(-abs(diff/se_df)),
    rg_Shared = rg_sh, P_Shared = 2*pnorm(-abs(rg_sh/se_sh)),
    rg_Div = rg_div, P_Div = 2*pnorm(-abs(rg_div/se_dv)),
    rg_AAA_uniq = rg_au, SE_AAA_uniq = se_au, P_AAA_uniq = 2*pnorm(-abs(rg_au/se_au)),
    rg_CAD_uniq = rg_cu, SE_CAD_uniq = se_cu, P_CAD_uniq = 2*pnorm(-abs(rg_cu/se_cu))
  )
}

rf_global <- rbindlist(lapply(list(c("AAA_AAAgen", "CAD_Aragam", "Discovery"),
                                   c("AAA_MVP",    "CAD_MVP",    "MVP_EUR")), function(cfg) {
  rbindlist(lapply(rf_names, function(rf) {
    sv <- subset_SV3(ldsc9, c(cfg[1], cfg[2], rf))
    as.data.table(c(list(arm = cfg[3], risk_factor = rf), latent_4f(sv$S, sv$V, sv$I)))
  }))
}))
message("\n=== Global Genetic Architecture of 5 Classical Risk Factors (AAA vs CAD & Cholesky) ===")
print(rf_global[, .(arm, risk_factor, rg_AAA = round(rg_AAA, 3), P_AAA = signif(P_AAA, 2),
                    rg_CAD = round(rg_CAD, 3), P_CAD = signif(P_CAD, 2),
                    delta_rg = round(delta_rg, 3), P_diff = signif(P_diff, 2),
                    rg_AAA_uniq = round(rg_AAA_uniq, 3), P_AAA_uniq = signif(P_AAA_uniq, 2),
                    rg_CAD_uniq = round(rg_CAD_uniq, 3), P_CAD_uniq = signif(P_CAD_uniq, 2))])
fwrite(rf_global, file.path(p0_dir, "P0_Global_ClassicalRiskFactors_AAA_vs_CAD.tsv"), sep = "\t")

# ==================== 4. 全量 100 区块的 5 大经典风险因素 LAVA 单因子与联合条件偏相关 ====================
ov9 <- cov2cor(ldsc9$I)
diag(ov9) <- 1.0

run_rf_lava_arm <- function(arm_name, aaa_phen, cad_phen, aaa_cases, aaa_ctrls, cad_cases, cad_ctrls) {
  out_single <- file.path(p0_dir, paste0("P0_LAVA_RiskFactors_Single_", arm_name, ".tsv"))
  out_joint  <- file.path(p0_dir, paste0("P0_LAVA_RiskFactors_Joint_",  arm_name, ".tsv"))

  pnames <- c(aaa_phen, cad_phen, rf_names)
  info_dt <- data.table(
    phenotype  = pnames,
    cases      = c(aaa_cases, cad_cases, NA_integer_, NA_integer_, 242283L,   NA_integer_, NA_integer_),
    controls   = c(aaa_ctrls, cad_ctrls, NA_integer_, NA_integer_, 1569730L,  NA_integer_, NA_integer_),
    prevalence = c(0.015,     0.060,     NA_real_,    NA_real_,    0.100,     NA_real_,    NA_real_),
    filename   = c(file.path(res3a_dir, "lava_sumstats", paste0(c(aaa_phen, cad_phen), ".lava.txt.gz")),
                   file.path(rf_lava5,  paste0(rf_names, ".lava.txt.gz")))
  )
  stopifnot(all(file.exists(info_dt$filename)))
  info_f <- file.path(p0_dir, paste0("info7_rf_", arm_name, ".txt"))
  ov_f   <- file.path(p0_dir, paste0("ov7_rf_",   arm_name, ".txt"))
  fwrite(info_dt, info_f, sep = "\t", na = "NA")
  write.table(ov9[pnames, pnames], ov_f, quote = FALSE, sep = "\t", row.names = TRUE, col.names = TRUE)

  message(sprintf("\n=== Running Classical Risk-Factor LAVA Conditioning: %s (%d loci) ===",
                  arm_name, nrow(loci_sub)))
  input <- process.input(input.info.file = info_f, sample.overlap.file = ov_f,
                         ref.prefix = ref_prefix, phenos = pnames)

  s_list <- list(); j_list <- list(); sk <- 0L; jk <- 0L
  for (i in seq_len(nrow(loci_sub))) {
    if (i %% 25 == 0 || i == nrow(loci_sub)) message(sprintf("  [%s] Locus %d / %d", arm_name, i, nrow(loci_sub)))
    loc <- tryCatch(suppressWarnings(process.locus(loci_sub[i, ], input)), error = function(e) NULL)
    if (is.null(loc) || !all(c(aaa_phen, cad_phen) %in% loc$phenos)) next

    u_res <- tryCatch(suppressWarnings(run.univ(loc)), error = function(e) NULL)
    if (is.null(u_res) || nrow(u_res) == 0) next
    u_dt <- as.data.table(u_res)
    pa <- u_dt[phen == aaa_phen, p]; pc <- u_dt[phen == cad_phen, p]
    if (length(pa) == 0 || length(pc) == 0 || is.na(pa) || is.na(pc) || pa >= 1e-4 || pc >= 1e-4) next

    b0 <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(aaa_phen, cad_phen))), error = function(e) NULL)
    if (is.null(b0) || nrow(b0) == 0) next
    rho_raw <- b0$rho[1]; p_raw <- b0$p[1]

    sig_rfs <- u_dt[phen %in% rf_names & p < 1e-4, phen]
    meta_loc <- data.table(locus = loc$id, chr = loc$chr, start = loc$start, stop = loc$stop,
                           rho_raw = rho_raw, p_raw = p_raw)

    # 1) 逐个单风险因素条件偏相关
    if (length(sig_rfs) == 0) {
      jk <- jk + 1L
      j_list[[jk]] <- cbind(meta_loc, data.table(
        conditioned_rfs = "NONE_SIG_RF", n_rf = 0L,
        pcor_joint = rho_raw, pcor_joint_p = p_raw, att_joint_capped = 0, sign_flip_joint = FALSE
      ))
      next
    }

    for (rf in sig_rfs) {
      b_a <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(rf, aaa_phen))), error = function(e) NULL)
      b_c <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(rf, cad_phen))), error = function(e) NULL)
      pc1 <- tryCatch(suppressWarnings(run.pcor(loc, target = c(aaa_phen, cad_phen), phenos = rf)), error = function(e) NULL)
      if (!is.null(pc1) && nrow(pc1) > 0) {
        pv <- if ("pcor" %in% names(pc1)) pc1$pcor[1] else pc1$rho[1]
        att <- if (is.finite(rho_raw) && abs(rho_raw) > 1e-6 && is.finite(pv)) {
          100 * (abs(rho_raw) - sign(rho_raw) * pv) / abs(rho_raw)
        } else NA_real_
        sk <- sk + 1L
        s_list[[sk]] <- cbind(meta_loc, data.table(
          risk_factor = rf,
          rho_RF_AAA  = if (!is.null(b_a) && nrow(b_a) > 0) b_a$rho[1] else NA_real_,
          p_RF_AAA    = if (!is.null(b_a) && nrow(b_a) > 0) b_a$p[1]   else NA_real_,
          rho_RF_CAD  = if (!is.null(b_c) && nrow(b_c) > 0) b_c$rho[1] else NA_real_,
          p_RF_CAD    = if (!is.null(b_c) && nrow(b_c) > 0) b_c$p[1]   else NA_real_,
          pcor        = pv,
          pcor_p      = pc1$p[1],
          att_raw     = att,
          att_capped  = fifelse(is.finite(att), pmin(pmax(att, -100), 100), NA_real_),
          sign_flip   = is.finite(rho_raw) & is.finite(pv) & (rho_raw * pv < 0)
        ))
      }
    }

    # 2) 联合条件偏相关（同时扣除该区块所有达标经典风险因素）
    pc_j <- tryCatch(suppressWarnings(run.pcor(loc, target = c(aaa_phen, cad_phen), phenos = sig_rfs)),
                     error = function(e) NULL)
    if (!is.null(pc_j) && nrow(pc_j) > 0) {
      pvj <- if ("pcor" %in% names(pc_j)) pc_j$pcor[1] else pc_j$rho[1]
      attj <- if (is.finite(rho_raw) && abs(rho_raw) > 1e-6 && is.finite(pvj)) {
        100 * (abs(rho_raw) - sign(rho_raw) * pvj) / abs(rho_raw)
      } else NA_real_
      jk <- jk + 1L
      j_list[[jk]] <- cbind(meta_loc, data.table(
        conditioned_rfs  = paste(sig_rfs, collapse = "+"),
        n_rf             = length(sig_rfs),
        pcor_joint       = pvj,
        pcor_joint_p     = pc_j$p[1],
        att_joint_capped = if (is.finite(attj)) min(max(attj, -100), 100) else NA_real_,
        sign_flip_joint  = is.finite(rho_raw) && is.finite(pvj) && (rho_raw * pvj < 0)
      ))
    }
  }

  s_dt <- rbindlist(s_list, fill = TRUE)
  j_dt <- rbindlist(j_list, fill = TRUE)
  fwrite(s_dt, out_single, sep = "\t")
  fwrite(j_dt, out_joint,  sep = "\t")
  message(sprintf("  [%s DONE] Single-RF rows=%d | Joint-RF loci=%d", arm_name, nrow(s_dt), nrow(j_dt)))
  list(single = s_dt, joint = j_dt)
}

res_rf_disc <- run_rf_lava_arm("Discovery", "AAA_AAAgen", "CAD_Aragam", 39221L, 1086107L, 181522L, 984168L)
res_rf_mvp  <- run_rf_lava_arm("MVP_EUR",   "AAA_MVP",    "CAD_MVP",    16289L, 427111L,  124302L, 300039L)

# 快速打印核心 Tier 2 & Tier 3 位点在扣除经典风险因素后的状态
key_check <- c(1084L, 1398L, 2474L, 1581L, 1852L, 1711L, 1712L, 1519L, 2076L, 1794L, 2079L, 731L, 11L)
message("\n=== Key Vascular / Antagonistic Loci After Joint Classical-RF Conditioning (Discovery) ===")
print(res_rf_disc$joint[locus %in% key_check][order(p_raw)])
