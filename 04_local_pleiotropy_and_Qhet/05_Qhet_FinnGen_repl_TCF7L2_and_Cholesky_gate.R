library(data.table)
library(GenomicSEM)
library(LAVA, lib.loc = "~/R_LAVA_lib")
library(coloc)
library(hyprcoloc)

# ==================== 0. 路径与基础参考表 ====================
proj_dir   <- "~/CAD"
res1_dir   <- file.path(proj_dir, "results_phase1")
res3a_dir  <- file.path(proj_dir, "results_phase3A_LAVA")
p0_dir     <- file.path(proj_dir, "results_P0_fixes")
qsnp_dir   <- file.path(p0_dir,   "P0_5_QSNP_GWAS")
fg_dir     <- file.path(proj_dir, "Finngen")
rf_dir     <- file.path(proj_dir, "p0_risk_factors")
gtex_dir   <- file.path(proj_dir, "GTEx")
mng_dir    <- file.path(proj_dir, "munged_outcomes")
rf_mng     <- file.path(p0_dir,   "munged_rf5")
ld_dir     <- file.path(proj_dir, "eur_w_ld_chr")
hm3_list   <- file.path(proj_dir, "w_hm3.snplist")
ref_dir    <- file.path(proj_dir, "lava_ref")
loc_file   <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
ref_prefix <- file.path(ref_dir,  "1000G_EUR")

out_dir    <- file.path(p0_dir, "P0_7_Final_Audit_Upgrade")
tmp_dir    <- file.path(out_dir, "tmp_work")
log_dir    <- file.path(out_dir, "ldsc_logs")
for (d in c(out_dir, tmp_dir, log_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

close_ldsc_logs <- function() {
  con_tab <- showConnections(all = FALSE)
  if (nrow(con_tab) > 0) {
    ids <- as.integer(rownames(con_tab)[grepl("_ldsc\\.log$", con_tab[, "description"])])
    for (cid in ids) try(close(getConnection(cid)), silent = TRUE)
  }
}

c_liab <- function(K, P = 0.5) {
  z <- dnorm(qnorm(1 - K))
  (K^2 * (1 - K)^2) / (P * (1 - P) * z^2)
}

bim <- fread(paste0(ref_prefix, ".bim"), header = FALSE,
             col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
bim[, `:=`(A1_ref = toupper(A1_ref), A2_ref = toupper(A2_ref))]
bim_bi <- bim[CHR %in% 1:22 & nchar(A1_ref) == 1L & nchar(A2_ref) == 1L & !duplicated(SNP)]
bim_np <- bim_bi[!((A1_ref == "A" & A2_ref == "T") | (A1_ref == "T" & A2_ref == "A") |
                   (A1_ref == "C" & A2_ref == "G") | (A1_ref == "G" & A2_ref == "C"))]
loci_all <- fread(loc_file)
hm3_snps <- unique(as.character(fread(hm3_list, select = 1L)[[1]]))

out_ldsc <- readRDS(file.path(res1_dir, "Outcome_7x7_LDSC.rds"))
all7_nms <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
              "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
dimnames(out_ldsc$S) <- list(all7_nms, all7_nms)
dimnames(out_ldsc$I) <- list(all7_nms, all7_nms)

align_to_ref <- function(dt, ref_dt) {
  if (!"EAF" %in% names(dt)) dt[, EAF := NA_real_]
  if (!"N"   %in% names(dt)) dt[, N   := NA_real_]
  m <- merge(dt[, .(SNP, A1 = toupper(A1), A2 = toupper(A2), BETA, SE, P, N, EAF)],
             ref_dt[, .(SNP, CHR, BP, A1_ref, A2_ref)], by = "SNP")
  c1 <- chartr("ACGT", "TGCA", m$A1); c2 <- chartr("ACGT", "TGCA", m$A2)
  m[, `:=`(
    same = (A1 == A1_ref & A2 == A2_ref) | (c1 == A1_ref & c2 == A2_ref),
    flip = (A1 == A2_ref & A2 == A1_ref) | (c1 == A2_ref & c2 == A1_ref)
  )]
  m[flip == TRUE, `:=`(BETA = -BETA, EAF = fifelse(is.finite(EAF), 1 - EAF, NA_real_))]
  m <- m[(same | flip) & is.finite(BETA) & is.finite(SE) & SE > 0 & !duplicated(SNP)]
  m[, .(SNP, CHR, BP, A1 = A1_ref, A2 = A2_ref, BETA, SE, Z = BETA / SE, P, N, EAF)]
}

load_fg_snps <- function(fname, target_snps, n_tot, ref_dt) {
  d <- fread(file.path(fg_dir, fname),
             select = c("ref", "alt", "rsids", "pval", "beta", "sebeta", "af_alt"),
             na.strings = c("NA", "", "NaN"), showProgress = FALSE)
  setnames(d, c("A2", "A1", "SNP", "P", "BETA", "SE", "EAF"))
  has_c <- grepl(",", d$SNP, fixed = TRUE)
  d_ok  <- d[!has_c & SNP %chin% target_snps]
  if (any(has_c)) {
    dc <- d[has_c]; sp <- strsplit(dc$SNP, ",", fixed = TRUE)
    dc_e <- dc[rep(seq_len(nrow(dc)), lengths(sp))]; dc_e[, SNP := unlist(sp)]
    d_ok <- rbind(d_ok, dc_e[SNP %chin% target_snps])
  }
  d_ok[, N := as.integer(n_tot)]
  align_to_ref(d_ok, ref_dt)
}

# ==================== 模块 1：FinnGen 0% 重叠 Q_SNP 复核 + 零共用对照 TAA 方向检验 ====================
message("\n=== MODULE 1: FinnGen 0%-Overlap Q_SNP Replication & Independent TAA Directionality Test ===")
qsnp_d <- fread(file.path(qsnp_dir, "P0_5_QSNP_Discovery_with_MVP_Validation.tsv"))
loc1589_snps <- bim_np[CHR == 10L & BP >= loci_all[LOC == 1589L, START] & BP <= loci_all[LOC == 1589L, STOP], SNP]
extra_landmarks <- c("rs11172113", "rs1892971", "rs2128739", "rs956129", "rs17293632",
                     "rs7903146", "rs7662070", "rs9349379", "rs35212307", "rs11661542")
snps_m12 <- unique(c(qsnp_d$SNP, loc1589_snps, extra_landmarks))
ref_m12  <- bim_bi[SNP %chin% snps_m12]

fg_aaa_m12 <- load_fg_snps("finngen_R13_I9_ABAORTANEUR.gz", snps_m12, 465124L, ref_m12)
fg_cad_m12 <- load_fg_snps("finngen_R13_I9_CORATHER.gz",    snps_m12, 463134L, ref_m12)
fg_taa_m12 <- load_fg_snps("finngen_R13_I9_THAORTANEUR.gz", snps_m12, 466194L, ref_m12)

# 计算 FinnGen 内部精确 Q_SNP (AAA_FinnGen vs CAD_FinnGen，与 Discovery 0% 重叠)
get_neff <- function(tr) median(fread(file.path(mng_dir, paste0(tr, ".sumstats.gz")), select = "N", showProgress = FALSE)$N, na.rm = TRUE)
n_fga <- get_neff("AAA_FinnGen"); n_fgc <- get_neff("CAD_FinnGen")
h_fga <- out_ldsc$S["AAA_FinnGen", "AAA_FinnGen"] / c_liab(0.015, 0.5)
h_fgc <- out_ldsc$S["CAD_FinnGen", "CAD_FinnGen"] / c_liab(0.060, 0.5)
i_aa  <- out_ldsc$I["AAA_FinnGen", "AAA_FinnGen"]
i_cc  <- out_ldsc$I["CAD_FinnGen", "CAD_FinnGen"]
i_ac  <- out_ldsc$I["AAA_FinnGen", "CAD_FinnGen"]
w_fga <- sqrt(n_fga * h_fga); w_fgc <- sqrt(n_fgc * h_fgc)
var_diff_fg <- (i_aa / (n_fga * h_fga)) + (i_cc / (n_fgc * h_fgc)) - (2 * i_ac / (w_fga * w_fgc))

# 合并 Discovery 101 Q_SNP 与 FinnGen AAA, CAD, TAA (全部分齐至同一 1000G A1_ref!)
q_fg <- merge(qsnp_d, fg_aaa_m12[, .(SNP, BETA_AAA_FG = BETA, SE_AAA_FG = SE, Z_AAA_FG = Z, P_AAA_FG = P)], by = "SNP", all.x = TRUE)
q_fg <- merge(q_fg,   fg_cad_m12[, .(SNP, BETA_CAD_FG = BETA, SE_CAD_FG = SE, Z_CAD_FG = Z, P_CAD_FG = P)], by = "SNP", all.x = TRUE)
q_fg <- merge(q_fg,   fg_taa_m12[, .(SNP, BETA_TAA_FG = BETA, SE_TAA_FG = SE, Z_TAA_FG = Z, P_TAA_FG = P)], by = "SNP", all.x = TRUE)

# 从原始 Discovery 文件补齐 Z_Q_Disc 符号（保持与 g_AAA - g_CAD 一致）
n_da <- get_neff("AAA_AAAgen"); n_dc <- get_neff("CAD_Aragam")
h_da <- out_ldsc$S["AAA_AAAgen", "AAA_AAAgen"] / c_liab(0.015, 0.5)
h_dc <- out_ldsc$S["CAD_Aragam", "CAD_Aragam"] / c_liab(0.060, 0.5)
q_fg[, Z_Q_Disc_signed := sign((Z_AAA_Disc / sqrt(n_da * h_da)) - (Z_CAD_Disc / sqrt(n_dc * h_dc))) * sqrt(Q_Disc)]
q_fg[, Z_Q_FG_signed   := ((Z_AAA_FG / w_fga) - (Z_CAD_FG / w_fgc)) / sqrt(var_diff_fg)]
q_fg[, `:=`(
  Q_FG   = Z_Q_FG_signed^2,
  P_Q_FG = pchisq(Z_Q_FG_signed^2, df = 1, lower.tail = FALSE),
  Q_dir_concord_FG = (Z_Q_Disc_signed * Z_Q_FG_signed) > 0,
  # 严格独立 TAA 方向：以 Discovery (AAAgen) 定义 AAA 增高侧，零共用对照！
  TAA_aligns_DiscAAA = (Z_AAA_Disc * Z_TAA_FG) > 0,
  TAA_aligns_DiscCAD = (Z_CAD_Disc * Z_TAA_FG) > 0,
  FG_both_opp_dir    = (Z_AAA_FG * Z_AAA_Disc > 0) & (Z_CAD_FG * Z_CAD_Disc > 0)
)]
setorder(q_fg, P_Q_Disc)
fwrite(q_fg, file.path(out_dir, "M1_QSNP_101Loci_FinnGen0Ov_and_IndependentTAA.tsv"), sep = "\t")

# 1A. 汇总严格 0% 重叠 FinnGen Q_SNP 复现率 + 二项检验
q_ok <- q_fg[is.finite(P_Q_FG)]
ant_ok <- q_ok[qsnp_class == "Antagonistic_OppositeSign_BothSig"]
b_all <- binom.test(sum(q_ok$Q_dir_concord_FG), nrow(q_ok), p = 0.5, alternative = "greater")
b_ant_q <- binom.test(sum(ant_ok$Q_dir_concord_FG), nrow(ant_ok), p = 0.5, alternative = "greater")
b_ant_opp <- binom.test(sum(ant_ok$FG_both_opp_dir), nrow(ant_ok), p = 0.25, alternative = "greater")

fg_rep_sum <- data.table(
  Set = c("All_101_QSNP_Loci", "44_Antagonistic_OppositeSign_BothSig"),
  N_in_FinnGen = c(nrow(q_ok), nrow(ant_ok)),
  Q_Direction_Concordant = c(sum(q_ok$Q_dir_concord_FG), sum(ant_ok$Q_dir_concord_FG)),
  Q_Dir_Pct = round(100 * c(mean(q_ok$Q_dir_concord_FG), mean(ant_ok$Q_dir_concord_FG)), 1),
  Binom_P_Qdir = c(b_all$p.value, b_ant_q$p.value),
  P_Q_FG_lt_005 = c(sum(q_ok$P_Q_FG < 0.05), sum(ant_ok$P_Q_FG < 0.05)),
  P_Q_FG_lt_010 = c(sum(q_ok$P_Q_FG < 0.10), sum(ant_ok$P_Q_FG < 0.10)),
  FG_Exact_Both_Signs_Match = c(sum(q_ok$FG_both_opp_dir), sum(ant_ok$FG_both_opp_dir)),
  FG_BothSig_P005_OppSign   = c(sum(q_ok$FG_both_opp_dir & q_ok$P_AAA_FG < 0.05 & q_ok$P_CAD_FG < 0.05),
                                sum(ant_ok$FG_both_opp_dir & ant_ok$P_AAA_FG < 0.05 & ant_ok$P_CAD_FG < 0.05)),
  Binom_P_ExactBothSigns_vs25pct = c(NA_real_, b_ant_opp$p.value)
)
fwrite(fg_rep_sum, file.path(out_dir, "M1A_FinnGen0Ov_QSNP_Replication_Summary.tsv"), sep = "\t")
message("1A. Strict 0%-overlap FinnGen Q_SNP Replication:")
print(fg_rep_sum)

# 1B. 独立 TAA 方向检验（Discovery AAA 定义方向，对比目标组与对照区块组 + Fisher 精确检验）
taa_ok <- q_fg[is.finite(Z_TAA_FG)]
taa_by_cls <- taa_ok[, .(
  N_loci = .N,
  N_TAA_aligns_DiscAAA = sum(TAA_aligns_DiscAAA),
  Pct_TAA_aligns_DiscAAA = round(100 * mean(TAA_aligns_DiscAAA), 1),
  N_TAA_P_lt_005_alignAAA = sum(TAA_aligns_DiscAAA & P_TAA_FG < 0.05),
  N_TAA_aligns_DiscCAD = sum(TAA_aligns_DiscCAD),
  Pct_TAA_aligns_DiscCAD = round(100 * mean(TAA_aligns_DiscCAD), 1),
  Binom_P_vs50pct = binom.test(sum(TAA_aligns_DiscAAA), .N, p = 0.5)$p.value
), by = qsnp_class]

# Fisher 精确检验：Antagonistic_OppositeSign_BothSig vs CAD_Specific_Dominant & vs 非反向对照
# 定义“TAA 偏向 AAA 侧而非 CAD 侧”：在 44 反向区块中看 TAA 是否与 DiscAAA 同向，在 CAD_Specific 中看 TAA 是否与 DiscCAD 反向/无关
n_ant_y <- sum(taa_ok[qsnp_class == "Antagonistic_OppositeSign_BothSig", TAA_aligns_DiscAAA])
n_ant_n <- sum(!taa_ok[qsnp_class == "Antagonistic_OppositeSign_BothSig", TAA_aligns_DiscAAA])
n_cad_y <- sum(taa_ok[qsnp_class == "CAD_Specific_Dominant", TAA_aligns_DiscCAD])
n_cad_n <- sum(!taa_ok[qsnp_class == "CAD_Specific_Dominant", TAA_aligns_DiscCAD])
n_ant_cad_y <- sum(taa_ok[qsnp_class == "Antagonistic_OppositeSign_BothSig", TAA_aligns_DiscCAD])
n_ant_cad_n <- sum(!taa_ok[qsnp_class == "Antagonistic_OppositeSign_BothSig", TAA_aligns_DiscCAD])

f_ant_vs_cad_ctrl <- fisher.test(matrix(c(n_ant_y, n_ant_n,
                                          sum(taa_ok[qsnp_class == "CAD_Specific_Dominant", TAA_aligns_DiscAAA]),
                                          sum(!taa_ok[qsnp_class == "CAD_Specific_Dominant", TAA_aligns_DiscAAA])), nrow = 2))
# 更严密对照：TAA 与 DiscCAD 同向比例 —— 在 44 反向区块 vs 在 (CAD_Specific + Asymmetric_Shared) 区块！
ctrl_cad_sh <- taa_ok[qsnp_class %in% c("CAD_Specific_Dominant", "Asymmetric_Shared_SameSign")]
f_cad_align <- fisher.test(matrix(c(n_ant_cad_y, n_ant_cad_n,
                                    sum(ctrl_cad_sh$TAA_aligns_DiscCAD), sum(!ctrl_cad_sh$TAA_aligns_DiscCAD)), nrow = 2))

taa_by_cls[, `:=`(
  Fisher_P_Antag_vs_CADSpec_AAAalign = f_ant_vs_cad_ctrl$p.value,
  Fisher_P_Antag_vs_CADCtrl_CADalign = f_cad_align$p.value
)]
fwrite(taa_by_cls, file.path(out_dir, "M1B_Independent_TAA_Direction_vs_Controls.tsv"), sep = "\t")
message("\n1B. Independent Discovery-Referenced TAA Directionality (Zero Shared Controls):")
print(taa_by_cls[, .(qsnp_class, N_loci, N_TAA_aligns_DiscAAA, Pct_TAA_aligns_DiscAAA,
                     N_TAA_P_lt_005_alignAAA, Pct_TAA_aligns_DiscCAD, Binom_P_vs50pct)])
message(sprintf("  Fisher exact test (TAA aligns Disc-CAD: 44 Antagonistic [%d/%d] vs CAD-Spec+Shared controls [%d/%d]): P = %.4g",
                n_ant_cad_y, n_ant_cad_y + n_ant_cad_n,
                sum(ctrl_cad_sh$TAA_aligns_DiscCAD), nrow(ctrl_cad_sh), f_cad_align$p.value))

# 标志位点 TAA 明细（beta, 95% CI, P）
lm_taa <- fg_taa_m12[SNP %chin% extra_landmarks,
                     .(SNP, CHR, BP, A1_ref = A1, A2_ref = A2, EAF = round(EAF, 4),
                       BETA_TAA = round(BETA, 4), SE_TAA = round(SE, 4),
                       CI_lo = round(BETA - 1.96 * SE, 4), CI_hi = round(BETA + 1.96 * SE, 4),
                       Z_TAA = round(Z, 2), P_TAA = P)]
fwrite(lm_taa, file.path(out_dir, "M1C_Landmark_Loci_TAA_Details.tsv"), sep = "\t")

# ==================== 模块 2：TCF7L2 (rs7903146, Locus 1589) 专题解析 ====================
message("\n=== MODULE 2: TCF7L2 (rs7903146, Locus 1589) Deep-Dive ===")
ref_1589 <- bim_np[CHR == 10L & BP >= loci_all[LOC == 1589L, START] & BP <= loci_all[LOC == 1589L, STOP]]

# 2.1 提取 8 个数据集在 Locus 1589 的完整对齐数据
extract_1589 <- list()
# AAA_AAAgen
da <- fread(file.path(proj_dir, "meta-AAAgen-final-sumstat.txt.gz"),
            select = c("chr", "pos", "ref", "alt", "N", "Effectsize", "Effectsize_SD", "pvalue"), showProgress = FALSE)
setnames(da, c("CHR", "BP", "A2", "A1", "N", "BETA", "SE", "P"))
da <- merge(da[CHR == 10L], ref_1589[, .(CHR, BP, SNP)], by = c("CHR", "BP"))
extract_1589[["AAA_AAAgen"]] <- align_to_ref(da, ref_1589); rm(da)

# CAD_Aragam
f_ara <- file.path(proj_dir, "GCST90132314.h.tsv.gz")
hdr <- names(fread(f_ara, nrows = 0)); pick <- function(v) intersect(v, hdr)[1]
c_af <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "EAF"))
sel_c <- as.character(na.omit(c(pick(c("hm_rsid","rsid","SNP")), pick(c("hm_effect_allele","effect_allele","A1")),
                                pick(c("hm_other_allele","other_allele","A2")), pick(c("hm_beta","beta","BETA")),
                                pick(c("standard_error","SE")), pick(c("p_value","P")), c_af)))
dc <- fread(f_ara, select = sel_c, na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
setnames(dc, sel_c, c("SNP","A1","A2","BETA","SE","P", if (!is.na(c_af)) "EAF"))
dc <- dc[SNP %chin% ref_1589$SNP]; dc[, N := 1165690L]
extract_1589[["CAD_Aragam"]] <- align_to_ref(dc, ref_1589); rm(dc)

# MVP AAA & CAD
load_mvp_set <- function(fname, snp_vec, ref_dt) {
  hdr_m <- names(fread(file.path(proj_dir, fname), nrows = 0))
  af_c  <- intersect(c("effect_allele_frequency", "af", "AF"), hdr_m)[1]
  sel   <- as.character(na.omit(c("rsid","effect_allele","other_allele","odds_ratio","ci_lower","ci_upper","p_value","n", af_c)))
  d <- fread(file.path(proj_dir, fname), select = sel, na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
  d <- d[rsid %chin% snp_vec & is.finite(odds_ratio) & odds_ratio > 0]
  d[, BETA := log(odds_ratio)]
  z975 <- qnorm(0.975)
  d[, SE_ci := fifelse(is.finite(ci_upper)&is.finite(ci_lower)&ci_upper>ci_lower&ci_lower>0,
                       (log(ci_upper)-log(ci_lower))/(2*z975), NA_real_)]
  d[, Z_p := fifelse(is.finite(p_value)&p_value>1e-300&p_value<1, abs(qnorm(p_value/2)), NA_real_)]
  d[, SE := fifelse(is.finite(Z_p)&Z_p>0&abs(BETA)>1e-8, abs(BETA)/Z_p, SE_ci)]
  d[, EAF := if (!is.na(af_c)) get(af_c) else NA_real_]
  d <- d[is.finite(SE)&SE>0, .(SNP=rsid, A1=effect_allele, A2=other_allele, BETA, SE, P=p_value, N=as.integer(n), EAF)]
  align_to_ref(d, ref_dt)
}
extract_1589[["AAA_MVP"]] <- load_mvp_set("GCST90475994.tsv.gz", ref_1589$SNP, ref_1589)
extract_1589[["CAD_MVP"]] <- load_mvp_set("GCST90475936.tsv.gz", ref_1589$SNP, ref_1589)

# FinnGen AAA, CAD, TAA
extract_1589[["AAA_FinnGen"]] <- fg_aaa_m12[SNP %chin% ref_1589$SNP]
extract_1589[["CAD_FinnGen"]] <- fg_cad_m12[SNP %chin% ref_1589$SNP]
extract_1589[["TAA_FinnGen"]] <- fg_taa_m12[SNP %chin% ref_1589$SNP]

# T2D Suzuki 2024 EUR
f_t2d <- list.files(rf_dir, pattern = "Suzuki\\.Nature2024\\.T2DGGI\\.EUR\\.sumstats\\.(zip|txt|tsv|gz)$",
                    recursive = TRUE, full.names = TRUE, ignore.case = TRUE)[1]
dt2d <- fread(f_t2d, select = c("Chromsome", "Position", "EffectAllele", "NonEffectAllele",
                                "Beta", "SE", "EAF", "Pval", "Ncases", "Ncontrols"),
              na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
setnames(dt2d, c("CHR","BP","A1","A2","BETA","SE","EAF","P","Ncases","Ncontrols"))
dt2d <- dt2d[CHR == 10L & BP >= loci_all[LOC == 1589L, START] & BP <= loci_all[LOC == 1589L, STOP]]
dt2d[, N := Ncases + Ncontrols]
dt2d <- merge(dt2d, ref_1589[, .(CHR, BP, SNP)], by = c("CHR", "BP"))
extract_1589[["T2D_Suzuki_EUR"]] <- align_to_ref(dt2d, ref_1589); rm(dt2d); gc(FALSE)

# 2A. 显式对齐至 T 等位基因（T2D 风险等位基因）的 rs7903146 全 8 数据集效应审计表
tcf_rs_rows <- rbindlist(lapply(names(extract_1589), function(nm) {
  r <- extract_1589[[nm]][SNP == "rs7903146"]
  if (nrow(r) == 0) return(NULL)
  sgn <- if (r$A1[1] == "T") 1 else -1
  b <- sgn * r$BETA[1]; se <- r$SE[1]
  eaf_T <- if (is.finite(r$EAF[1])) ifelse(sgn == 1, r$EAF[1], 1 - r$EAF[1]) else NA_real_
  data.table(dataset = nm, SNP = "rs7903146", EffectAllele = "T", OtherAllele = "C",
             EAF_T = round(eaf_T, 4), BETA_T = round(b, 5), SE = round(se, 5),
             CI_lo = round(b - 1.96 * se, 5), CI_hi = round(b + 1.96 * se, 5),
             Z_T = round(b / se, 2), P = r$P[1])
}))
fwrite(tcf_rs_rows, file.path(out_dir, "M2A_TCF7L2_rs7903146_T_Allele_8Datasets.tsv"), sep = "\t")
message("2A. TCF7L2 rs7903146 (T = T2D risk allele) across 8 datasets:")
print(tcf_rs_rows)

# 2B. 流式抽提 GTEx 5 组织中 Locus 1589 的 TCF7L2 (ENSG00000148737) cis-eQTL + coloc.abf
snp1589_f <- file.path(tmp_dir, "locus1589_rsids.txt")
writeLines(ref_1589$SNP, snp1589_f)
tissues5 <- c("Artery_Aorta", "Artery_Coronary", "Artery_Tibial", "Liver", "Whole_Blood")
gtex_tcf_rows <- list(); gk <- 0L
tcf_eqtl_rs <- list()

for (tis in tissues5) {
  in_gz  <- file.path(gtex_dir, paste0(tis, ".tsv.gz"))
  out_tz <- file.path(tmp_dir,  paste0("TCF7L2_", tis, ".tsv.gz"))
  if (!file.exists(out_tz)) {
    message(sprintf("  Extracting TCF7L2 (ENSG00000148737) from GTEx/%s.tsv.gz...", tis))
    cmd <- sprintf(
      "gzcat %s | LC_ALL=C awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if($i==\"gene_id\") g=i; print; next} ($g==\"ENSG00000148737\")' | gzip > %s",
      shQuote(in_gz), shQuote(out_tz)
    )
    ret <- system(cmd)
    stopifnot("GTEx TCF7L2 extraction failed" = ret == 0L)
  }
  gt <- fread(out_tz, select = c("rsid","gene_id","ref","alt","beta","se","pvalue","maf","an","type"),
              na.strings = c("NA","","NaN"), showProgress = FALSE)
  gt <- gt[type == "SNP" & rsid %chin% ref_1589$SNP & is.finite(beta) & is.finite(se) & se > 0]
  if (nrow(gt) < 30L) next
  gt[, `:=`(SNP = rsid, A1 = toupper(alt), A2 = toupper(ref), BETA = beta, SE = se, P = pvalue, N = as.integer(round(an/2)), EAF = maf)]
  gt_al <- align_to_ref(gt, ref_1589)

  # 记录 rs7903146-T 的 eQTL 效应
  r0 <- gt_al[SNP == "rs7903146"]
  if (nrow(r0) > 0) {
    sgn <- if (r0$A1[1] == "T") 1 else -1
    tcf_eqtl_rs[[tis]] <- data.table(tissue = tis, SNP = "rs7903146", EffectAllele = "T",
                                     beta_eQTL_T = round(sgn * r0$BETA[1], 4), se_eQTL = round(r0$SE[1], 4),
                                     p_eQTL = r0$P[1], min_p_cis_TCF7L2 = min(gt_al$P, na.rm = TRUE))
  }

  # Pairwise coloc.abf: eQTL vs AAA, CAD, T2D, TAA
  for (tr_cfg in list(list(nm="AAA_AAAgen", s=0.035, N=1125328),
                      list(nm="CAD_Aragam", s=0.156, N=1165690),
                      list(nm="T2D_Suzuki_EUR", s=0.134, N=1812013),
                      list(nm="TAA_FinnGen", s=0.012, N=466194))) {
    dd <- extract_1589[[tr_cfg$nm]]
    sh <- sort(intersect(gt_al$SNP, dd$SNP))
    if (length(sh) < 30L) next
    es <- gt_al[match(sh, SNP)]; ds <- dd[match(sh, SNP)]
    c_res <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(
      list(beta = ds$BETA, varbeta = ds$SE^2, snp = sh, type = "cc", s = tr_cfg$s, N = tr_cfg$N),
      list(beta = es$BETA, varbeta = es$SE^2, snp = sh, type = "quant", N = median(es$N, na.rm = TRUE),
           MAF = pmin(pmax(es$EAF, 0.005), 0.5), sdY = 1)
    ))), error = function(e) NULL)
    if (!is.null(c_res)) {
      gk <- gk + 1L
      gtex_tcf_rows[[gk]] <- data.table(
        tissue = tis, outcome = tr_cfg$nm, n_snps = length(sh),
        min_p_eQTL = min(es$P, na.rm = TRUE),
        PPH3 = round(as.numeric(c_res$summary["PP.H3.abf"]), 4),
        PPH4 = round(as.numeric(c_res$summary["PP.H4.abf"]), 4),
        top_coloc_snp = c_res$results$snp[which.max(c_res$results$SNP.PP.H4)]
      )
    }
  }
}
tcf_eqtl_rs_dt <- rbindlist(tcf_eqtl_rs, fill = TRUE)
tcf_coloc_dt   <- rbindlist(gtex_tcf_rows, fill = TRUE)
fwrite(tcf_eqtl_rs_dt, file.path(out_dir, "M2B_TCF7L2_rs7903146_T_GTEx5_eQTL.tsv"), sep = "\t")
fwrite(tcf_coloc_dt,   file.path(out_dir, "M2B_TCF7L2_GTEx5_ColocABF.tsv"), sep = "\t")
message("2B. TCF7L2 rs7903146-T cis-eQTL across GTEx 5 tissues:")
print(tcf_eqtl_rs_dt)

# 2C. 拆分双组 3 性状局部 LAVA (AAA+CAD+T2D 主分析; MVP_AAA+TAA_FG+T2D 探索性分析)
# 先快速用已有 munged 文件算 6 性状精确 LDSC 截距 (AAA_AAAgen, CAD_Aragam, AAA_MVP, CAD_MVP, TAA_FinnGen, T2D)
tcf6_nms <- c("AAA_AAAgen", "CAD_Aragam", "AAA_MVP", "CAD_MVP", "TAA_FinnGen", "T2D")
ldsc_tcf_rds <- file.path(out_dir, "LDSC_6traits_for_TCF7L2_LAVA.rds")
if (file.exists(ldsc_tcf_rds)) {
  ldsc_tcf <- readRDS(ldsc_tcf_rds)
} else {
  old_wd <- getwd(); setwd(log_dir)
  ldsc_tcf <- ldsc(
    traits = c(file.path(mng_dir, paste0(tcf6_nms[1:5], ".sumstats.gz")),
               file.path(rf_mng,  "T2D.sumstats.gz")),
    sample.prev = c(0.5, 0.5, 0.5, 0.5, 0.5, 0.5),
    population.prev = c(0.015, 0.060, 0.015, 0.060, 0.010, 0.100),
    ld = ld_dir, wld = ld_dir, trait.names = tcf6_nms, stand = TRUE
  )
  close_ldsc_logs(); setwd(old_wd)
  dimnames(ldsc_tcf$I) <- list(tcf6_nms, tcf6_nms)
  saveRDS(ldsc_tcf, ldsc_tcf_rds)
}
ov_tcf <- cov2cor(ldsc_tcf$I); diag(ov_tcf) <- 1.0

# 写出 Locus 1589 专用 5 列 LAVA 文件
for (nm in c("AAA_AAAgen", "CAD_Aragam", "AAA_MVP", "CAD_MVP", "TAA_FinnGen", "T2D_Suzuki_EUR")) {
  out_nm <- ifelse(nm == "T2D_Suzuki_EUR", "T2D", nm)
  fwrite(extract_1589[[nm]][, .(SNP, A1, A2, Z, N = as.integer(round(N)))],
         file.path(tmp_dir, paste0(out_nm, "_1589.lava.txt.gz")), sep = "\t", compress = "gzip")
}
info_tcf <- data.table(
  phenotype  = tcf6_nms,
  cases      = c(39221L, 181522L, 16289L, 124302L, 5704L, 242283L),
  controls   = c(1086107L, 984168L, 427111L, 300039L, 460490L, 1569730L),
  prevalence = c(0.015, 0.060, 0.015, 0.060, 0.010, 0.100),
  filename   = file.path(tmp_dir, paste0(tcf6_nms, "_1589.lava.txt.gz"))
)
info_tcf_f <- file.path(tmp_dir, "info_tcf1589.txt")
ov_tcf_f   <- file.path(tmp_dir, "ov_tcf1589.txt")
fwrite(info_tcf, info_tcf_f, sep = "\t")
write.table(ov_tcf, ov_tcf_f, quote = FALSE, sep = "\t", row.names = TRUE, col.names = TRUE)

inp_tcf <- process.input(input.info.file = info_tcf_f, sample.overlap.file = ov_tcf_f,
                         ref.prefix = ref_prefix, phenos = tcf6_nms)
loc_tcf <- process.locus(read.loci(loc_file)[read.loci(loc_file)$LOC == 1589L, ], inp_tcf)
u_tcf   <- as.data.table(run.univ(loc_tcf))
b_tcf   <- as.data.table(run.bivar(loc_tcf))
pc_disc <- tryCatch(as.data.table(run.pcor(loc_tcf, target = c("AAA_AAAgen", "CAD_Aragam"), phenos = "T2D")), error = function(e) NULL)
pc_mvp  <- tryCatch(as.data.table(run.pcor(loc_tcf, target = c("AAA_MVP", "CAD_MVP"),       phenos = "T2D")), error = function(e) NULL)
pc_taa  <- tryCatch(as.data.table(run.pcor(loc_tcf, target = c("AAA_MVP", "TAA_FinnGen"),   phenos = "T2D")), error = function(e) NULL)
fwrite(u_tcf, file.path(out_dir, "M2C_TCF7L2_LAVA_Univariate.tsv"), sep = "\t")
fwrite(b_tcf, file.path(out_dir, "M2C_TCF7L2_LAVA_Bivariate.tsv"),  sep = "\t")
pc_all_tcf <- rbindlist(list(
  if (!is.null(pc_disc)) cbind(model = "Main_Disc_AAA_CAD_given_T2D", pc_disc),
  if (!is.null(pc_mvp))  cbind(model = "Main_MVP_AAA_CAD_given_T2D",  pc_mvp),
  if (!is.null(pc_taa))  cbind(model = "Exploratory_MVP_AAA_TAA_given_T2D", pc_taa)
), fill = TRUE)
fwrite(pc_all_tcf, file.path(out_dir, "M2C_TCF7L2_LAVA_Pcor_3TraitSplit.tsv"), sep = "\t")

# 2D. 初步 HyPrColoc (固定 prior.1 = 1e-4, prior.c = 0.02 / 0.01 / 0.005，标为初步、待第 2 步 UKB LD coloc.susie 终裁)
hc_tcf_rows <- list(); hk <- 0L
for (cfg in list(
  list(nm = "Disc_AAA_CAD_T2D",     trs = c("AAA_AAAgen", "CAD_Aragam", "T2D_Suzuki_EUR")),
  list(nm = "MVP_AAA_CAD_T2D",      trs = c("AAA_MVP",    "CAD_MVP",    "T2D_Suzuki_EUR")),
  list(nm = "Disc_AAA_CAD_T2D_TAA", trs = c("AAA_AAAgen", "CAD_Aragam", "T2D_Suzuki_EUR", "TAA_FinnGen")),
  list(nm = "MVP_AAA_CAD_T2D_TAA",  trs = c("AAA_MVP",    "CAD_MVP",    "T2D_Suzuki_EUR", "TAA_FinnGen"))
)) {
  sh <- sort(Reduce(intersect, lapply(cfg$trs, function(x) extract_1589[[x]]$SNP)))
  Bm <- do.call(cbind, lapply(cfg$trs, function(x) extract_1589[[x]][match(sh, SNP), BETA]))
  Sm <- do.call(cbind, lapply(cfg$trs, function(x) extract_1589[[x]][match(sh, SNP), SE]))
  rownames(Bm) <- rownames(Sm) <- sh; colnames(Bm) <- colnames(Sm) <- cfg$trs
  for (pc_v in c(0.02, 0.01, 0.005)) {
    hc <- tryCatch(hyprcoloc(Bm, Sm, trait.names = cfg$trs, snp.id = sh,
                             binary.outcomes = rep(1L, length(cfg$trs)), bb.alg = TRUE,
                             prior.1 = 1e-4, prior.c = pc_v), error = function(e) NULL)
    if (!is.null(hc) && !is.null(hc$results) && nrow(hc$results) > 0) {
      hk <- hk + 1L
      hc_tcf_rows[[hk]] <- cbind(data.table(model = cfg$nm, prior1 = 1e-4, priorc = pc_v, n_snps = length(sh)),
                                 as.data.table(hc$results))
    }
  }
}
hc_tcf_dt <- rbindlist(hc_tcf_rows, fill = TRUE)
fwrite(hc_tcf_dt, file.path(out_dir, "M2D_TCF7L2_Preliminary_HyPrColoc_PriorC_Grid.tsv"), sep = "\t")
message("2D. TCF7L2 Preliminary HyPrColoc (prior.1=1e-4, prior.c=0.01 highlighted):")
print(hc_tcf_dt[priorc == 0.01, .(model, traits, PP = round(posterior_prob, 4), regP = round(regional_prob, 4), candidate_snp)])

# ==================== 模块 3：三项统计校准表（FinnGen rg 异质性、单调 prior.c、固定 ApoB Bootstrap） ====================
message("\n=== MODULE 3: Statistical Calibration Tables ===")

# 3A. 三队列 rg(AAA, CAD) 精确 95% CI + Discovery vs FinnGen 正式异质性 Z 检验
rg_se_from_ldsc <- function(obj, t1, t2) {
  i1 <- match(t1, colnames(obj$S)); i2 <- match(t2, colnames(obj$S))
  p <- ncol(obj$S); mid <- matrix(0L, p, p)
  mid[lower.tri(mid, diag = TRUE)] <- seq_len(p * (p + 1L) / 2L)
  mid[upper.tri(mid)] <- t(mid)[upper.tri(mid)]
  idx <- c(i1, i2); v_idx <- mid[idx, idx][lower.tri(mid[idx, idx], diag = TRUE)]
  S2 <- obj$S[idx, idx]; V2 <- obj$V[v_idx, v_idx]
  s11 <- S2[1,1]; s12 <- S2[2,1]; s22 <- S2[2,2]
  rg  <- s12 / sqrt(s11 * s22)
  g   <- c(-0.5 * rg / s11, 1 / sqrt(s11 * s22), -0.5 * rg / s22)
  se  <- sqrt(max(0, as.numeric(t(g) %*% V2 %*% g)))
  list(rg = rg, se = se, ci_lo = rg - 1.96 * se, ci_hi = rg + 1.96 * se, p = 2 * pnorm(-abs(rg / se)))
}
r_disc <- rg_se_from_ldsc(out_ldsc, "AAA_AAAgen",  "CAD_Aragam")
r_mvp  <- rg_se_from_ldsc(out_ldsc, "AAA_MVP",     "CAD_MVP")
r_fg   <- rg_se_from_ldsc(out_ldsc, "AAA_FinnGen", "CAD_FinnGen")
z_het_df <- (r_disc$rg - r_fg$rg) / sqrt(r_disc$se^2 + r_fg$se^2)
rg_het_tab <- data.table(
  Arm = c("Discovery (AAAgen vs Aragam)", "Sensitivity (MVP EUR)", "Independent (FinnGen R13)"),
  rg_AAA_CAD = round(c(r_disc$rg, r_mvp$rg, r_fg$rg), 4),
  SE         = round(c(r_disc$se, r_mvp$se, r_fg$se), 4),
  CI_lo_95   = round(c(r_disc$ci_lo, r_mvp$ci_lo, r_fg$ci_lo), 4),
  CI_hi_95   = round(c(r_disc$ci_hi, r_mvp$ci_hi, r_fg$ci_hi), 4),
  P_rg       = c(r_disc$p, r_mvp$p, r_fg$p),
  Z_het_vs_Disc = c(NA_real_, NA_real_, round(z_het_df, 3)),
  P_het_two_sided = c(NA_real_, NA_real_, 2 * pnorm(-abs(z_het_df))),
  P_het_one_sided = c(NA_real_, NA_real_, pnorm(z_het_df, lower.tail = FALSE))
)
fwrite(rg_het_tab, file.path(out_dir, "M3A_rg_AAA_CAD_3Arms_CI_and_FinnGen_HetTest.tsv"), sep = "\t")
print(rg_het_tab)

# 3B. 固定 prior.1 = 1e-4 的单调 HyPrColoc prior.c 敏感性表（0.02 -> 0.01 -> 0.005）
hc4_all <- fread(file.path(p0_dir, "P0_4_Targeted_HyPrColoc_DualPrior_All.tsv"))
hc_mono <- hc4_all[prior1 == 1e-4 & !is.na(posterior_prob) & posterior_prob >= 0.50]
hc_mono_wide <- dcast(hc_mono, analysis_group + locus + gene_label + arm + traits + candidate_snp ~ priorc,
                      value.var = "posterior_prob", fun.aggregate = max)
setnames(hc_mono_wide, c("0.02", "0.01", "0.005"), c("PP_p1e4_pc002", "PP_p1e4_pc001", "PP_p1e4_pc0005"), skip_absent = TRUE)
fwrite(hc_mono_wide, file.path(out_dir, "M3B_HyPrColoc_Monotonic_FixedPrior1_1e4.tsv"), sep = "\t")

# 3C. 固定 ApoB 的 EstBB vs meta_EUR 描述性对照 + 10,000 次区块级 Bootstrap 95% CI（无独立 Z 检验）
es_t <- fread(file.path(p0_dir, "P0_4_EstBB_vs_metaEUR_Tier1_LAVA_Sensitivity.tsv"))
set.seed(20261218)
apob_boot <- rbindlist(lapply(c("Discovery", "MVP_EUR"), function(a_nm) {
  sub <- es_t[arm == a_nm & biomarker == "ApoB" & locus != 1084L & is.finite(att_raw_EstBB) & is.finite(att_raw_metaEUR)]
  d_v <- sub$att_raw_EstBB - sub$att_raw_metaEUR
  bm  <- replicate(10000L, median(sample(d_v, length(d_v), replace = TRUE)))
  data.table(arm = a_nm, biomarker = "Fixed_ApoB_Tier1_10loci", n_loci = nrow(sub),
             median_EstBB_pct = round(median(sub$att_raw_EstBB), 1),
             median_metaEUR_pct = round(median(sub$att_raw_metaEUR), 1),
             median_paired_diff_pct = round(median(d_v), 1),
             boot95_lo = round(quantile(bm, 0.025), 1),
             boot95_hi = round(quantile(bm, 0.975), 1))
}))
fwrite(es_t[biomarker == "ApoB"], file.path(out_dir, "M3C_FixedApoB_EstBB_vs_metaEUR_PerLocus.tsv"), sep = "\t")
fwrite(apob_boot, file.path(out_dir, "M3C_FixedApoB_EstBB_vs_metaEUR_BootstrapSummary.tsv"), sep = "\t")
print(apob_boot)

# ==================== 模块 4：严格 0% 重叠双向 MR + CAUSE 自动执行/数据打包 ====================
message("\n=== MODULE 4: Strict 0%-Overlap Bidirectional MR (MVP/Disc AAA <-> FinnGen CAD) & CAUSE ===")

# 提取 HM3 非回文常见变异的 3 套严格 0% 重叠汇总（AAA_MVP, AAA_AAAgen, CAD_FinnGen）
ref_hm3 <- bim_np[SNP %chin% hm3_snps]

load_hm3_fg_cad <- function() {
  d <- fread(file.path(fg_dir, "finngen_R13_I9_CORATHER.gz"),
             select = c("ref","alt","rsids","pval","beta","sebeta","af_alt"),
             na.strings = c("NA","","NaN"), showProgress = FALSE)
  setnames(d, c("A2","A1","SNP","P","BETA","SE","EAF"))
  d <- d[!grepl(",", SNP, fixed = TRUE) & SNP %chin% ref_hm3$SNP]
  d[, N := 463134L]
  align_to_ref(d, ref_hm3)
}
load_hm3_aaa_mvp <- function() load_mvp_set("GCST90475994.tsv.gz", ref_hm3$SNP, ref_hm3)
load_hm3_aaa_disc <- function() {
  d <- fread(file.path(proj_dir, "meta-AAAgen-final-sumstat.txt.gz"),
             select = c("chr","pos","ref","alt","N","Effectsize","Effectsize_SD","pvalue"), showProgress = FALSE)
  setnames(d, c("CHR","BP","A2","A1","N","BETA","SE","P"))
  d <- merge(d, ref_hm3[, .(CHR, BP, SNP)], by = c("CHR", "BP"))
  align_to_ref(d, ref_hm3)
}

hm3_cad_fg   <- load_hm3_fg_cad()
hm3_aaa_mvp  <- load_hm3_aaa_mvp()
hm3_aaa_disc <- load_hm3_aaa_disc()

# 给每个 HM3 SNP 映射 LAVA 独立 LD 区块编号（用于无外部依赖的独立块 clumping）
setkey(loci_all, CHR, START, STOP)
map_block <- function(dt) {
  pos <- dt[, .(SNP, CHR, BP1 = BP, BP2 = BP)]; setkey(pos, CHR, BP1, BP2)
  ov  <- foverlaps(pos, loci_all, by.x = c("CHR","BP1","BP2"), by.y = c("CHR","START","STOP"), nomatch = NA)
  dt[, locus := ov$LOC[match(SNP, ov$SNP)]]
  dt
}
hm3_cad_fg   <- map_block(hm3_cad_fg)
hm3_aaa_mvp  <- map_block(hm3_aaa_mvp)
hm3_aaa_disc <- map_block(hm3_aaa_disc)

# 独立块 + 1 Mb 最小间距工具变量筛选（剔除 MHC chr6:25-34Mb，P < 5e-8，F > 10）
select_indep_ivs <- function(exp_dt) {
  cand <- exp_dt[P < 5e-8 & (Z^2) > 10 & !is.na(locus) & !(CHR == 6L & BP >= 25000000L & BP <= 34000000L)]
  if (nrow(cand) == 0) return(cand)
  # 每个独立 LAVA LD 区块取最显著 SNP，再确保同染色体相邻 SNP >= 1 Mb 间隔
  top_blk <- cand[, .SD[which.min(P)], by = locus]
  setorder(top_blk, P)
  kept <- integer()
  for (k in seq_len(nrow(top_blk))) {
    if (length(kept) == 0) { kept <- k; next }
    same_c <- (top_blk$CHR[kept] == top_blk$CHR[k])
    if (!any(same_c) || min(abs(top_blk$BP[kept[same_c]] - top_blk$BP[k])) >= 1000000L) {
      kept <- c(kept, k)
    }
  }
  top_blk[kept]
}

# 标准双向 MR 函数（随机效应 IVW + 加权中位数 + MR-Egger + Cochran Q + 患病率网格 Steiger）
weighted_median_mr <- function(b_exp, b_out, se_out, n_boot = 2000L) {
  ratios <- b_out / b_exp
  w <- (b_exp / se_out)^2
  wm_est <- function(r, wt) {
    o <- order(r); r <- r[o]; wt <- wt[o]
    cw <- (cumsum(wt) - 0.5 * wt) / sum(wt)
    approx(cw, r, xout = 0.5, rule = 2)$y
  }
  est <- wm_est(ratios, w)
  set.seed(42)
  boots <- replicate(n_boot, {
    bo <- rnorm(length(b_out), b_out, se_out)
    wm_est(bo / b_exp, w)
  })
  se <- sd(boots)
  list(b = est, se = se, p = 2 * pnorm(-abs(est / se)))
}

# 二分类性状责任尺度 R2 计算（Lee et al.）用于患病率敏感性 Steiger
r2_cc_liab <- function(beta_logor, eaf, K) {
  # 近似公式: var_expl_logit = 2*eaf*(1-eaf)*beta^2 / (2*eaf*(1-eaf)*beta^2 + pi^2/3)
  # 换算至责任尺度近似与单调性足够支撑敏感性网格
  v_g <- 2 * eaf * (1 - eaf) * (beta_logor^2)
  t_k <- qnorm(1 - K); z_k <- dnorm(t_k)
  # 转换 log-OR 至责任尺度效应 (近似 factor = K*(1-K)/z_k * ... 采用标准 TwoSampleMR get_r_from_lor 等价推导)
  vx <- 2 * eaf * (1 - eaf)
  # 二分类简化近似：logOR 映射到 liability beta ~ logOR * K*(1-K) / z_k
  b_l <- beta_logor * (K * (1 - K) / z_k)
  r2  <- (vx * b_l^2) / (vx * b_l^2 + 1)
  pmin(pmax(r2, 0), 0.99)
}

run_mr_pair <- function(label, exp_dt, out_dt, K_exp, K_out) {
  ivs <- select_indep_ivs(exp_dt)
  m   <- merge(ivs[, .(SNP, CHR, BP, A1, A2, EAF_exp = EAF, b_exp = BETA, se_exp = SE, p_exp = P, F_iv = Z^2)],
               out_dt[, .(SNP, EAF_out = EAF, b_out = BETA, se_out = SE, p_out = P)], by = "SNP")
  m   <- m[is.finite(b_exp) & is.finite(b_out) & is.finite(se_out) & se_out > 0]
  if (nrow(m) < 3L) return(list(summary = NULL, steiger = NULL))

  # 1) IVW (multiplicative random effects)
  w   <- 1 / (m$se_out^2)
  b_ivw <- sum(w * m$b_exp * m$b_out) / sum(w * m$b_exp^2)
  se_fe <- sqrt(1 / sum(w * m$b_exp^2))
  Q_ivw <- sum(w * (m$b_out - b_ivw * m$b_exp)^2)
  df_q  <- nrow(m) - 1L
  P_Q   <- pchisq(Q_ivw, df = df_q, lower.tail = FALSE)
  se_re <- se_fe * sqrt(max(1, Q_ivw / df_q))
  p_ivw <- 2 * pnorm(-abs(b_ivw / se_re))

  # 2) Weighted Median
  wm <- weighted_median_mr(m$b_exp, m$b_out, m$se_out)

  # 3) MR-Egger (强制 b_exp > 0 方向对齐)
  sgn <- ifelse(m$b_exp >= 0, 1, -1)
  fit_e <- lm(I(sgn * m$b_out) ~ I(sgn * m$b_exp), weights = w)
  sm_e  <- summary(fit_e)
  phi_e <- max(1, sm_e$sigma)
  b_eg  <- coef(fit_e)[2]; se_eg <- sm_e$coefficients[2, 2] / sm_e$sigma * phi_e
  int_e <- coef(fit_e)[1]; se_ie <- sm_e$coefficients[1, 2] / sm_e$sigma * phi_e

  # 4) 患病率网格 Steiger 敏感性 (使用 FinnGen EAF 或非缺失 EAF)
  eaf_use <- fifelse(is.finite(m$EAF_out), m$EAF_out, fifelse(is.finite(m$EAF_exp), m$EAF_exp, 0.30))
  st_rows <- rbindlist(lapply(K_exp, function(ke) {
    rbindlist(lapply(K_out, function(ko) {
      r2_e <- sum(r2_cc_liab(m$b_exp, eaf_use, ke))
      r2_o <- sum(r2_cc_liab(m$b_out, eaf_use, ko))
      data.table(pair = label, K_exp = ke, K_out = ko, n_ivs = nrow(m),
                 R2_exp_liab = round(r2_e, 5), R2_out_liab = round(r2_o, 5),
                 Steiger_Correct_Dir = r2_e > r2_o,
                 Frac_IVs_Correct = round(mean(r2_cc_liab(m$b_exp, eaf_use, ke) > r2_cc_liab(m$b_out, eaf_use, ko)), 3))
    }))
  }))

  sum_dt <- data.table(
    pair = label, n_ivs = nrow(m), mean_F = round(mean(m$F_iv), 1),
    IVW_beta = round(b_ivw, 4), IVW_SE_RE = round(se_re, 4), IVW_OR = round(exp(b_ivw), 3),
    IVW_CI_lo = round(exp(b_ivw - 1.96 * se_re), 3), IVW_CI_hi = round(exp(b_ivw + 1.96 * se_re), 3),
    IVW_P = p_ivw, Cochran_Q = round(Q_ivw, 1), Cochran_P = P_Q,
    WM_beta = round(wm$b, 4), WM_SE = round(wm$se, 4), WM_OR = round(exp(wm$b), 3), WM_P = wm$p,
    Egger_beta = round(b_eg, 4), Egger_SE = round(se_eg, 4), Egger_P = 2 * pnorm(-abs(b_eg / se_eg)),
    Egger_Intercept = round(int_e, 4), Egger_Int_P = 2 * pnorm(-abs(int_e / se_ie))
  )
  list(summary = sum_dt, steiger = st_rows)
}

K_aaa_grid <- c(0.010, 0.015, 0.025)
K_cad_grid <- c(0.050, 0.060, 0.080)

mr_runs <- list(
  run_mr_pair("Main0Ov_MVP_AAA_to_FG_CAD",  hm3_aaa_mvp,  hm3_cad_fg,   K_aaa_grid, K_cad_grid),
  run_mr_pair("Main0Ov_FG_CAD_to_MVP_AAA",  hm3_cad_fg,   hm3_aaa_mvp,  K_cad_grid, K_aaa_grid),
  run_mr_pair("Sens0Ov_Disc_AAA_to_FG_CAD", hm3_aaa_disc, hm3_cad_fg,   K_aaa_grid, K_cad_grid),
  run_mr_pair("Sens0Ov_FG_CAD_to_Disc_AAA", hm3_cad_fg,   hm3_aaa_disc, K_cad_grid, K_aaa_grid)
)
mr_sum_dt <- rbindlist(lapply(mr_runs, `[[`, "summary"), fill = TRUE)
st_sum_dt <- rbindlist(lapply(mr_runs, `[[`, "steiger"), fill = TRUE)
fwrite(mr_sum_dt, file.path(out_dir, "M4A_Bidirectional_MR_Strict0Overlap_Summary.tsv"), sep = "\t")
fwrite(st_sum_dt, file.path(out_dir, "M4A_Steiger_Prevalence_Sensitivity_Grid.tsv"),     sep = "\t")
message("4A. Strict 0%-Overlap Bidirectional MR Summary:")
print(mr_sum_dt[, .(pair, n_ivs, mean_F, IVW_OR, IVW_CI_lo, IVW_CI_hi, IVW_P, Cochran_P, WM_OR, WM_P, Egger_Int_P)])

# 4B. 打包 CAUSE 就绪输入；若本机已安装 cause 包则直接运行完整 CAUSE 检验！
cause_prep <- list(
  MVP_AAA_vs_FG_CAD  = merge(hm3_aaa_mvp[, .(snp = SNP, chr = CHR, bp = BP, A1, A2, beta_hat_1 = BETA, seb1 = SE, p1 = P)],
                             hm3_cad_fg[,  .(snp = SNP, beta_hat_2 = BETA, seb2 = SE, p2 = P)], by = "snp"),
  Disc_AAA_vs_FG_CAD = merge(hm3_aaa_disc[, .(snp = SNP, chr = CHR, bp = BP, A1, A2, beta_hat_1 = BETA, seb1 = SE, p1 = P)],
                             hm3_cad_fg[,   .(snp = SNP, beta_hat_2 = BETA, seb2 = SE, p2 = P)], by = "snp")
)
saveRDS(cause_prep, file.path(out_dir, "M4B_CAUSE_PreAligned_HM3_Inputs.rds"))

if (requireNamespace("cause", quietly = TRUE)) {
  message("CAUSE package detected — running bidirectional CAUSE (MVP AAA <-> FinnGen CAD)...")
  cause_rows <- list(); ck <- 0L
  for (pair_nm in names(cause_prep)) {
    X_base <- as.data.frame(cause_prep[[pair_nm]])
    for (dir_cfg in list(list(dir = "AAA_to_CAD", X = X_base),
                         list(dir = "CAD_to_AAA", X = data.frame(
                           snp = X_base$snp, chr = X_base$chr, bp = X_base$bp,
                           beta_hat_1 = X_base$beta_hat_2, seb1 = X_base$seb2, p1 = X_base$p2,
                           beta_hat_2 = X_base$beta_hat_1, seb2 = X_base$seb1, p2 = X_base$p1)))) {
      X_d <- cause::new_cause_data(dir_cfg$X)
      set.seed(100)
      varlist <- sample(X_d$snp, size = min(500000L, nrow(X_d)), replace = FALSE)
      params  <- cause::est_cause_params(X_d, varlist)
      # 按独立 LAVA 区块筛出 P < 1e-3 的准独立变异集（避免强 LD 违背 CAUSE 独立性假设）
      cand_dt <- as.data.table(dir_cfg$X)[p1 < 1e-3]
      cand_dt <- map_block(cand_dt[, .(SNP = snp, CHR = chr, BP = bp, P = p1)])
      top_v   <- cand_dt[!is.na(locus), .SD[which.min(P)], by = locus]$SNP
      res_c   <- cause::cause(X = X_d, variants = top_v, param_ests = params)
      elpd_df <- as.data.table(res_c$elpd)
      elpd_df[, `:=`(pair = pair_nm, direction = dir_cfg$dir, n_variants = length(top_v),
                     p_sharing_vs_causal = pnorm(elpd_df[model1 == "sharing" & model2 == "causal", z]))]
      ck <- ck + 1L; cause_rows[[ck]] <- elpd_df
    }
  }
  cause_dt <- rbindlist(cause_rows, fill = TRUE)
  fwrite(cause_dt, file.path(out_dir, "M4B_CAUSE_Bidirectional_ELPD_Results.tsv"), sep = "\t")
  print(cause_dt)
} else {
  message("Note: R package 'cause' is NOT installed yet. Pre-aligned inputs saved to M4B_CAUSE_PreAligned_HM3_Inputs.rds.")
  message("To run CAUSE (3 mins): remotes::install_github('jean997/cause') and re-run Module 4B.")
}

# ==================== 模块 5：Cholesky 残差 GWAS (AAA_uniq & CAD_uniq) 精确 LDSC h2 Z 值决策检验 ====================
message("\n=== MODULE 5: Cholesky Residual GWAS (AAA_uniq & CAD_uniq) LDSC Heritability Z-Score Check ===")
qgw <- fread(file.path(qsnp_dir, "GenomeWide_QSNP_Cholesky_Discovery.tsv.gz"),
             select = c("SNP", "A1", "A2", "Z_AAA_uniq", "Z_CAD_uniq"), showProgress = FALSE)
qgw <- qgw[SNP %chin% hm3_snps & is.finite(Z_AAA_uniq) & is.finite(Z_CAD_uniq) & !duplicated(SNP)]

# 精确推导 Cholesky 残差有效样本量（确保 LDSC 截距 = 1 且 h2 对应条件观测遗传力）
rg_d <- out_ldsc$S["AAA_AAAgen", "CAD_Aragam"] / sqrt(out_ldsc$S["AAA_AAAgen", "AAA_AAAgen"] * out_ldsc$S["CAD_Aragam", "CAD_Aragam"])
i11_d <- out_ldsc$I["AAA_AAAgen", "AAA_AAAgen"]; i22_d <- out_ldsc$I["CAD_Aragam", "CAD_Aragam"]; i12_d <- out_ldsc$I["AAA_AAAgen", "CAD_Aragam"]
w1_d <- sqrt(n_da * h_da); w2_d <- sqrt(n_dc * h_dc)
v_au <- (i11_d/(n_da*h_da) + rg_d^2 * i22_d/(n_dc*h_dc) - 2*rg_d*i12_d/(w1_d*w2_d)) / (1 - rg_d^2)
v_cu <- (i22_d/(n_dc*h_dc) + rg_d^2 * i11_d/(n_da*h_da) - 2*rg_d*i12_d/(w1_d*w2_d)) / (1 - rg_d^2)
neff_au <- 1 / (v_au * h_da * (1 - rg_d^2))
neff_cu <- 1 / (v_cu * h_dc * (1 - rg_d^2))

f_au <- file.path(tmp_dir, "AAA_uniq_hm3.sumstats.gz")
f_cu <- file.path(tmp_dir, "CAD_uniq_hm3.sumstats.gz")
fwrite(qgw[, .(SNP, A1, A2, Z = Z_AAA_uniq, N = round(neff_au, 1))], f_au, sep = "\t", compress = "gzip")
fwrite(qgw[, .(SNP, A1, A2, Z = Z_CAD_uniq, N = round(neff_cu, 1))], f_cu, sep = "\t", compress = "gzip")

old_wd <- getwd(); setwd(log_dir)
ldsc_res <- ldsc(traits = c(f_au, f_cu), sample.prev = c(NA, NA), population.prev = c(NA, NA),
                 ld = ld_dir, wld = ld_dir, trait.names = c("AAA_uniq", "CAD_uniq"), stand = FALSE)
close_ldsc_logs(); setwd(old_wd)

h2_au <- ldsc_res$S[1, 1]; se_au <- sqrt(ldsc_res$V[1, 1]); z_au <- h2_au / se_au
h2_cu <- ldsc_res$S[2, 2]; se_cu <- sqrt(ldsc_res$V[3, 3]); z_cu <- h2_cu / se_cu

h2_dec <- data.table(
  Residual_GWAS = c("AAA_uniq (AAA|CAD)", "CAD_uniq (CAD|AAA)"),
  N_HM3_SNPs    = nrow(qgw),
  N_eff_Cholesky = round(c(neff_au, neff_cu), 0),
  LDSC_Intercept = round(c(ldsc_res$I[1, 1], ldsc_res$I[2, 2]), 4),
  h2_obs_est     = round(c(h2_au, h2_cu), 4),
  h2_SE          = round(c(se_au, se_cu), 4),
  h2_Z_score     = round(c(z_au, z_cu), 2),
  Preregistered_Decision = fcase(
    c(z_au, z_cu) >= 7, "Z >= 7: Proceed to S-LDSC cell-type partitioning",
    c(z_au, z_cu) >= 4, "4 <= Z < 7: Exploratory MAGMA gene-property only",
    default = "Z < 4: Skip cell-type enrichment (discuss power limitation)"
  )
)
fwrite(h2_dec, file.path(out_dir, "M5_Cholesky_Residual_LDSC_h2_Zscore_Decision.tsv"), sep = "\t")
print(h2_dec)

message("\n=== Script 15 (Step 1 Final Audit & Upgrade) Complete! ===")