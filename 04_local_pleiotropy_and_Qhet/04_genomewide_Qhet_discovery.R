library(data.table)
library(GenomicSEM)

# ==================== 0. 路径与 LDSC 基础参数 ====================
proj_dir  <- "~/CAD"
res1_dir  <- file.path(proj_dir, "results_phase1")
mng_dir   <- file.path(proj_dir, "munged_outcomes")
ref_dir   <- file.path(proj_dir, "lava_ref")
loc_file  <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
p0_dir    <- file.path(proj_dir, "results_P0_fixes")
qsnp_dir  <- file.path(p0_dir,   "P0_5_QSNP_GWAS")
dir.create(qsnp_dir, showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

out_ldsc <- readRDS(file.path(res1_dir, "Outcome_7x7_LDSC.rds"))
all_nms  <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
              "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
dimnames(out_ldsc$S) <- list(all_nms, all_nms)
dimnames(out_ldsc$I) <- list(all_nms, all_nms)

# Lee et al. 责任尺度 -> 50/50 观测尺度换算系数（与 Phase 1 LDSC 参数完全一致）
c_liab <- function(K, P = 0.5) {
  z <- dnorm(qnorm(1 - K))
  (K^2 * (1 - K)^2) / (P * (1 - P) * z^2)
}

get_munge_neff <- function(tr) {
  d <- fread(file.path(mng_dir, paste0(tr, ".sumstats.gz")), select = "N", showProgress = FALSE)
  median(d$N, na.rm = TRUE)
}

# ==================== 1. 读入 1000G_EUR.bim 常见常染色体非回文参考坐标 ====================
bim <- fread(paste0(file.path(ref_dir, "1000G_EUR"), ".bim"), header = FALSE,
             col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
bim[, `:=`(A1_ref = toupper(A1_ref), A2_ref = toupper(A2_ref))]
bim_bi <- bim[CHR %in% 1:22 & nchar(A1_ref) == 1L & nchar(A2_ref) == 1L & !duplicated(SNP)]
bim_bi <- bim_bi[!((A1_ref == "A" & A2_ref == "T") | (A1_ref == "T" & A2_ref == "A") |
                   (A1_ref == "C" & A2_ref == "G") | (A1_ref == "G" & A2_ref == "C"))]
loci_all <- fread(loc_file)

align_gw <- function(dt, ref_dt) {
  m <- merge(dt[, .(SNP, A1 = toupper(A1), A2 = toupper(A2), Z, P)],
             ref_dt[, .(SNP, CHR, BP, A1_ref, A2_ref)], by = "SNP")
  c1 <- chartr("ACGT", "TGCA", m$A1); c2 <- chartr("ACGT", "TGCA", m$A2)
  m[, `:=`(
    same = (A1 == A1_ref & A2 == A2_ref) | (c1 == A1_ref & c2 == A2_ref),
    flip = (A1 == A2_ref & A2 == A1_ref) | (c1 == A2_ref & c2 == A1_ref)
  )]
  m[flip == TRUE, Z := -Z]
  m <- m[(same | flip) & is.finite(Z) & !duplicated(SNP)]
  m[, .(SNP, CHR, BP, A1 = A1_ref, A2 = A2_ref, Z, P)]
}

# ==================== 2. 精确全基因组 Q_SNP + Cholesky GWAS-by-Subtraction 函数 ====================
run_gw_qsnp_arm <- function(arm_name, aaa_tr, cad_tr, da_dt, dc_dt) {
  message(sprintf("\n=== Running Genome-Wide Q_SNP & Cholesky Subtraction: %s ===", arm_name))
  n1 <- get_munge_neff(aaa_tr); n2 <- get_munge_neff(cad_tr)
  h1 <- out_ldsc$S[aaa_tr, aaa_tr] / c_liab(0.015, 0.5)
  h2 <- out_ldsc$S[cad_tr, cad_tr] / c_liab(0.060, 0.5)
  rg <- out_ldsc$S[aaa_tr, cad_tr] / sqrt(out_ldsc$S[aaa_tr, aaa_tr] * out_ldsc$S[cad_tr, cad_tr])
  i11 <- out_ldsc$I[aaa_tr, aaa_tr]; i22 <- out_ldsc$I[cad_tr, cad_tr]; i12 <- out_ldsc$I[aaa_tr, cad_tr]

  message(sprintf("  Params: Neff1=%.0f, h2_obs1=%.4f | Neff2=%.0f, h2_obs2=%.4f | rg=%.4f | I11=%.3f, I22=%.3f, I12=%.4f",
                  n1, h1, n2, h2, rg, i11, i22, i12))

  m <- merge(da_dt[, .(SNP, CHR, BP, A1, A2, Z_AAA = Z, P_AAA = P)],
             dc_dt[, .(SNP, Z_CAD = Z, P_CAD = P)], by = "SNP")
  message(sprintf("  Aligned genome-wide overlapping non-palindromic SNPs: %s", format(nrow(m), big.mark = ",")))

  # 1) 单位遗传标准差尺度效应 g_k (自动校正 AAA/CAD 病例数与有效样本量不对称)
  w1 <- sqrt(n1 * h1); w2 <- sqrt(n2 * h2)
  g1 <- m$Z_AAA / w1;  g2 <- m$Z_CAD / w2

  # 2) 等遗传方差 1-df Q_SNP 异质性检验（精确纳入 LDSC 截距 I11, I22, I12）
  var_diff <- (i11 / (n1 * h1)) + (i22 / (n2 * h2)) - (2 * i12 / (w1 * w2))
  z_q      <- (g1 - g2) / sqrt(var_diff)
  q_stat   <- z_q^2
  p_q      <- pchisq(q_stat, df = 1, lower.tail = FALSE)

  # 3) 对称共同因子效应 (Common Factor: g_shared)
  var_sum  <- (i11 / (n1 * h1)) + (i22 / (n2 * h2)) + (2 * i12 / (w1 * w2))
  z_shared <- (g1 + g2) / sqrt(var_sum)
  p_shared <- 2 * pnorm(-abs(z_shared))

  # 4) Cholesky GWAS-by-Subtraction: AAA|CAD 与 CAD|AAA
  den <- sqrt(1 - rg^2)
  v_au <- (i11/(n1*h1) + rg^2 * i22/(n2*h2) - 2*rg * i12/(w1*w2)) / (1 - rg^2)
  v_cu <- (i22/(n2*h2) + rg^2 * i11/(n1*h1) - 2*rg * i12/(w1*w2)) / (1 - rg^2)
  z_au <- ((g1 - rg * g2) / den) / sqrt(v_au)
  z_cu <- ((g2 - rg * g1) / den) / sqrt(v_cu)

  m[, `:=`(
    g_AAA = g1, g_CAD = g2,
    Z_QSNP = z_q, Q_SNP = q_stat, P_QSNP = p_q,
    Z_Shared = z_shared, P_Shared = p_shared,
    Z_AAA_uniq = z_au, P_AAA_uniq = 2 * pnorm(-abs(z_au)),
    Z_CAD_uniq = z_cu, P_CAD_uniq = 2 * pnorm(-abs(z_cu))
  )]

  # 映射到 LAVA 2,495 独立 LD 区块，按区块提取独立全基因组显著 Q_SNP (P < 5e-8) 哨兵位点
  setkey(loci_all, CHR, START, STOP)
  m_pos <- m[, .(SNP, CHR, BP1 = BP, BP2 = BP)]
  setkey(m_pos, CHR, BP1, BP2)
  ov <- foverlaps(m_pos, loci_all, by.x = c("CHR", "BP1", "BP2"), by.y = c("CHR", "START", "STOP"), nomatch = NA)
  m[, locus := ov$LOC[match(SNP, ov$SNP)]]

  # 导出全量残差与 Q_SNP 压缩表（供后续 S-LDSC / 复核）
  fwrite(m[, .(SNP, CHR, BP, A1, A2, locus, Z_AAA, P_AAA, Z_CAD, P_CAD,
               Z_QSNP, Q_SNP, P_QSNP, Z_Shared, P_Shared, Z_AAA_uniq, P_AAA_uniq, Z_CAD_uniq, P_CAD_uniq)],
         file.path(qsnp_dir, paste0("GenomeWide_QSNP_Cholesky_", arm_name, ".tsv.gz")),
         sep = "\t", compress = "gzip")

  # 提取所有 P_QSNP < 5e-8 区块的先导 SNP 并进行机制分类
  sig_q <- m[P_QSNP < 5e-8 & !is.na(locus)]
  lead_q <- sig_q[, .SD[which.min(P_QSNP)], by = locus]
  lead_q[, qsnp_class := fcase(
    Z_AAA * Z_CAD < 0 & abs(Z_AAA) >= 3.0 & abs(Z_CAD) >= 3.0, "Antagonistic_OppositeSign_BothSig",
    Z_AAA * Z_CAD < 0 & (abs(Z_AAA) >= 3.0 | abs(Z_CAD) >= 3.0), "Antagonistic_OneDominant",
    Z_AAA * Z_CAD > 0 & abs(Z_AAA) >= 3.0 & abs(Z_CAD) >= 3.0, "Asymmetric_Shared_SameSign",
    abs(Z_AAA) >= 5.45 & abs(Z_CAD) < 3.0,                     "AAA_Specific_Dominant",
    abs(Z_CAD) >= 5.45 & abs(Z_AAA) < 3.0,                     "CAD_Specific_Dominant",
    default = "Other_Heterogeneous"
  )]
  setorder(lead_q, P_QSNP)
  fwrite(lead_q, file.path(qsnp_dir, paste0("P0_5_QSNP_GenomeWide_LeadLoci_", arm_name, ".tsv")), sep = "\t")

  message(sprintf("  [%s DONE] Genome-wide Q_SNP P<5e-8 independent LD blocks = %d", arm_name, nrow(lead_q)))
  print(table(lead_q$qsnp_class))

  # 专门提取全基因组无偏发现的“双显著反向拮抗”区块
  ant_loci <- lead_q[qsnp_class == "Antagonistic_OppositeSign_BothSig"]
  message(sprintf("  [%s] Unbiased genome-wide Antagonistic (both |Z|>=3 & opposite sign & P_Q<5e-8): %d loci",
                  arm_name, nrow(ant_loci)))
  if (nrow(ant_loci) > 0) {
    print(ant_loci[, .(locus, CHR, BP, SNP, Z_AAA = round(Z_AAA, 2), Z_CAD = round(Z_CAD, 2),
                       Q_SNP = round(Q_SNP, 1), P_QSNP = signif(P_QSNP, 3))])
  }
  list(full = m, leads = lead_q)
}

# ==================== 3. 加载 Discovery & MVP 全基因组非回文 Z 值并执行 ====================
message("Loading Discovery (AAA_AAAgen & CAD_Aragam) genome-wide...")
da_disc <- fread(file.path(proj_dir, "meta-AAAgen-final-sumstat.txt.gz"),
                 select = c("chr", "pos", "ref", "alt", "Effectsize", "Effectsize_SD", "pvalue"), showProgress = FALSE)
setnames(da_disc, c("CHR", "BP", "A2", "A1", "BETA", "SE", "P"))
da_disc <- merge(da_disc, bim_bi[, .(CHR, BP, SNP)], by = c("CHR", "BP"))
da_disc[, Z := BETA / SE]
da_disc <- align_gw(da_disc, bim_bi)

f_ara <- file.path(proj_dir, "GCST90132314.h.tsv.gz")
hdr   <- names(fread(f_ara, nrows = 0))
pick  <- function(v) intersect(v, hdr)[1]
c_s   <- pick(c("hm_rsid","rsid","SNP")); c_a1 <- pick(c("hm_effect_allele","effect_allele","A1"))
c_a2  <- pick(c("hm_other_allele","other_allele","A2")); c_b <- pick(c("hm_beta","beta","BETA"))
c_se  <- pick(c("standard_error","SE")); c_p <- pick(c("p_value","P"))
dc_disc <- fread(f_ara, select = c(c_s, c_a1, c_a2, c_b, c_se, c_p), na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
setnames(dc_disc, c("SNP","A1","A2","BETA","SE","P"))
dc_disc <- dc_disc[SNP %chin% bim_bi$SNP & is.finite(BETA) & is.finite(SE) & SE > 0]
dc_disc[, Z := BETA / SE]
dc_disc <- align_gw(dc_disc, bim_bi)

res_q_disc <- run_gw_qsnp_arm("Discovery", "AAA_AAAgen", "CAD_Aragam", da_disc, dc_disc)
rm(da_disc, dc_disc); gc(FALSE)

message("\nLoading MVP_EUR (AAA_MVP & CAD_MVP) genome-wide...")
load_mvp_gw <- function(fname) {
  d <- fread(file.path(proj_dir, fname),
             select = c("rsid","effect_allele","other_allele","odds_ratio","ci_lower","ci_upper","p_value"),
             na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
  d <- d[rsid %chin% bim_bi$SNP & is.finite(odds_ratio) & odds_ratio > 0]
  d[, BETA := log(odds_ratio)]
  z975 <- qnorm(0.975)
  d[, SE_ci := fifelse(is.finite(ci_upper) & is.finite(ci_lower) & ci_upper > ci_lower & ci_lower > 0,
                       (log(ci_upper) - log(ci_lower)) / (2 * z975), NA_real_)]
  d[, Z_p := fifelse(is.finite(p_value) & p_value > 1e-300 & p_value < 1, abs(qnorm(p_value / 2)), NA_real_)]
  d[, Z := fifelse(is.finite(Z_p) & Z_p > 0 & abs(BETA) > 1e-8, sign(BETA) * Z_p, BETA / SE_ci)]
  d <- d[is.finite(Z), .(SNP = rsid, A1 = effect_allele, A2 = other_allele, Z, P = p_value)]
  align_gw(d, bim_bi)
}
da_mvp <- load_mvp_gw("GCST90475994.tsv.gz")
dc_mvp <- load_mvp_gw("GCST90475936.tsv.gz")
res_q_mvp <- run_gw_qsnp_arm("MVP_EUR", "AAA_MVP", "CAD_MVP", da_mvp, dc_mvp)
rm(da_mvp, dc_mvp); gc(FALSE)

# ==================== 4. 合并 Discovery & MVP 全基因组 Q_SNP 独立位点（提取双臂复现拮抗清单） ====================
m_q <- merge(
  res_q_disc$leads[, .(locus, CHR, BP, SNP, Z_AAA_Disc = Z_AAA, Z_CAD_Disc = Z_CAD, Q_Disc = Q_SNP, P_Q_Disc = P_QSNP,
                       Z_AAA_uniq_Disc = Z_AAA_uniq, Z_CAD_uniq_Disc = Z_CAD_uniq, qsnp_class)],
  res_q_mvp$full[, .(SNP, Z_AAA_MVP = Z_AAA, Z_CAD_MVP = Z_CAD, Q_MVP = Q_SNP, P_Q_MVP = P_QSNP)],
  by = "SNP", all.x = TRUE
)
setorder(m_q, P_Q_Disc)
fwrite(m_q, file.path(qsnp_dir, "P0_5_QSNP_Discovery_with_MVP_Validation.tsv"), sep = "\t")
message("\n=== Script 11 (P0-5 Genome-Wide Q_SNP) Complete! ===")