library(data.table)
library(GenomicSEM)

proj_dir  <- "~/CAD"
res1_dir  <- file.path(proj_dir, "results_phase1")
res2_dir  <- file.path(proj_dir, "results_phase2")
res3a_dir <- file.path(proj_dir, "results_phase3A_LAVA")
res3b_dir <- file.path(proj_dir, "results_phase3B_mediation")
p0_dir    <- file.path(proj_dir, "results_P0_fixes")
dir.create(p0_dir, showWarnings = FALSE, recursive = TRUE)

# ==================== 1. 补全 FinnGen AAA / TAA 精确样本量核查 ====================
message("=== 1. Extracting Exact Sample Sizes (FinnGen AAA / TAA / LDSC N) ===")
fg_aaa_meta_f <- file.path(res3a_dir, "lava_sumstats", "AAA_FinnGen.lava.meta.rds")
if (file.exists(fg_aaa_meta_f)) {
  m_fg <- readRDS(fg_aaa_meta_f)
  message(sprintf("  AAA_FinnGen (.meta.rds): cases = %d, controls = %d, total = %d",
                  m_fg$cases, m_fg$controls, m_fg$cases + m_fg$controls))
}
# 若目录中存在 FinnGen R13 TAA 原始文件，自动按同样方法推算病例/对照数并核查 sumstats N
taa_raw <- list.files(proj_dir, pattern = "finngen.*(THOR|TAA|AORT).*\\.gz$", ignore.case = TRUE, full.names = TRUE)
taa_raw <- taa_raw[!grepl("ABAORT", basename(taa_raw), ignore.case = TRUE)]
if (length(taa_raw) > 0) {
  message("  Found FinnGen TAA file(s): ", paste(basename(taa_raw), collapse = ", "))
  dt_t <- fread(taa_raw[1], select = c("af_alt", "af_alt_cases", "af_alt_controls", "sebeta"), nrows = 200000)
  sub_t <- dt_t[af_alt >= 0.20 & af_alt <= 0.50 & abs(af_alt_cases - af_alt_controls) > 0.005]
  w_t   <- median((sub_t$af_alt - sub_t$af_alt_controls) / (sub_t$af_alt_cases - sub_t$af_alt_controls), na.rm = TRUE)
  neff_t <- median(2 / (dt_t[af_alt >= 0.20 & af_alt <= 0.50, sebeta^2 * af_alt * (1 - af_alt)]), na.rm = TRUE)
  ntot_t <- round(neff_t / (4 * w_t * (1 - w_t)))
  message(sprintf("  [Est TAA_FinnGen] w=%.4f, Neff=%.0f -> est cases=%d, controls=%d, total=%d",
                  w_t, neff_t, round(ntot_t * w_t), ntot_t - round(ntot_t * w_t), ntot_t))
}

# ==================== 2. 7x7 LDSC 精确 SE/95%CI 及 TAA 解剖特异性 Wald 差异检验 ====================
message("\n=== 2. Exact 7x7 rg 95% CIs & Formal TAA Specificity Wald Tests ===")
out_ldsc  <- readRDS(file.path(res1_dir, "Outcome_7x7_LDSC.rds"))
all_names <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
               "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
dimnames(out_ldsc$S) <- list(all_names, all_names)
dimnames(out_ldsc$I) <- list(all_names, all_names)

subset_SV <- function(obj, keep_names) {
  idx <- match(keep_names, colnames(obj$S))
  p   <- ncol(obj$S)
  mid <- matrix(0L, p, p)
  mid[lower.tri(mid, diag = TRUE)] <- seq_len(p * (p + 1L) / 2L)
  mid[upper.tri(mid)] <- t(mid)[upper.tri(mid)]
  v_idx <- mid[idx, idx][lower.tri(mid[idx, idx], diag = TRUE)]
  list(V = obj$V[v_idx, v_idx, drop = FALSE],
       S = obj$S[idx, idx, drop = FALSE],
       I = obj$I[idx, idx, drop = FALSE],
       N = if (length(obj$N) == nrow(obj$V)) obj$N[v_idx] else obj$N,
       m = obj$m)
}

# 2A. 全部 21 对两两 rg + 精确 Delta 法 SE 与 95% CI
pair_rows <- list(); pk <- 0L
for (i in 1:6) {
  for (j in (i + 1):7) {
    sub2 <- subset_SV(out_ldsc, c(all_names[i], all_names[j]))
    S <- sub2$S; V <- sub2$V
    s11 <- S[1,1]; s21 <- S[2,1]; s22 <- S[2,2]
    rg <- s21 / sqrt(s11 * s22)
    g  <- c(-0.5 * rg / s11, 1 / sqrt(s11 * s22), -0.5 * rg / s22)
    se <- sqrt(max(0, as.numeric(t(g) %*% V %*% g)))
    pk <- pk + 1L
    pair_rows[[pk]] <- data.table(
      trait1 = all_names[i], trait2 = all_names[j],
      rg = rg, se = se, ci_low = rg - 1.96 * se, ci_high = rg + 1.96 * se,
      z = rg / se, p = 2 * pnorm(-abs(rg / se)), ldsc_int = sub2$I[2, 1]
    )
  }
}
pair_dt <- rbindlist(pair_rows)
fwrite(pair_dt, file.path(p0_dir, "P0_Outcome_7x7_Pairwise_rg_SE_CI.tsv"), sep = "\t")

# 2B. 正式 TAA 解剖特异性差异检验（含零对照重叠的 MVP vs FinnGen_TAA 组合！）
wald_diff_3trait <- function(t1, t2, t3, label) {
  sub3 <- subset_SV(out_ldsc, c(t1, t2, t3))
  S <- sub3$S; V <- sub3$V
  s11 <- S[1,1]; s21 <- S[2,1]; s31 <- S[3,1]; s22 <- S[2,2]; s32 <- S[3,2]; s33 <- S[3,3]
  r12 <- s21 / sqrt(s11 * s22); r13 <- s31 / sqrt(s11 * s33); r23 <- s32 / sqrt(s22 * s33)
  dr12 <- c(-0.5*r12/s11, 1/sqrt(s11*s22), 0, -0.5*r12/s22, 0, 0)
  dr13 <- c(-0.5*r13/s11, 0, 1/sqrt(s11*s33), 0, 0, -0.5*r13/s33)
  dr23 <- c(0, 0, 0, -0.5*r23/s22, 1/sqrt(s22*s33), -0.5*r23/s33)
  se_fn <- function(g) sqrt(max(0, as.numeric(t(g) %*% V %*% g)))

  # Test A: rg(AAA, TAA) - rg(CAD, TAA)
  dA <- r13 - r23; seA <- se_fn(dr13 - dr23)
  # Test B: rg(AAA, CAD) - rg(CAD, TAA)
  dB <- r12 - r23; seB <- se_fn(dr12 - dr23)
  # Test C: rg(AAA, TAA) - rg(AAA, CAD)
  dC <- r13 - r12; seC <- se_fn(dr13 - dr12)

  data.table(
    comparison_set = label,
    rg_AAA_CAD = r12, rg_AAA_TAA = r13, rg_CAD_TAA = r23,
    diff_AAATAA_vs_CADTAA = dA, SE_A = seA, P_AAATAA_vs_CADTAA = 2 * pnorm(-abs(dA / seA)),
    diff_AAACAD_vs_CADTAA = dB, SE_B = seB, P_AAACAD_vs_CADTAA = 2 * pnorm(-abs(dB / seB)),
    diff_AAATAA_vs_AAACAD = dC, SE_C = seC, P_AAATAA_vs_AAACAD = 2 * pnorm(-abs(dC / seC)),
    int_AAA_TAA = sub3$I[3, 1], int_CAD_TAA = sub3$I[3, 2]
  )
}

taa_tests <- rbindlist(list(
  wald_diff_3trait("AAA_MVP",     "CAD_MVP",     "TAA_FinnGen", "ZeroControlOverlap_MVP_vs_TAA_FG"),
  wald_diff_3trait("AAA_FinnGen", "CAD_FinnGen", "TAA_FinnGen", "Within_FinnGen_vs_TAA_FG"),
  wald_diff_3trait("AAA_AAAgen",  "CAD_Aragam",  "TAA_FinnGen", "Discovery_vs_TAA_FG")
))
print(taa_tests[, .(comparison_set, rg_AAA_CAD = round(rg_AAA_CAD, 3), rg_AAA_TAA = round(rg_AAA_TAA, 3),
                    rg_CAD_TAA = round(rg_CAD_TAA, 3), P_AAATAA_vs_CADTAA, P_AAACAD_vs_CADTAA, P_AAATAA_vs_AAACAD)])
fwrite(taa_tests, file.path(p0_dir, "P0_TAA_Specificity_Wald_Tests.tsv"), sep = "\t")

# ==================== 3. 1-Factor vs 2-Factor CFA 模型比较（补充材料透明报告） ====================
message("\n=== 3. CFA 1-Factor vs 2-Factor Model Comparison (Non-UKB Cohorts) ===")
sub4 <- subset_SV(out_ldsc, c("AAA_MVP", "AAA_FinnGen", "CAD_MVP", "CAD_FinnGen"))
mod_1f <- "
  Vasc_F =~ NA*AAA_MVP + AAA_FinnGen + CAD_MVP + CAD_FinnGen
  Vasc_F ~~ 1*Vasc_F
  AAA_MVP     ~~ v1*AAA_MVP;     v1 > 0.0001
  AAA_FinnGen ~~ v2*AAA_FinnGen; v2 > 0.0001
  CAD_MVP     ~~ v3*CAD_MVP;     v3 > 0.0001
  CAD_FinnGen ~~ v4*CAD_FinnGen; v4 > 0.0001
"
mod_2f <- "
  AAA_F =~ NA*AAA_MVP + AAA_FinnGen
  CAD_F =~ NA*CAD_MVP + CAD_FinnGen
  AAA_F ~~ 1*AAA_F; CAD_F ~~ 1*CAD_F; AAA_F ~~ CAD_F
  AAA_MVP     ~~ v1*AAA_MVP;     v1 > 0.0001
  AAA_FinnGen ~~ v2*AAA_FinnGen; v2 > 0.0001
  CAD_MVP     ~~ v3*CAD_MVP;     v3 > 0.0001
  CAD_FinnGen ~~ v4*CAD_FinnGen; v4 > 0.0001
"
f1 <- usermodel(sub4, estimation = "DWLS", model = mod_1f, std.lv = TRUE)
f2 <- usermodel(sub4, estimation = "DWLS", model = mod_2f, std.lv = TRUE)
cfa_comp <- rbind(
  cbind(data.table(model = "1Factor_CommonVascular"), as.data.table(f1$modelfit)),
  cbind(data.table(model = "2Factor_AAA_vs_CAD"),     as.data.table(f2$modelfit))
)
cfa_comp[, `:=`(delta_chisq_vs_1F = chisq[1] - chisq, delta_df = df[1] - df, delta_AIC = AIC - AIC[1])]
print(cfa_comp)
fwrite(cfa_comp, file.path(p0_dir, "P0_CFA_1Factor_vs_2Factor_Comparison.tsv"), sep = "\t")

# ==================== 4. 严格 0% 样本重叠跨库一致性（MVP EUR vs FinnGen R13） ====================
message("\n=== 4. Strict 0%-Overlap Cross-Biobank Concordance (MVP EUR vs FinnGen R13) ===")
p2_mvp <- fread(file.path(res2_dir, "Phase2_GenomicSEM_MVP_ZeroOverlap_Core45.tsv"))
p2_fg  <- fread(file.path(res2_dir, "Phase2_GenomicSEM_FinnGen_ZeroOverlap_Core45.tsv"))
m_mf   <- merge(p2_mvp, p2_fg, by = "biomarker_id", suffixes = c("_MVP", "_FG"))

mf_cor <- rbindlist(lapply(c("rg_AAA", "rg_CAD", "rg_Shared", "rg_Div", "rg_AAA_uniq", "rg_CAD_uniq"), function(col) {
  x <- m_mf[[paste0(col, "_MVP")]]; y <- m_mf[[paste0(col, "_FG")]]
  ct <- cor.test(x, y)
  data.table(metric = col, n = length(x), pearson_r = ct$estimate, p_value = ct$p.value,
             same_sign_n = sum(x * y > 0, na.rm = TRUE), same_sign_pct = round(100 * mean(x * y > 0, na.rm = TRUE), 1))
}))
print(mf_cor)
fwrite(mf_cor, file.path(p0_dir, "P0_Strict0Overlap_MVP_vs_FinnGen_Core45.tsv"), sep = "\t")

# Phase 3A LAVA：MVP vs FinnGen 互为严格 0% 重叠跨库一致性
biv_mvp <- fread(file.path(res3a_dir, "LAVA_bivar_ZeroOverlap_MVP.tsv"))
biv_fg  <- fread(file.path(res3a_dir, "LAVA_bivar_ZeroOverlap_FinnGen.tsv"))
lava_mf <- merge(biv_mvp[, .(locus, chr, start, stop, rho_MVP = rho, p_MVP = p, FDR_MVP = FDR_bivar)],
                 biv_fg[,  .(locus, rho_FG = rho, p_FG = p, FDR_FG = FDR_bivar)], by = "locus")
lava_mf_sig <- lava_mf[FDR_MVP < 0.05]
message(sprintf("  LAVA MVP vs FinnGen (0%% overlap): shared tested=%d (r=%.3f, P=%.2e); MVP FDR<0.05 in FG=%d (same dir=%d/%d = %.1f%%, p_FG<0.05=%d)",
                nrow(lava_mf), cor(lava_mf$rho_MVP, lava_mf$rho_FG), cor.test(lava_mf$rho_MVP, lava_mf$rho_FG)$p.value,
                nrow(lava_mf_sig), sum(lava_mf_sig$rho_MVP * lava_mf_sig$rho_FG > 0), nrow(lava_mf_sig),
                100 * mean(lava_mf_sig$rho_MVP * lava_mf_sig$rho_FG > 0),
                sum(lava_mf_sig$rho_MVP * lava_mf_sig$rho_FG > 0 & lava_mf_sig$p_FG < 0.05)))
fwrite(lava_mf, file.path(p0_dir, "P0_Strict0Overlap_LAVA_MVP_vs_FinnGen.tsv"), sep = "\t")

# ==================== 5. 修复 Phase 3B 赢家诅咒：MVP 固定主发现同一代谢物样本外检验 ====================
message("\n=== 5. Phase 3B Fixed-Mediator Out-of-Sample Attenuation (No Winner's Curse) ===")
td_disc  <- fread(file.path(res3b_dir, "LAVA3B_TopMediator_Summary_Discovery_metaEUR18.tsv"))
pcor_mvp <- fread(file.path(res3b_dir, "LAVA3B_pcor_ZeroOverlap_MVP_metaEUR18.tsv"))

fixed_rep <- merge(
  td_disc[, .(locus, chr, start, stop, mediator_disc = mediator,
              rho_raw_disc = rho_raw, p_raw_disc = p_raw,
              pcor_disc = pcor, pcor_p_disc = pcor_p,
              att_raw_disc = attenuation_pct)],
  pcor_mvp[, .(locus, mediator_disc = mediator,
               rho_raw_mvp = rho_raw, p_raw_mvp = p_raw,
               pcor_mvp = pcor, pcor_p_mvp = pcor_p,
               att_raw_mvp = attenuation_pct)],
  by = c("locus", "mediator_disc"), all.x = TRUE
)

# 截断 >100% 为 100% 并显式标记符号翻转（sign_flip），同时计算绝对衰减 delta_abs_rho
fixed_rep[, `:=`(
  sign_flip_disc      = is.finite(rho_raw_disc) & is.finite(pcor_disc) & (rho_raw_disc * pcor_disc < 0),
  att_capped_disc     = fifelse(is.finite(att_raw_disc), pmin(pmax(att_raw_disc, -100), 100), NA_real_),
  sign_flip_mvp       = is.finite(rho_raw_mvp)  & is.finite(pcor_mvp)  & (rho_raw_mvp  * pcor_mvp  < 0),
  att_capped_mvp      = fifelse(is.finite(att_raw_mvp),  pmin(pmax(att_raw_mvp,  -100), 100), NA_real_)
)]

setorder(fixed_rep, p_raw_disc)
fwrite(fixed_rep, file.path(p0_dir, "P0_Phase3B_FixedMediator_OutOfSample_MVP.tsv"), sep = "\t")

sub_valid <- fixed_rep[p_raw_disc < 0.05 & p_raw_mvp < 0.05 & (rho_raw_disc * rho_raw_mvp > 0) & is.finite(att_capped_mvp)]
sp <- cor.test(sub_valid$att_capped_disc, sub_valid$att_capped_mvp, method = "spearman")
message(sprintf("  Fixed-mediator Discovery vs MVP attenuation concordance (n=%d): Spearman rho = %.3f (P = %.2e)",
                nrow(sub_valid), sp$estimate, sp$p.value))
print(sub_valid[1:min(20, nrow(sub_valid)),
                .(locus, mediator_disc, rho_raw_disc = round(rho_raw_disc, 2), att_capped_disc = round(att_capped_disc, 1),
                  sign_flip_disc, rho_raw_mvp = round(rho_raw_mvp, 2), att_capped_mvp = round(att_capped_mvp, 1), pcor_p_mvp = signif(pcor_p_mvp, 2))])

message("\n=== Script 07 (P0-1) Complete! ===")
