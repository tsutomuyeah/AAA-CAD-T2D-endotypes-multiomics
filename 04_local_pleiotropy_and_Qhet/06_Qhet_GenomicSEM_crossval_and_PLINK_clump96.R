library(data.table)
library(GenomicSEM)

proj_dir   <- "~/CAD"
p0_dir     <- path.expand("~/slsdsc_work/p0_results")
plink_dir  <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
sbp_full_f <- path.expand("~/slsdsc_work/raw/GCST90310294.h.tsv.gz")
out_dir    <- p0_dir

plink_bin <- Sys.which("plink")
if (!nzchar(plink_bin) && requireNamespace("genetics.binaRies", quietly = TRUE)) {
  plink_bin <- genetics.binaRies::get_plink_binary()
}
stopifnot(nzchar(plink_bin))

# 0. 读取 101 个 Discovery Q 哨兵位点（含 FinnGen 100/101 对齐数据）
q101_disc <- fread(file.path(proj_dir, "results_P0_fixes/P0_5_QSNP_GWAS/P0_5_QSNP_GenomeWide_LeadLoci_Discovery.tsv"))
stopifnot(nrow(q101_disc) == 101L)

# ==============================================================================
# PART 1: PLINK LD Clumping on the 101 LD-Block Sentinels (r2 < 0.1, 500kb & 1Mb)
# ==============================================================================
message("=== PART 1: PLINK LD Clumping of 101 LD-Block Sentinels ===")
run_clump_101 <- function(kb_win, r2_thr = 0.1) {
  td <- tempfile("clump101_"); dir.create(td); on.exit(unlink(td, recursive = TRUE), add = TRUE)
  kept <- character()
  clump_details <- list()
  for (chr in sort(unique(q101_disc$CHR))) {
    sub <- q101_disc[CHR == chr, .(SNP, P = P_QSNP)]
    in_f  <- file.path(td, sprintf("c%d.txt", chr))
    out_p <- file.path(td, sprintf("c%d_out", chr))
    bfile <- file.path(plink_dir, sprintf("1000G.EUR.QC.%d", chr))
    fwrite(sub, in_f, sep = "\t")
    cmd <- sprintf('"%s" --bfile "%s" --clump "%s" --clump-p1 1 --clump-p2 1 --clump-r2 %g --clump-kb %d --out "%s" --silent',
                   plink_bin, bfile, in_f, r2_thr, kb_win, out_p)
    system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
    cf <- paste0(out_p, ".clumped")
    if (file.exists(cf)) {
      cd <- fread(cf)
      kept <- c(kept, cd$SNP)
      clump_details[[length(clump_details) + 1L]] <- cd
    } else {
      kept <- c(kept, sub$SNP)
    }
  }
  list(kept = unique(kept), merged = setdiff(q101_disc$SNP, kept), details = rbindlist(clump_details, fill = TRUE))
}

cl500  <- run_clump_101(500,  0.1)
cl1000 <- run_clump_101(1000, 0.1)
message(sprintf("LD-independent loci (r2 < 0.1, 500 kb): %d / 101 | Merged: %s",
                length(cl500$kept), paste(cl500$merged, collapse = ", ")))
message(sprintf("LD-independent loci (r2 < 0.1, 1000 kb): %d / 101 | Merged: %s",
                length(cl1000$kept), paste(cl1000$merged, collapse = ", ")))

# 查看被合并 SNP 的归属与所在分类 (opp44 中被合并了几个？)
if (length(cl500$merged) > 0) {
  print(q101_disc[SNP %in% cl500$merged, .(locus, CHR, BP, SNP, P_QSNP, qsnp_class)])
}
opp44_snps <- q101_disc[qsnp_class == "Antagonistic_OppositeSign_BothSig", SNP]
message(sprintf("Opp44 surviving r2<0.1, 500kb: %d / 44 | surviving 1000kb: %d / 44",
                sum(opp44_snps %in% cl500$kept), sum(opp44_snps %in% cl1000$kept)))

# ==============================================================================
# PART 2: Cross-Validation against Native GenomicSEM::userGWAS(..., Q_SNP=TRUE)
# ==============================================================================
message("\n=== PART 2: Cross-Validating 101 Sentinels with Native GenomicSEM::userGWAS (Q_SNP=TRUE) ===")
out_ldsc <- readRDS(file.path(proj_dir, "results_phase1/Outcome_7x7_LDSC.rds"))
all_nms  <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen", "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
dimnames(out_ldsc$S) <- list(all_nms, all_nms)
dimnames(out_ldsc$I) <- list(all_nms, all_nms)

# 切出 AAA_AAAgen 与 CAD_Aragam 的 2x2 LDSC 对象
idx2 <- match(c("AAA_AAAgen", "CAD_Aragam"), all_nms)
p_tot <- length(all_nms)
mid <- matrix(0L, p_tot, p_tot)
mid[lower.tri(mid, diag = TRUE)] <- seq_len(p_tot * (p_tot + 1L) / 2L)
mid[upper.tri(mid)] <- t(mid)[upper.tri(mid)]
v2 <- mid[idx2, idx2][lower.tri(mid[idx2, idx2], diag = TRUE)]
cov2 <- list(
  V = out_ldsc$V[v2, v2, drop = FALSE],
  S = out_ldsc$S[idx2, idx2, drop = FALSE],
  I = out_ldsc$I[idx2, idx2, drop = FALSE],
  N = if (length(out_ldsc$N) == nrow(out_ldsc$V)) out_ldsc$N[v2] else out_ldsc$N,
  m = out_ldsc$m
)
# 标准化 S/V 使得 AAA 与 CAD 遗传方差均为 1，从而在等载荷公共因子模型下检验等遗传标准差效应
# 用 GenomicSEM 原生 sumstats() 准备 101 个 SNP 的精确输入
td_g <- tempfile("gsem_q101_"); dir.create(td_g); on.exit(unlink(td_g, recursive = TRUE), add = TRUE)
bim_ref <- fread(file.path(proj_dir, "lava_ref/1000G_EUR.bim"), header = FALSE,
                 col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))
# 用 1000G EUR .frq 或从原文件提取 MAF；先从原文件抽这 101 个 SNP
da_raw <- fread(file.path(proj_dir, "raw/meta-AAAgen-final-sumstat.txt.gz"), showProgress = FALSE)
hdr_a <- names(da_raw)
af_a  <- intersect(c("AF","af","EAF","eaf","alt_af","Freq","freq","effect_allele_frequency"), hdr_a)[1]
da_101 <- merge(q101_disc[, .(SNP, CHR, BP)],
                da_raw[, .(CHR = chr, BP = pos, A1 = alt, A2 = ref, BETA = Effectsize, SE = Effectsize_SD,
                           P = pvalue, MAF = if (!is.na(af_a)) get(af_a) else NA_real_, N = N)],
                by = c("CHR", "BP"))
da_101[, N := 151321] # AAAgen median Neff (4*39221*1086107/1125328)

dc_raw <- fread(file.path(proj_dir, "raw/GCST90132314.h.tsv.gz"), showProgress = FALSE)
hdr_c <- names(dc_raw); pk <- function(v) intersect(v, hdr_c)[1]
dc_101 <- dc_raw[get(pk(c("hm_rsid","rsid","SNP"))) %chin% q101_disc$SNP]
dc_101 <- dc_101[, .(
  SNP  = get(pk(c("hm_rsid","rsid","SNP"))),
  A1   = get(pk(c("hm_effect_allele","effect_allele","A1"))),
  A2   = get(pk(c("hm_other_allele","other_allele","A2"))),
  BETA = get(pk(c("hm_beta","beta","BETA"))),
  SE   = get(pk(c("standard_error","SE"))),
  P    = get(pk(c("p_value","P"))),
  EAF  = get(pk(c("hm_effect_allele_frequency","effect_allele_frequency","EAF"))),
  N    = 613021 # Aragam median Neff (4*181522*984168/1165690)
)]
rm(da_raw, dc_raw); gc(FALSE)

# 构造参考面板 MAF 表 (直接用 Aragam EAF 作为 EUR MAF 参考)
ref_101 <- merge(q101_disc[, .(SNP, CHR, BP)], dc_101[, .(SNP, A1, A2, MAF = pmin(EAF, 1 - EAF))], by = "SNP")
ref_101 <- ref_101[!duplicated(SNP) & is.finite(MAF) & MAF > 0.005]
ref_f <- file.path(td_g, "ref101.txt"); fwrite(ref_101, ref_f, sep = "\t")
f_a101 <- file.path(td_g, "aaa101.txt"); fwrite(da_101[, .(SNP, A1, A2, BETA, SE, P, N)], f_a101, sep = "\t")
f_c101 <- file.path(td_g, "cad101.txt"); fwrite(dc_101[, .(SNP, A1, A2, BETA, SE, P, N)], f_c101, sep = "\t")

# 运行 GenomicSEM::sumstats() + userGWAS() (约束标准化等载荷，使 2 指标模型 1-df 识别)
p_ss <- sumstats(
  files = c(f_a101, f_c101), ref = ref_f,
  trait.names = c("AAA_AAAgen", "CAD_Aragam"),
  se.logit = c(TRUE, TRUE), OLS = c(FALSE, FALSE), linprob = c(FALSE, FALSE),
  N = c(151321, 613021), info.filter = 0, maf.filter = 0.005, keep.indel = FALSE, parallel = FALSE
)
# 将两指标载荷按各自 LDSC sqrt(h2) 比例固定（等价于在单位遗传方差尺度下比较 g_AAA == g_CAD），释放 F~SNP 与 1-df Q_SNP
s_a <- sqrt(cov2$S[1, 1]); s_c <- sqrt(cov2$S[2, 2])
r_ac <- cov2$S[1, 2] / (s_a * s_c)
mod_gsem <- sprintf("
  F =~ %.6f*AAA_AAAgen + %.6f*CAD_Aragam
  F ~~ %.6f*F
  AAA_AAAgen ~~ %.6f*AAA_AAAgen
  CAD_Aragam ~~ %.6f*CAD_Aragam
  F ~ SNP
", s_a, s_c, r_ac, cov2$S[1,1]*(1 - r_ac), cov2$S[2,2]*(1 - r_ac))

gsem_res <- userGWAS(covstruc = cov2, SNPs = p_ss, estimation = "DWLS",
                     model = mod_gsem, Q_SNP = TRUE, parallel = FALSE, smooth_check = FALSE)
gsem_dt <- as.data.table(gsem_res[[1]])[lhs == "F" & rhs == "SNP",
                                       .(SNP, Q_GenomicSEM = Q_SNP, P_Q_GenomicSEM = Q_SNP_pval, beta_F = est, SE_F = SE)]

cmp_q <- merge(q101_disc[, .(locus, CHR, BP, SNP, Z_AAA, Z_CAD, Q_Analytic = Q_SNP, P_Q_Analytic = P_QSNP, qsnp_class)],
               gsem_dt, by = "SNP", all.x = TRUE)
cmp_q[, `:=`(
  in_clump500  = SNP %in% cl500$kept,
  in_clump1000 = SNP %in% cl1000$kept,
  in_MHC       = (CHR == 6 & BP >= 25000000 & BP <= 34000000)
)]
ok_g <- cmp_q[is.finite(Q_GenomicSEM)]
message(sprintf("GenomicSEM userGWAS Q_SNP cross-validation (n=%d / 101):", nrow(ok_g)))
message(sprintf("  Pearson r(Q_Analytic, Q_GenomicSEM)  = %.4f", cor(ok_g$Q_Analytic, ok_g$Q_GenomicSEM)))
message(sprintf("  Spearman rho(Q_Analytic, Q_GenomicSEM) = %.4f", cor(ok_g$Q_Analytic, ok_g$Q_GenomicSEM, method = "spearman")))
message(sprintf("  Median ratio Q_GenomicSEM / Q_Analytic = %.4f", median(ok_g$Q_GenomicSEM / ok_g$Q_Analytic)))
message(sprintf("  Passing P_Q_GenomicSEM < 5e-8: %d / %d (Opp44: %d / %d)",
                sum(ok_g$P_Q_GenomicSEM < 5e-8), nrow(ok_g),
                sum(ok_g$P_Q_GenomicSEM < 5e-8 & ok_g$qsnp_class == "Antagonistic_OppositeSign_BothSig"),
                sum(ok_g$qsnp_class == "Antagonistic_OppositeSign_BothSig")))
fwrite(cmp_q, file.path(out_dir, "P0_Q101_GenomicSEM_CrossVal_and_LDClump.tsv"), sep = "\t")

# ==============================================================================
# PART 3: Full 100/101 FinnGen SBP-Overlapping vs Non-SBP Opposite-Sign Check
# ==============================================================================
message("\n=== PART 3: Full 100/101 FinnGen Opposite-Sign Check (SBP vs Non-SBP) ===")
# 读取全密度 FinnGen AAA & CAD 提取全部 100/101 位点
fg_dir <- file.path(proj_dir, "Finngen")
read_fg_q <- function(fn) {
  d <- fread(file.path(fg_dir, fn), select = c("ref","alt","rsids","beta","sebeta","pval"), showProgress = FALSE)
  setnames(d, c("A2","A1","SNP","BETA","SE","P"))
  has_c <- grepl(",", d$SNP, fixed = TRUE)
  d_ok <- d[!has_c & SNP %chin% q101_disc$SNP]
  if (any(has_c)) {
    dc <- d[has_c]; sp <- strsplit(dc$SNP, ",", fixed = TRUE)
    dc_e <- dc[rep(seq_len(nrow(dc)), lengths(sp))]; dc_e[, SNP := unlist(sp)]
    d_ok <- rbind(d_ok, dc_e[SNP %chin% q101_disc$SNP])
  }
  d_ok[!duplicated(SNP), .(SNP, A1 = toupper(A1), A2 = toupper(A2), Z = BETA / SE, P)]
}
fg_a <- read_fg_q("finngen_R13_I9_ABAORTANEUR.gz")
fg_c <- read_fg_q("finngen_R13_I9_CORATHER.gz")

sbp_full <- fread(sbp_full_f, select = c("rsid", "p_value"), showProgress = FALSE)
setnames(sbp_full, c("SNP", "P_SBP"))
sbp_101 <- sbp_full[SNP %chin% q101_disc$SNP][!duplicated(SNP)]

m100 <- merge(q101_disc[, .(SNP, locus, qsnp_class)], sbp_101, by = "SNP", all.x = TRUE)
m100 <- merge(m100, fg_a, by = "SNP")
m100 <- merge(m100, fg_c, by = "SNP", suffixes = c("_A", "_C"))
sgn <- fifelse(m100$A1_A == m100$A1_C, 1, fifelse(m100$A1_A == m100$A2_C, -1, NA_real_))
m100[, `:=`(is_sbp_gws = !is.na(P_SBP) & P_SBP < 5e-8, opp_fg = (Z_A * (Z_C * sgn)) < 0)]
tab100 <- table(SBP_GWS = m100$is_sbp_gws, OppSign_FinnGen = m100$opp_fg)
print(tab100); print(fisher.test(tab100))
fwrite(m100, file.path(out_dir, "P0_Q100_FinnGen_Full_SBP_OppSign_Audit.tsv"), sep = "\t")

# ==============================================================================
# PART 4: Print Exact Tambets EstBB 249 GWAS Catalog Accessions & 2-Factor CFA Fit
# ==============================================================================
message("\n=== PART 4: Tambets EstBB Manifest GCST Range & Clean CFA Fit ===")
man_f <- file.path(proj_dir, "Tambets_EstBB_249_manifest.tsv")
if (file.exists(man_f)) {
  man <- fread(man_f)
  acc_col <- grep("acc|gcst|study", names(man), ignore.case = TRUE, value = TRUE)[1]
  if (!is.na(acc_col)) {
    accs <- sort(unique(na.omit(as.character(man[[acc_col]]))))
    message(sprintf("Tambets EstBB manifest (%d rows) %s range: %s to %s",
                    nrow(man), acc_col, head(accs, 1), tail(accs, 1)))
  }
}
cfa_fit_f <- file.path(proj_dir, "results_phase2/CFA_ZeroOverlap_4Cohort_clean_fit.tsv")
if (file.exists(cfa_fit_f)) {
  message("Saved Clean 2-Factor CFA fit:")
  print(fread(cfa_fit_f))
}