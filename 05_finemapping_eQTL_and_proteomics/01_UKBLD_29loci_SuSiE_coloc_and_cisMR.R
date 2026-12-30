library(data.table)
library(susieR)
library(coloc)

# ==================== 0. 路径、Python 自动探测与 28 窗口映射 ====================
proj_dir <- "~/CAD"
win_dir  <- file.path(proj_dir, "window")
esbb_dir <- file.path(proj_dir, "EsBB")
dec_dir  <- file.path(proj_dir, "deCODE_pQTL")
fg_dir   <- file.path(proj_dir, "Finngen")
rf_dir   <- file.path(proj_dir, "p0_risk_factors")
gtex_p1  <- file.path(proj_dir, "results_P1_GTEx_eQTL", "extracted_gtex_26loci")
ref_dir  <- file.path(proj_dir, "lava_ref")
loc_file <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
p0_dir   <- file.path(proj_dir, "results_P0_fixes")
p07_tmp  <- file.path(p0_dir,   "P0_7_Final_Audit_Upgrade", "tmp_work")
out_dir  <- file.path(p0_dir,   "P2_Full29_UKB_LD_and_CleanDrugMatrix")
tmp_dir  <- file.path(out_dir,  "tmp_py")
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

# 自动探测带有 scipy/numpy/pandas 的 python3 路径（兼容 RStudio PATH 差异）
py_cands <- unique(c(
  Sys.which("python3"),
  "/opt/homebrew/bin/python3",
  "/usr/local/bin/python3",
  path.expand("~/miniconda3/bin/python3"),
  path.expand("~/anaconda3/bin/python3"),
  "/usr/bin/python3"
))
py_cands <- py_cands[nzchar(py_cands) & file.exists(py_cands)]
py_bin <- NA_character_
for (pb in py_cands) {
  chk <- tryCatch(system2(pb, c("-c", shQuote("import scipy.sparse, numpy, pandas; print('PY_OK')")),
                          stdout = TRUE, stderr = TRUE), error = function(e) "")
  if (any(grepl("PY_OK", chk))) { py_bin <- pb; break }
}
stopifnot("Could not find python3 with scipy/numpy/pandas!" = !is.na(py_bin))
message("Using Python binary: ", py_bin)

py_helper <- file.path(tmp_dir, "extract_ukb_ld_sub.py")
writeLines(c(
  "import sys, numpy as np, pandas as pd, scipy.sparse as sp",
  "gz_path, npz_path, idx_csv, out_bin = sys.argv[1:5]",
  "idx = pd.read_csv(idx_csv, header=None)[0].to_numpy(dtype=np.int64)",
  "R_sp = sp.load_npz(npz_path).tocsr()",
  "R_sub = R_sp[idx, :][:, idx].toarray().astype(np.float64)",
  "if np.allclose(np.tril(R_sub, k=-1), 0.0):",
  "    R_sub = R_sub + R_sub.T - np.diag(np.diag(R_sub))",
  "elif np.allclose(np.triu(R_sub, k=1), 0.0):",
  "    R_sub = R_sub + R_sub.T - np.diag(np.diag(R_sub))",
  "else:",
  "    R_sub = 0.5 * (R_sub + R_sub.T)",
  "np.fill_diagonal(R_sub, 1.0)",
  "np.clip(R_sub, -1.0, 1.0, out=R_sub)",
  "R_sub.astype('<f8').tofile(out_bin)"
), py_helper)

# 扫描全部已配对的 3 Mb 窗口
npz_files <- sort(list.files(win_dir, pattern = "\\.npz2?$", full.names = TRUE))
parse_win <- function(fp) {
  bn <- sub("\\.npz2?$", "", basename(fp))
  gz <- file.path(win_dir, paste0(bn, ".gz"))
  if (!file.exists(gz)) return(NULL)
  m  <- regmatches(bn, regexec("^chr([0-9]+)_([0-9]+)_([0-9]+)$", bn))[[1]]
  if (length(m) != 4) return(NULL)
  data.table(window = bn, chr = as.integer(m[2]), w_start = as.integer(m[3]), w_stop = as.integer(m[4]),
             gz_path = gz, npz_path = fp)
}
win_dt <- rbindlist(lapply(npz_files, parse_win))
message(sprintf("Detected %d paired UKB EUR 3 Mb LD windows in CAD/window/.", nrow(win_dt)))

# 全部 29 个核心位点（24 旗舰 + 5 核心 Q_SNP 探索性位点）
loci_all   <- fread(loc_file)
phactr_loc <- loci_all[CHR == 6 & START <= 12903957 & STOP >= 12903957, LOC][1]
target29 <- data.table(
  locus = c(112, 96, 47, 2351, 2137, 1722, 1264, 2318, 1351, 1468, 225,
            1398, 1084, 2474, 1581, 1852,
            1711, 1712, 1519, 2076, 1949,
            2079, 1794, phactr_loc,
            1589, 382, 2255, 731, 2071),
  gene_label = c(
    "1q21_IL6R", "1p13_SORT1", "1p32_PCSK9", "19q13_APOE", "16q13_CETP",
    "11q23_APOA5", "8p21_LPL", "19p13_LDLR", "8q24_TRIB1", "9q33_DAB2IP", "2p24_APOB",
    "9p21_CDKN2B_AS1", "6q25_LPA", "22q12_HORMAD2_LIF", "10q24_CNNM2", "12q24_SCARB1",
    "11q22.2_MMP1_3_12", "11q22.3_PDGFD", "10p11_JCAD", "15q24_CYP1A1_CSK", "13q34_COL4A2_dn",
    "15q25_CHRNA5_ADAMTS7", "12q13_LRP1", "6p24_PHACTR1_EDN1",
    "10q25_TCF7L2", "2q33_WDR12_ICA1L", "18q11_RBBP8", "4q31_ZNF827", "15q22.33_SMAD3"
  ),
  locus_set = c(rep("Flagship24", 24), rep("QSNP_Key5", 5))
)
target29 <- merge(target29, loci_all[, .(locus = LOC, chr = CHR, start = START, stop = STOP)], by = "locus", sort = FALSE)

# 匹配覆盖率最高的 3 Mb 窗口（容忍 SMAD3 末尾 89 kb 边界微溢出，确保 29/29 全部纳管）
active29 <- rbindlist(lapply(seq_len(nrow(target29)), function(i) {
  r <- target29[i]
  wc <- win_dt[chr == r$chr]
  if (nrow(wc) == 0) return(NULL)
  wc[, ov_bp := pmax(0L, pmin(w_stop, r$stop) - pmax(w_start, r$start))]
  wc <- wc[ov_bp > 0.80 * (r$stop - r$start)]
  if (nrow(wc) == 0) return(NULL)
  setorder(wc, -ov_bp)
  cbind(r, wc[1, .(window, w_start, w_stop, gz_path, npz_path)])
}))
message(sprintf("Matched %d / 29 target loci to UKB EUR 3 Mb LD windows.", nrow(active29)))
if (nrow(active29) < 29L) {
  warning("Missing loci: ", paste(setdiff(target29$gene_label, active29$gene_label), collapse = ", "))
}

# ==================== 1. 读取 29 区块的 UKB .gz 非回文参考表 ====================
read_ukb_gz <- function(gz_p) {
  d <- fread(gz_p, showProgress = FALSE)
  nms <- tolower(names(d)); setnames(d, nms)
  c_rs <- intersect(c("rsid", "snp"), nms)[1]
  c_ch <- intersect(c("chromosome", "chr"), nms)[1]
  c_bp <- intersect(c("position", "bp", "pos"), nms)[1]
  c_a1 <- intersect(c("allele1", "a1"), nms)[1]
  c_a2 <- intersect(c("allele2", "a2"), nms)[1]
  d[, py_idx := .I - 1L]
  out <- d[, .(py_idx, SNP = get(c_rs), CHR = as.integer(sub("^chr", "", get(c_ch), ignore.case = TRUE)),
               BP = as.integer(get(c_bp)), A1_ld = toupper(get(c_a1)), A2_ld = toupper(get(c_a2)))]
  out[nchar(A1_ld) == 1L & nchar(A2_ld) == 1L &
        !((A1_ld == "A" & A2_ld == "T") | (A1_ld == "T" & A2_ld == "A") |
          (A1_ld == "C" & A2_ld == "G") | (A1_ld == "G" & A2_ld == "C")) &
        !is.na(SNP) & SNP != "" & !duplicated(SNP)]
}

ukb_loc_snps <- list()
for (i in seq_len(nrow(active29))) {
  r <- active29[i]
  g_dt  <- read_ukb_gz(r$gz_path)
  st_u  <- max(r$start, r$w_start)
  sp_u  <- min(r$stop,  r$w_stop)
  sub_g <- g_dt[CHR == r$chr & BP >= st_u & BP <= sp_u]
  sub_g[, locus := r$locus]
  ukb_loc_snps[[as.character(r$locus)]] <- sub_g
}
ref_ukb <- unique(rbindlist(ukb_loc_snps), by = c("CHR", "BP", "SNP"))
all_rs  <- unique(ref_ukb$SNP)
message(sprintf("Locked %s non-palindromic UKB-LD SNPs across %d loci.", format(length(all_rs), big.mark = ","), nrow(active29)))

align_to_ukb <- function(dt, ref_dt, apply_n_filter = TRUE, maf_floor = 0.01) {
  if (!"EAF" %in% names(dt)) dt[, EAF := NA_real_]
  m <- merge(dt[, .(SNP, A1 = toupper(A1), A2 = toupper(A2), BETA, SE, P, N, EAF)],
             ref_dt[, .(SNP, CHR, BP, A1_ld, A2_ld, py_idx)], by = "SNP")
  c1 <- chartr("ACGT", "TGCA", m$A1); c2 <- chartr("ACGT", "TGCA", m$A2)
  m[, `:=`(
    same = (A1 == A1_ld & A2 == A2_ld) | (c1 == A1_ld & c2 == A2_ld),
    flip = (A1 == A2_ld & A2 == A1_ld) | (c1 == A2_ld & c2 == A1_ld)
  )]
  m[flip == TRUE, `:=`(BETA = -BETA, EAF = fifelse(is.finite(EAF), 1 - EAF, NA_real_))]
  m <- m[(same | flip) & is.finite(BETA) & is.finite(SE) & SE > 0 & !duplicated(SNP)]
  m[, `:=`(Z = BETA / SE, MAF = fifelse(is.finite(EAF), pmin(EAF, 1 - EAF), NA_real_))]
  if (any(is.finite(m$MAF))) m <- m[is.na(MAF) | MAF >= maf_floor | abs(Z) >= 4.5]
  if (apply_n_filter && any(is.finite(m$N)) && length(unique(m$N[is.finite(m$N)])) > 1L) {
    n_max <- quantile(m$N, 0.99, na.rm = TRUE)
    m <- m[is.finite(N) & N >= 0.80 * n_max]
  }
  m[, .(SNP, CHR, BP, py_idx, A1 = A1_ld, A2 = A2_ld, BETA, SE, Z, P, N, MAF)]
}

# ==================== 2. 提取 6 个结局（Disc, MVP, FinnGen）在 29 区块的全密度对齐数据 ====================
message("\n=== Loading 6 Outcome GWAS across 29 UKB-LD Loci ===")
ss6_ukb <- list()

# AAA_AAAgen
f_aaa <- file.path(proj_dir, "meta-AAAgen-final-sumstat.txt.gz")
hdr_a <- names(fread(f_aaa, nrows = 0))
af_a  <- intersect(c("AF","af","EAF","eaf","alt_af","Freq","freq","effect_allele_frequency"), hdr_a)[1]
sel_a <- as.character(na.omit(c("chr","pos","ref","alt","N","Effectsize","Effectsize_SD","pvalue", af_a)))
da <- fread(f_aaa, select = sel_a, showProgress = FALSE)
setnames(da, sel_a, c("CHR","BP","A2","A1","N","BETA","SE","P", if (!is.na(af_a)) "EAF"))
if (is.na(af_a)) da[, EAF := NA_real_]
da <- merge(da, ref_ukb[, .(CHR, BP, SNP)], by = c("CHR", "BP"))
ss6_ukb[["AAA_AAAgen"]] <- align_to_ukb(da, ref_ukb, TRUE); rm(da); gc(FALSE)

# CAD_Aragam
f_ara <- file.path(proj_dir, "GCST90132314.h.tsv.gz")
hdr <- names(fread(f_ara, nrows = 0)); pick <- function(v) intersect(v, hdr)[1]
c_af <- pick(c("hm_effect_allele_frequency","effect_allele_frequency","EAF"))
c_n  <- pick(c("n","N","sample_size"))
sel_c <- as.character(na.omit(c(pick(c("hm_rsid","rsid","SNP")), pick(c("hm_effect_allele","effect_allele","A1")),
                                pick(c("hm_other_allele","other_allele","A2")), pick(c("hm_beta","beta","BETA")),
                                pick(c("standard_error","SE")), pick(c("p_value","P")), c_af, c_n)))
dc <- fread(f_ara, select = sel_c, na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
setnames(dc, sel_c, c("SNP","A1","A2","BETA","SE","P", if (!is.na(c_af)) "EAF", if (!is.na(c_n)) "N"))
if (is.na(c_n)) dc[, N := 1165690L]
ss6_ukb[["CAD_Aragam"]] <- align_to_ukb(dc[SNP %chin% all_rs], ref_ukb, TRUE); rm(dc); gc(FALSE)

# MVP AAA & CAD
load_mvp_u <- function(fname) {
  hdr_m <- names(fread(file.path(proj_dir, fname), nrows = 0))
  af_c  <- intersect(c("effect_allele_frequency","af","AF"), hdr_m)[1]
  sel   <- as.character(na.omit(c("rsid","effect_allele","other_allele","odds_ratio","ci_lower","ci_upper","p_value","n", af_c)))
  d <- fread(file.path(proj_dir, fname), select = sel, na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
  d <- d[rsid %chin% all_rs & is.finite(odds_ratio) & odds_ratio > 0]
  d[, BETA := log(odds_ratio)]
  z975 <- qnorm(0.975)
  d[, SE_ci := fifelse(is.finite(ci_upper)&is.finite(ci_lower)&ci_upper>ci_lower&ci_lower>0,
                       (log(ci_upper)-log(ci_lower))/(2*z975), NA_real_)]
  d[, Z_p := fifelse(is.finite(p_value)&p_value>1e-300&p_value<1, abs(qnorm(p_value/2)), NA_real_)]
  d[, SE := fifelse(is.finite(Z_p)&Z_p>0&abs(BETA)>1e-8, abs(BETA)/Z_p, SE_ci)]
  d[, EAF := if (!is.na(af_c)) get(af_c) else NA_real_]
  align_to_ukb(d[is.finite(SE)&SE>0, .(SNP=rsid, A1=effect_allele, A2=other_allele, BETA, SE, P=p_value, N=as.integer(n), EAF)], ref_ukb, TRUE)
}
ss6_ukb[["AAA_MVP"]] <- load_mvp_u("GCST90475994.tsv.gz")
ss6_ukb[["CAD_MVP"]] <- load_mvp_u("GCST90475936.tsv.gz")

# FinnGen AAA & CAD (用于 Part C 洁净版药物靶点矩阵三队列验证)
load_fg_u <- function(fname, n_tot) {
  d <- fread(file.path(fg_dir, fname), select = c("ref","alt","rsids","pval","beta","sebeta","af_alt"),
             na.strings = c("NA","","NaN"), showProgress = FALSE)
  setnames(d, c("A2","A1","SNP","P","BETA","SE","EAF"))
  has_c <- grepl(",", d$SNP, fixed = TRUE)
  d_ok  <- d[!has_c & SNP %chin% all_rs]
  if (any(has_c)) {
    dc <- d[has_c]; sp <- strsplit(dc$SNP, ",", fixed = TRUE)
    dc_e <- dc[rep(seq_len(nrow(dc)), lengths(sp))]; dc_e[, SNP := unlist(sp)]
    d_ok <- rbind(d_ok, dc_e[SNP %chin% all_rs])
  }
  d_ok[, N := as.integer(n_tot)]
  align_to_ukb(d_ok, ref_ukb, FALSE)
}
ss6_ukb[["AAA_FinnGen"]] <- load_fg_u("finngen_R13_I9_ABAORTANEUR.gz", 465124L)
ss6_ukb[["CAD_FinnGen"]] <- load_fg_u("finngen_R13_I9_CORATHER.gz",    463134L)

# ==================== 3. UKB LD 切片器与统一 L=10 SuSiE-RSS 函数 ====================
load_ukb_R_subset <- function(gz_p, npz_p, py_indices, snp_names) {
  idx_f <- file.path(tmp_dir, "cur_idx.csv")
  bin_f <- file.path(tmp_dir, "cur_R.bin")
  writeLines(as.character(py_indices), idx_f)
  ret <- system2(py_bin, shQuote(c(py_helper, gz_p, npz_p, idx_f, bin_f)))
  stopifnot("Python UKB LD slice failed" = ret == 0L)
  m <- length(py_indices)
  vec <- readBin(bin_f, what = "double", n = m * m, size = 8L, endian = "little")
  R <- matrix(vec, nrow = m, ncol = m, byrow = TRUE)
  rownames(R) <- colnames(R) <- snp_names
  R
}

run_ukb_susie <- function(z_vec, R_mat, n_med, snp_ids, locus_id, gene_lab, arm_nm, phen_nm, L_max = 10L) {
  names(z_vec) <- snp_ids; rownames(R_mat) <- colnames(R_mat) <- snp_ids
  lead_raw_snp <- snp_ids[which.max(abs(z_vec))]
  s_raw <- tryCatch(suppressWarnings(estimate_s_rss(z_vec, R_mat, n = n_med, method = "null-mle")), error = function(e) NA_real_)
  s_kr  <- if (is.finite(s_raw) && s_raw >= 0 && s_raw < 0.8) s_raw else 0.005
  kr    <- tryCatch(suppressWarnings(kriging_rss(z_vec, R_mat, n = n_med, s = s_kr)), error = function(e) NULL)
  keep  <- rep(TRUE, length(z_vec))
  out_dt <- NULL
  if (!is.null(kr) && !is.null(kr$conditional_dist)) {
    cd <- kr$conditional_dist
    is_out <- is.finite(cd$logLR) & (cd$logLR > 2) & (abs(cd$z) > 2)
    keep <- !is_out
    if (any(is_out)) {
      out_dt <- data.table(
        locus = locus_id, gene_label = gene_lab, arm = arm_nm, phenotype = phen_nm,
        SNP = snp_ids[is_out], Z_obs = round(cd$z[is_out], 3),
        Z_pred = round(cd$condmean[is_out], 3), logLR = round(cd$logLR[is_out], 2),
        is_lead_GWAS_SNP = (snp_ids[is_out] == lead_raw_snp)
      )
    }
  }
  n_out <- sum(!keep); lead_rm <- (lead_raw_snp %chin% snp_ids[!keep])
  if (sum(keep) < 25L) keep <- rep(TRUE, length(z_vec))
  z_c <- z_vec[keep]; R_c <- R_mat[keep, keep, drop = FALSE]
  s_clean <- tryCatch(suppressWarnings(estimate_s_rss(z_c, R_c, n = n_med, method = "null-mle")), error = function(e) s_kr)
  s_use   <- if (is.finite(s_clean)) min(max(s_clean, 0.001), 0.25) else 0.005
  R_reg   <- (1 - s_use) * R_c + s_use * diag(nrow(R_c))
  rownames(R_reg) <- colnames(R_reg) <- names(z_c)

  fit <- tryCatch(suppressWarnings(susie_rss(z = z_c, R = R_reg, n = n_med, L = L_max,
                                             estimate_residual_variance = FALSE, refine = TRUE)),
                  error = function(e) NULL)
  if (is.null(fit)) {
    return(list(fit = NULL, kept_snps = names(z_c), s_raw = s_raw, n_out = n_out, lead_rm = lead_rm,
                s_clean = s_clean, n_cs = 0L, cs_sizes = "", top_snp = NA_character_, top_pip = NA_real_,
                top_z = NA_real_, cs_snps = character(), out_dt = out_dt))
  }
  cs_list <- fit$sets$cs
  valid_idx <- integer()
  if (!is.null(cs_list) && length(cs_list) > 0) {
    for (k in seq_along(cs_list)) if (max(abs(z_c[cs_list[[k]]]), na.rm = TRUE) >= 3.5) valid_idx <- c(valid_idx, k)
  }
  valid_cs <- if (length(valid_idx) > 0) cs_list[valid_idx] else list()
  cs_snps  <- if (length(valid_cs) > 0) unique(names(z_c)[unlist(valid_cs)]) else character()
  cs_sizes <- if (length(valid_cs) > 0) paste(lengths(valid_cs), collapse = ",") else ""
  cand_i   <- if (length(valid_cs) > 0) unique(unlist(valid_cs)) else which(abs(z_c) >= 3.5)
  best_i   <- if (length(cand_i) > 0) cand_i[which.max(fit$pip[cand_i])] else which.max(abs(z_c))
  colnames(fit$alpha) <- colnames(fit$lbf_variable) <- names(fit$pip) <- names(z_c)
  list(fit = fit, kept_snps = names(z_c), s_raw = s_raw, n_out = n_out, lead_rm = lead_rm,
       s_clean = s_clean, n_cs = length(valid_cs), cs_sizes = cs_sizes,
       top_snp = names(z_c)[best_i], top_pip = fit$pip[best_i], top_z = z_c[best_i],
       cs_snps = cs_snps, out_dt = out_dt)
}

# ==================== 4. PART B: 全部 29 位点统一 UKB EUR LD SuSiE-RSS (L=10) + coloc.susie ====================
message("\n=== PART B: Unified Full 29-Locus UKB EUR 3Mb LD SuSiE-RSS (L=10) + coloc.susie ===")
diag_rows <- list(); dk <- 0L
pair_rows <- list(); pk <- 0L
rm_rows   <- list(); rk <- 0L

for (i in seq_len(nrow(active29))) {
  r <- active29[i]; loc_id <- r$locus; g_lab <- r$gene_label
  g_sub <- ukb_loc_snps[[as.character(loc_id)]]
  message(sprintf("[%02d/%02d] Locus %d (%s) via %s", i, nrow(active29), loc_id, g_lab, r$window))

  for (ac in list(list(arm = "Discovery", aaa = "AAA_AAAgen", cad = "CAD_Aragam"),
                  list(arm = "MVP_EUR",   aaa = "AAA_MVP",    cad = "CAD_MVP"))) {
    da <- ss6_ukb[[ac$aaa]][SNP %chin% g_sub$SNP]
    dc <- ss6_ukb[[ac$cad]][SNP %chin% g_sub$SNP]
    sh <- intersect(da$SNP, dc$SNP)
    if (length(sh) < 30L) next
    if (length(sh) > 3500L) {
      da_s <- da[match(sh, SNP)]; dc_s <- dc[match(sh, SNP)]
      sf   <- (abs(da_s$Z) >= 3.0) | (abs(dc_s$Z) >= 3.0)
      maf_e <- fifelse(is.finite(dc_s$MAF), dc_s$MAF, fifelse(is.finite(da_s$MAF), da_s$MAF, 0.05))
      sh   <- sh[order(!sf, -maf_e)[1:3500L]]
    }
    sh_dt <- g_sub[match(sh, SNP)][order(BP)]; sh <- sh_dt$SNP
    R_u   <- load_ukb_R_subset(r$gz_path, r$npz_path, sh_dt$py_idx, sh)

    da_m <- da[match(sh, SNP)]; dc_m <- dc[match(sh, SNP)]
    na <- median(da_m$N, na.rm = TRUE); nc <- median(dc_m$N, na.rm = TRUE)
    ra <- run_ukb_susie(da_m$Z, R_u, na, sh, loc_id, g_lab, ac$arm, ac$aaa, L_max = 10L)
    rc <- run_ukb_susie(dc_m$Z, R_u, nc, sh, loc_id, g_lab, ac$arm, ac$cad, L_max = 10L)
    if (!is.null(ra$out_dt)) { rk <- rk + 1L; rm_rows[[rk]] <- ra$out_dt }
    if (!is.null(rc$out_dt)) { rk <- rk + 1L; rm_rows[[rk]] <- rc$out_dt }

    ov_cs <- intersect(ra$cs_snps, rc$cs_snps)
    ld_r2 <- if (!is.na(ra$top_snp) && !is.na(rc$top_snp)) R_u[ra$top_snp, rc$top_snp]^2 else NA_real_

    max_h4 <- NA_real_; h3_at_best <- NA_real_; best_dir <- NA_character_; best_hit1 <- NA_character_; best_hit2 <- NA_character_
    if (!is.null(ra$fit) && !is.null(rc$fit) && ra$n_cs > 0 && rc$n_cs > 0) {
      sh2 <- intersect(ra$kept_snps, rc$kept_snps)
      if (length(sh2) >= 25L) {
        if (length(sh2) == length(ra$kept_snps) && length(sh2) == length(rc$kept_snps)) {
          fa2 <- ra$fit; fc2 <- rc$fit
        } else {
          R2  <- R_u[sh2, sh2, drop = FALSE]
          sa2 <- min(max(ra$s_clean, 0.001), 0.25); sc2 <- min(max(rc$s_clean, 0.001), 0.25)
          fa2 <- tryCatch(suppressWarnings(susie_rss(z = setNames(da[match(sh2, SNP), Z], sh2),
                                                     R = (1-sa2)*R2 + sa2*diag(length(sh2)), n = na, L = 10L,
                                                     estimate_residual_variance = FALSE)), error = function(e) NULL)
          fc2 <- tryCatch(suppressWarnings(susie_rss(z = setNames(dc[match(sh2, SNP), Z], sh2),
                                                     R = (1-sc2)*R2 + sc2*diag(length(sh2)), n = nc, L = 10L,
                                                     estimate_residual_variance = FALSE)), error = function(e) NULL)
        }
        if (!is.null(fa2) && !is.null(fc2)) {
          cs_res <- tryCatch(suppressWarnings(coloc.susie(fa2, fc2)), error = function(e) NULL)
          if (!is.null(cs_res) && !is.null(cs_res$summary) && nrow(cs_res$summary) > 0) {
            cs_s <- as.data.table(cs_res$summary)
            h1 <- as.character(cs_s$hit1); h2 <- as.character(cs_s$hit2)
            cs_s[, `:=`(
              z_hit1_AAA = round(da[match(h1, SNP), Z], 2),
              z_hit2_CAD = round(dc[match(h2, SNP), Z], 2),
              r2_hit1_hit2 = round(R_u[cbind(h1, h2)]^2, 4),
              dir_hit1 = ifelse(da[match(h1, SNP), Z] * dc[match(h1, SNP), Z] > 0, "Concordant", "Antagonistic")
            )]
            cs_s <- cs_s[abs(z_hit1_AAA) >= 3.5 & abs(z_hit2_CAD) >= 3.5]
            if (nrow(cs_s) > 0) {
              setorder(cs_s, -PP.H4.abf)
              max_h4 <- cs_s$PP.H4.abf[1]; h3_at_best <- cs_s$PP.H3.abf[1]
              best_dir <- cs_s$dir_hit1[1]; best_hit1 <- cs_s$hit1[1]; best_hit2 <- cs_s$hit2[1]
              pk <- pk + 1L
              pair_rows[[pk]] <- cbind(data.table(locus = loc_id, gene_label = g_lab, locus_set = r$locus_set, arm = ac$arm), cs_s)
            }
          }
        }
      }
    }

    h4_h3_call <- fcase(
      is.finite(max_h4) & max_h4 >= 0.80 & best_dir == "Antagonistic", "H4_Antagonistic_Pleiotropy",
      is.finite(max_h4) & max_h4 >= 0.80 & best_dir == "Concordant",   "H4_Concordant_Shared",
      is.finite(h3_at_best) & h3_at_best >= 0.80,                      "H3_Distinct_Causal_Variants",
      default = "Indeterminate_or_NoDualCS"
    )
    dk <- dk + 1L
    diag_rows[[dk]] <- data.table(
      locus = loc_id, gene_label = g_lab, locus_set = r$locus_set, window = r$window, arm = ac$arm, n_snps = length(sh),
      s_clean_AAA = round(ra$s_clean, 4), n_out_AAA = ra$n_out, lead_rm_AAA = ra$lead_rm,
      n_cs_AAA = ra$n_cs, cs_sizes_AAA = ra$cs_sizes, top_snp_AAA = ra$top_snp, top_z_AAA = round(ra$top_z, 2), top_pip_AAA = round(ra$top_pip, 4),
      s_clean_CAD = round(rc$s_clean, 4), n_out_CAD = rc$n_out, lead_rm_CAD = rc$lead_rm,
      n_cs_CAD = rc$n_cs, cs_sizes_CAD = rc$cs_sizes, top_snp_CAD = rc$top_snp, top_z_CAD = round(rc$top_z, 2), top_pip_CAD = round(rc$top_pip, 4),
      same_top_snp = identical(ra$top_snp, rc$top_snp), lead_r2_ukb = round(ld_r2, 4),
      n_overlap_cs95 = length(ov_cs), overlap_cs_snps = paste(head(ov_cs, 8), collapse = ","),
      best_hit1 = best_hit1, best_hit2 = best_hit2,
      coloc_susie_PPH4 = round(max_h4, 4), coloc_susie_PPH3 = round(h3_at_best, 4),
      best_coloc_dir = best_dir, H4_vs_H3_Call = h4_h3_call
    )
  }
}

diag29_dt <- rbindlist(diag_rows, fill = TRUE)
pair29_dt <- rbindlist(pair_rows, fill = TRUE)
rm29_dt   <- rbindlist(rm_rows,   fill = TRUE)
fwrite(diag29_dt, file.path(out_dir, "P2_Full29Loci_UKB_LD_SuSiE_Diagnostics.tsv"), sep = "\t")
if (nrow(pair29_dt) > 0) fwrite(pair29_dt, file.path(out_dir, "P2_Full29Loci_UKB_LD_ColocSuSiE_Pairs.tsv"), sep = "\t")
if (nrow(rm29_dt) > 0)   fwrite(rm29_dt,   file.path(out_dir, "P2_Full29Loci_UKB_LD_Kriging_Removed_SNPs.tsv"), sep = "\t")

# ==================== 5. PART B-EXT: 三大专项多信号 UKB-LD coloc.susie（TCF7L2, IL6R, PDGFD） ====================
message("\n=== PART B-EXT: Targeted Multi-Signal UKB-LD coloc.susie (TCF7L2, IL6R, PDGFD) ===")
ext_cs_list <- list(); ek <- 0L

run_pair_cs_ukb <- function(tag, loc_id, dt1, nm1, dt2, nm2, L1 = 8L, L2 = 8L) {
  r <- active29[locus == loc_id][1]
  g_sub <- ukb_loc_snps[[as.character(loc_id)]]
  sh <- intersect(intersect(dt1$SNP, dt2$SNP), g_sub$SNP)
  if (length(sh) < 40L) return(NULL)
  if (length(sh) > 3500L) {
    d1s <- dt1[match(sh, SNP)]; d2s <- dt2[match(sh, SNP)]
    sf  <- (abs(d1s$Z) >= 3) | (abs(d2s$Z) >= 3)
    sh  <- sh[order(!sf, -fifelse(is.finite(d1s$MAF), d1s$MAF, 0.05))[1:3500L]]
  }
  sh_dt <- g_sub[match(sh, SNP)][order(BP)]; sh <- sh_dt$SNP
  R_u <- load_ukb_R_subset(r$gz_path, r$npz_path, sh_dt$py_idx, sh)
  d1m <- dt1[match(sh, SNP)]; d2m <- dt2[match(sh, SNP)]
  f1 <- run_ukb_susie(d1m$Z, R_u, median(d1m$N, na.rm = TRUE), sh, loc_id, tag, "Ext", nm1, L_max = L1)
  f2 <- run_ukb_susie(d2m$Z, R_u, median(d2m$N, na.rm = TRUE), sh, loc_id, tag, "Ext", nm2, L_max = L2)
  if (is.null(f1$fit) || is.null(f2$fit) || f1$n_cs == 0 || f2$n_cs == 0) {
    return(data.table(tag = tag, locus = loc_id, trait1 = nm1, trait2 = nm2,
                      n_cs1 = f1$n_cs, n_cs2 = f2$n_cs, hit1 = f1$top_snp, hit2 = f2$top_snp,
                      PP.H3.abf = NA_real_, PP.H4.abf = NA_real_, note = "NoDualCS"))
  }
  sh2 <- intersect(f1$kept_snps, f2$kept_snps)
  if (length(sh2) == length(f1$kept_snps) && length(sh2) == length(f2$kept_snps)) {
    fa <- f1$fit; fb <- f2$fit
  } else {
    R2 <- R_u[sh2, sh2, drop = FALSE]
    s1 <- min(max(f1$s_clean, 0.001), 0.25); s2 <- min(max(f2$s_clean, 0.001), 0.25)
    fa <- suppressWarnings(susie_rss(z = setNames(dt1[match(sh2, SNP), Z], sh2), R = (1-s1)*R2 + s1*diag(length(sh2)),
                                     n = median(d1m$N, na.rm = TRUE), L = L1, estimate_residual_variance = FALSE))
    fb <- suppressWarnings(susie_rss(z = setNames(dt2[match(sh2, SNP), Z], sh2), R = (1-s2)*R2 + s2*diag(length(sh2)),
                                     n = median(d2m$N, na.rm = TRUE), L = L2, estimate_residual_variance = FALSE))
  }
  cs <- tryCatch(suppressWarnings(coloc.susie(fa, fb)), error = function(e) NULL)
  if (is.null(cs) || is.null(cs$summary) || nrow(cs$summary) == 0) return(NULL)
  cs_s <- as.data.table(cs$summary)
  h1 <- as.character(cs_s$hit1); h2 <- as.character(cs_s$hit2)
  cs_s[, `:=`(
    tag = tag, locus = loc_id, trait1 = nm1, trait2 = nm2,
    n_cs1 = f1$n_cs, n_cs2 = f2$n_cs,
    z1_hit1 = round(dt1[match(h1, SNP), Z], 2),
    z2_hit2 = round(dt2[match(h2, SNP), Z], 2),
    r2_hit1_hit2 = round(R_u[cbind(h1, h2)]^2, 4),
    note = "coloc.susie"
  )]
  cs_s
}

# 5.1 TCF7L2 (1589): T2D + GTEx Artery_Aorta TCF7L2 eQTL vs AAA/CAD
if (1589L %in% active29$locus) {
  ref1589 <- ukb_loc_snps[["1589"]]
  f_t2d <- list.files(rf_dir, pattern = "Suzuki\\.Nature2024\\.T2DGGI\\.EUR\\.sumstats\\.(zip|txt|tsv|gz)$",
                      recursive = TRUE, full.names = TRUE, ignore.case = TRUE)[1]
  dt2 <- fread(f_t2d, select = c("Chromsome","Position","EffectAllele","NonEffectAllele","Beta","SE","EAF","Pval","Ncases","Ncontrols"),
               na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
  setnames(dt2, c("CHR","BP","A1","A2","BETA","SE","EAF","P","Nca","Nco"))
  dt2 <- merge(dt2[CHR == 10L], ref1589[, .(CHR, BP, SNP)], by = c("CHR", "BP"))
  dt2[, N := Nca + Nco]
  t2d_u <- align_to_ukb(dt2, ref1589, FALSE); rm(dt2)

  f_aorta_tcf <- file.path(p07_tmp, "TCF7L2_Artery_Aorta.tsv.gz")
  gt_tcf <- fread(f_aorta_tcf, select = c("rsid","ref","alt","beta","se","pvalue","maf","an","type"),
                  na.strings = c("NA","","NaN"), showProgress = FALSE)
  gt_tcf <- gt_tcf[type == "SNP" & rsid %chin% ref1589$SNP]
  gt_tcf[, `:=`(SNP = rsid, A1 = toupper(alt), A2 = toupper(ref), BETA = beta, SE = se, P = pvalue, N = as.integer(round(an/2)), EAF = maf)]
  aorta_tcf_u <- align_to_ukb(gt_tcf, ref1589, FALSE)

  for (cfg in list(
    list("TCF7L2_AAA_vs_T2D",       ss6_ukb[["AAA_AAAgen"]], "AAA_AAAgen", t2d_u,       "T2D_Suzuki_EUR"),
    list("TCF7L2_CAD_vs_T2D",       ss6_ukb[["CAD_Aragam"]], "CAD_Aragam", t2d_u,       "T2D_Suzuki_EUR"),
    list("TCF7L2_MVP_AAA_vs_T2D",   ss6_ukb[["AAA_MVP"]],    "AAA_MVP",    t2d_u,       "T2D_Suzuki_EUR"),
    list("TCF7L2_MVP_CAD_vs_T2D",   ss6_ukb[["CAD_MVP"]],    "CAD_MVP",    t2d_u,       "T2D_Suzuki_EUR"),
    list("TCF7L2_AAA_vs_AortaEQTL", ss6_ukb[["AAA_AAAgen"]], "AAA_AAAgen", aorta_tcf_u, "GTEx_Aorta_TCF7L2"),
    list("TCF7L2_CAD_vs_AortaEQTL", ss6_ukb[["CAD_Aragam"]], "CAD_Aragam", aorta_tcf_u, "GTEx_Aorta_TCF7L2"),
    list("TCF7L2_T2D_vs_AortaEQTL", t2d_u,                   "T2D_Suzuki", aorta_tcf_u, "GTEx_Aorta_TCF7L2")
  )) {
    res <- run_pair_cs_ukb(cfg[[1]], 1589L, cfg[[2]], cfg[[3]], cfg[[4]], cfg[[5]])
    if (!is.null(res)) { ek <- ek + 1L; ext_cs_list[[ek]] <- res }
  }
}

# 5.2 IL6R (112): deCODE sIL-6R vs CAD_Aragam / AAA_AAAgen + rs2228145/rs4129267/rs11265621 LD 审计
if (112L %in% active29$locus) {
  ref112 <- ukb_loc_snps[["112"]]
  r112   <- active29[locus == 112L][1]
  f_il6r <- list.files(dec_dir, pattern = "15602_43_IL6R", full.names = TRUE)[1]
  if (!is.na(f_il6r) && file.exists(f_il6r)) {
    dp <- fread(f_il6r, select = c("Chrom","rsids","effectAllele","otherAllele","Beta","SE","Pval","N","ImpMAF"),
                na.strings = c("NA","","NaN"), showProgress = FALSE)
    dp <- dp[Chrom == "chr1" & rsids %chin% ref112$SNP]
    setnames(dp, c("Chrom","SNP","A1","A2","BETA","SE","P","N","EAF"))
    il6r_u <- align_to_ukb(dp, ref112, FALSE); rm(dp)
    for (tr in c("AAA_AAAgen", "CAD_Aragam", "AAA_MVP", "CAD_MVP")) {
      res <- run_pair_cs_ukb(paste0("IL6R_sIL6R_vs_", tr), 112L, ss6_ukb[[tr]], tr, il6r_u, "deCODE_sIL6R")
      if (!is.null(res)) { ek <- ek + 1L; ext_cs_list[[ek]] <- res }
    }
  }
  # 精确 UKB LD r2 矩阵: rs2228145 vs rs4129267 vs rs11265621
  il_snps <- c("rs2228145", "rs4129267", "rs11265621")
  il_sub  <- ref112[SNP %chin% il_snps]
  if (nrow(il_sub) >= 2L) {
    R_il <- load_ukb_R_subset(r112$gz_path, r112$npz_path, il_sub$py_idx, il_sub$SNP)
    fwrite(as.data.table(round(R_il^2, 4), keep.rownames = "SNP"),
           file.path(out_dir, "P2_IL6R_3SNPs_UKB_LD_r2_Matrix.tsv"), sep = "\t")
    message("IL6R exact UKB EUR LD r2 matrix (rs2228145 / rs4129267 / rs11265621):")
    print(round(R_il^2, 4))
  }
}

# 5.3 PDGFD (1712): GTEx Artery_Aorta PDGFD eQTL vs AAA/CAD
if (1712L %in% active29$locus && file.exists(file.path(gtex_p1, "Artery_Aorta_26loci.tsv.gz"))) {
  ref1712 <- ukb_loc_snps[["1712"]]
  gt_p <- fread(file.path(gtex_p1, "Artery_Aorta_26loci.tsv.gz"),
                select = c("rsid","gene_id","ref","alt","beta","se","pvalue","maf","an","type"),
                na.strings = c("NA","","NaN"), showProgress = FALSE)
  gt_p <- gt_p[gene_id == "ENSG00000170962" & type == "SNP" & rsid %chin% ref1712$SNP]
  gt_p[, `:=`(SNP = rsid, A1 = toupper(alt), A2 = toupper(ref), BETA = beta, SE = se, P = pvalue, N = as.integer(round(an/2)), EAF = maf)]
  aorta_pdg_u <- align_to_ukb(gt_p, ref1712, FALSE)
  for (tr in c("AAA_AAAgen", "CAD_Aragam", "CAD_MVP")) {
    res <- run_pair_cs_ukb(paste0("PDGFD_AortaEQTL_vs_", tr), 1712L, ss6_ukb[[tr]], tr, aorta_pdg_u, "GTEx_Aorta_PDGFD")
    if (!is.null(res)) { ek <- ek + 1L; ext_cs_list[[ek]] <- res }
  }
}

ext_cs_dt <- rbindlist(ext_cs_list, fill = TRUE)
if (nrow(ext_cs_dt) > 0) fwrite(ext_cs_dt, file.path(out_dir, "P2_Targeted_MultiSignal_ColocSuSiE_TCF7L2_IL6R_PDGFD.tsv"), sep = "\t")

# ==================== 6. PART C: 洁净版表 5（UKB-LD 校正多工具 gIVW/PCA-IVW + 单信号 Wald） ====================
message("\n=== PART C: Rebuilding Clean Table 5 (Drug Target Matrix) ===")

# 广义逆方差加权 (Burgess et al. gIVW) 与 PCA-IVW (保留 99% 特征方差) 函数
run_givw_and_pca <- function(bx, sex, by, sey, R_mat, inhib_sign = -1) {
  # inhib_sign = -1 表示模拟降低 1 SD 暴露; +1 表示模拟升高 1 SD 暴露 (如 sIL-6R)
  k <- length(bx)
  if (k == 1L) {
    est <- inhib_sign * (by[1] / bx[1])
    se  <- abs(sey[1] / bx[1])
    return(list(n_iv = 1L, method = "Single_Wald", F_mean = (bx[1]/sex[1])^2,
                beta = est, se = se, OR = exp(est), lo = exp(est - 1.96*se), hi = exp(est + 1.96*se),
                p = 2*pnorm(-abs(est/se)), pca_OR = NA_real_, pca_p = NA_real_))
  }
  # 仅对 LD 矩阵做轻微 1e-4 岭正则确保正定可逆
  R_pd <- 0.9999 * R_mat + 0.0001 * diag(k)
  Omega <- (sey %o% sey) * R_pd
  Om_inv <- solve(Omega)
  bx_eff <- inhib_sign * bx
  denom  <- as.numeric(t(bx_eff) %*% Om_inv %*% bx_eff)
  est    <- as.numeric(t(bx_eff) %*% Om_inv %*% by) / denom
  # 考虑异质性 (multiplicative random effects when Q/df > 1)
  resid  <- by - est * bx_eff
  Q_stat <- as.numeric(t(resid) %*% Om_inv %*% resid)
  phi    <- if (k > 1L) max(1, Q_stat / (k - 1L)) else 1
  se     <- sqrt(phi / denom)

  # PCA-IVW (Burgess 2017) 稳健复核
  Phi_m <- (bx_eff %o% bx_eff) * Om_inv
  eg    <- eigen(Phi_m, symmetric = TRUE)
  vals  <- pmax(eg$values, 0)
  n_pc  <- max(1L, which(cumsum(vals) / sum(vals) >= 0.99)[1])
  V_pc  <- eg$vectors[, seq_len(n_pc), drop = FALSE]
  bx_p  <- as.numeric(t(V_pc) %*% bx_eff)
  by_p  <- as.numeric(t(V_pc) %*% by)
  Om_p  <- t(V_pc) %*% Omega %*% V_pc
  Om_pi <- solve(Om_p)
  est_p <- as.numeric(t(bx_p) %*% Om_pi %*% by_p) / as.numeric(t(bx_p) %*% Om_pi %*% bx_p)
  se_p  <- sqrt(1 / as.numeric(t(bx_p) %*% Om_pi %*% bx_p))

  list(n_iv = k, method = paste0("gIVW_UKB_LD (k=", k, ")"), F_mean = mean((bx/sex)^2),
       beta = est, se = se, OR = exp(est), lo = exp(est - 1.96*se), hi = exp(est + 1.96*se),
       p = 2*pnorm(-abs(est/se)), pca_OR = exp(est_p), pca_p = 2*pnorm(-abs(est_p/se_p)))
}

# 从目标区块内以 r2 < 0.20 (UKB LD) 筛出准独立强顺式工具变量 (P < 5e-8, F > 10)
select_cis_ivs_ukb <- function(exp_dt, loc_id, r2_max = 0.20, max_k = 15L) {
  r <- active29[locus == loc_id][1]
  g_sub <- ukb_loc_snps[[as.character(loc_id)]]
  cand <- exp_dt[SNP %chin% g_sub$SNP & P < 5e-8 & (Z^2) > 10]
  if (nrow(cand) == 0) return(list(dt = cand, R = matrix(numeric(0), 0, 0)))
  setorder(cand, P)
  cand <- cand[1:min(nrow(cand), 200L)] # 仅取前 200 最显著做 UKB LD 剪枝，极速
  c_g  <- g_sub[match(cand$SNP, SNP)]
  R_c  <- load_ukb_R_subset(r$gz_path, r$npz_path, c_g$py_idx, cand$SNP)
  kept <- integer()
  for (i in seq_len(nrow(cand))) {
    if (length(kept) >= max_k) break
    if (length(kept) == 0L || max(R_c[i, kept]^2) < r2_max) kept <- c(kept, i)
  }
  list(dt = cand[kept], R = R_c[kept, kept, drop = FALSE])
}

# 读取 EstBB ApoB 完整数据（在 PCSK9 与 APOB 区块）
esbb_map <- fread(file.path(p0_dir, "P0_4_EsBB5_Verified_Mapping.tsv"))
apob_acc <- esbb_map[biomarker_id == "ApoB", study_accession][1]
f_apob_e <- file.path(esbb_dir, paste0(apob_acc, ".tsv.gz"))
ref_pa   <- unique(rbind(ukb_loc_snps[["47"]], ukb_loc_snps[["225"]]), by = "SNP")
d_apob   <- fread(f_apob_e, select = c("rsid","effect_allele","other_allele","beta","standard_error",
                                       "effect_allele_frequency","neg_log_10_p_value","n"),
                  na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
setnames(d_apob, c("SNP","A1","A2","BETA","SE","EAF","MLOGP","N"))
d_apob <- d_apob[SNP %chin% ref_pa$SNP]; d_apob[, P := 10^(-MLOGP)]
# 1. 先检查当前匹配到了哪些位点（看 47 PCSK9 和 225 APOB 是否在列）
message(sprintf("Matched loci in active29: %d / 29", nrow(active29)))
miss_loci <- setdiff(target29$gene_label, active29$gene_label)
if (length(miss_loci) > 0) message("Missing from CAD/window/: ", paste(miss_loci, collapse = ", "))

# 2. 安全续跑 Part C（改用 rbindlist + 逐位点存在性保护）
esbb_map <- fread(file.path(p0_dir, "P0_4_EsBB5_Verified_Mapping.tsv"))
apob_acc <- esbb_map[biomarker_id == "ApoB", study_accession][1]
f_apob_e <- file.path(esbb_dir, paste0(apob_acc, ".tsv.gz"))

ref_pa_list <- Filter(Negate(is.null), list(ukb_loc_snps[["47"]], ukb_loc_snps[["225"]]))
apob_estbb_u <- NULL
if (length(ref_pa_list) > 0) {
  ref_pa <- unique(rbindlist(ref_pa_list, fill = TRUE), by = "SNP")
  d_apob <- fread(f_apob_e, select = c("rsid","effect_allele","other_allele","beta","standard_error",
                                       "effect_allele_frequency","neg_log_10_p_value","n"),
                  na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
  setnames(d_apob, c("SNP","A1","A2","BETA","SE","EAF","MLOGP","N"))
  d_apob <- d_apob[SNP %chin% ref_pa$SNP]; d_apob[, P := 10^(-MLOGP)]
  apob_estbb_u <- align_to_ukb(d_apob, ref_pa, FALSE); rm(d_apob)
}

# 读取 Lp_a (1084)
lpa_u <- NULL
if (!is.null(ukb_loc_snps[["1084"]])) {
  ref1084 <- ukb_loc_snps[["1084"]]
  d_lpa   <- fread(file.path(rf_dir, "GCST90468081.tsv.gz"),
                   select = c("rs_id","effect_allele","other_allele","beta","standard_error","p_value","n","effect_allele_frequency"),
                   na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
  setnames(d_lpa, c("SNP","A1","A2","BETA","SE","P","N","EAF"))
  lpa_u <- align_to_ukb(d_lpa[SNP %chin% ref1084$SNP], ref1084, FALSE); rm(d_lpa)
}

# 安全读取 deCODE 蛋白
load_dec_u_safe <- function(pat, loc_id, chr_s) {
  ref_l <- ukb_loc_snps[[as.character(loc_id)]]
  fp    <- list.files(dec_dir, pattern = pat, full.names = TRUE)[1]
  if (is.null(ref_l) || is.na(fp) || !file.exists(fp)) return(NULL)
  dp <- fread(fp, select = c("Chrom","rsids","effectAllele","otherAllele","Beta","SE","Pval","N","ImpMAF"),
              na.strings = c("NA","","NaN"), showProgress = FALSE)
  dp <- dp[Chrom == chr_s & rsids %chin% ref_l$SNP]
  setnames(dp, c("Chrom","SNP","A1","A2","BETA","SE","P","N","EAF"))
  align_to_ukb(dp, ref_l, FALSE)
}
dec_il6r  <- load_dec_u_safe("15602_43_IL6R",      112L,  "chr1")
dec_pcsk9 <- load_dec_u_safe("5231_79_PCSK9",       47L,  "chr1")
dec_apob  <- load_dec_u_safe("2797_56_APOB",       225L,  "chr2")
dec_mmp12 <- load_dec_u_safe("4496_60_MMP12",     1711L, "chr11")
dec_mmp1  <- load_dec_u_safe("4924_32_MMP1_MMP_1",1711L, "chr11")

drug_rows <- list(); drk <- 0L
add_drug_entry <- function(tier, target, exp_src, loc_id, iv_dt, R_iv, inhib_sign, simul_desc, cad_coloc_note) {
  if (is.null(iv_dt) || nrow(iv_dt) == 0) return(invisible(NULL))
  arms_def <- list(
    list(arm = "Discovery",   aaa = "AAA_AAAgen",  cad = "CAD_Aragam"),
    list(arm = "MVP_EUR",     aaa = "AAA_MVP",     cad = "CAD_MVP"),
    list(arm = "FinnGen_0Ov", aaa = "AAA_FinnGen", cad = "CAD_FinnGen")
  )
  for (ac in arms_def) {
    da <- ss6_ukb[[ac$aaa]]; dc <- ss6_ukb[[ac$cad]]
    sh <- intersect(intersect(iv_dt$SNP, da$SNP), dc$SNP)
    if (length(sh) == 0) next
    ix <- match(sh, iv_dt$SNP)
    e_s <- iv_dt[ix]; a_s <- da[match(sh, SNP)]; c_s <- dc[match(sh, SNP)]
    R_s <- R_iv[ix, ix, drop = FALSE]
    ra  <- run_givw_and_pca(e_s$BETA, e_s$SE, a_s$BETA, a_s$SE, R_s, inhib_sign = inhib_sign)
    rc  <- run_givw_and_pca(e_s$BETA, e_s$SE, c_s$BETA, c_s$SE, R_s, inhib_sign = inhib_sign)
    drk <<- drk + 1L
    drug_rows[[drk]] <<- data.table(
      Tier = tier, Target = target, Exposure_Source = exp_src, Locus = loc_id, Arm = ac$arm,
      Simulation = simul_desc, Method = ra$method, N_IVs = ra$n_iv,
      Lead_IVs = paste(head(sh, 4), collapse = ","), Mean_F = round(ra$F_mean, 1),
      OR_AAA = round(ra$OR, 3), CI_lo_AAA = round(ra$lo, 3), CI_hi_AAA = round(ra$hi, 3), P_AAA = ra$p,
      PCA_OR_AAA = round(ra$pca_OR, 3),
      OR_CAD = round(rc$OR, 3), CI_lo_CAD = round(rc$lo, 3), CI_hi_CAD = round(rc$hi, 3), P_CAD = rc$p,
      PCA_OR_CAD = round(rc$pca_OR, 3),
      Note = cad_coloc_note
    )
  }
}

# C1. PCSK9
if (!is.null(ukb_loc_snps[["47"]]) && !is.null(apob_estbb_u)) {
  iv_pcsk9_apob <- select_cis_ivs_ukb(apob_estbb_u[SNP %chin% ukb_loc_snps[["47"]]$SNP], 47L, r2_max = 0.20, max_k = 10L)
  add_drug_entry("Anchor_Shared_Benefit", "PCSK9", "EstBB_ApoB (Primary)", 47L,
                 iv_pcsk9_apob$dt, iv_pcsk9_apob$R, -1, "-1 SD ApoB via PCSK9", "Primary lipid exposure; dual-arm UKB-LD colocalized")
}
if (!is.null(dec_pcsk9)) {
  add_drug_entry("Anchor_Shared_Benefit_Sens", "PCSK9", "deCODE_PCSK9_pQTL (Sens)", 47L,
                 dec_pcsk9[SNP == "rs11591147"], matrix(1, 1, 1, dimnames = list("rs11591147","rs11591147")), -1,
                 "-1 SD plasma PCSK9 (R46L)", "Protein sensitivity; note potential SomaScan missense epitope effect")
}

# C2. APOB
if (!is.null(ukb_loc_snps[["225"]]) && !is.null(apob_estbb_u)) {
  iv_apob_estbb <- select_cis_ivs_ukb(apob_estbb_u[SNP %chin% ukb_loc_snps[["225"]]$SNP], 225L, r2_max = 0.20, max_k = 10L)
  add_drug_entry("Anchor_Shared_Benefit", "APOB", "EstBB_ApoB (Primary)", 225L,
                 iv_apob_estbb$dt, iv_apob_estbb$R, -1, "-1 SD ApoB via APOB", "Primary lipid exposure")
}
if (!is.null(dec_apob)) {
  add_drug_entry("Anchor_Shared_Benefit_Sens", "APOB", "deCODE_APOB_pQTL (Sens)", 225L,
                 dec_apob[SNP == "rs562338"], matrix(1, 1, 1, dimnames = list("rs562338","rs562338")), -1,
                 "-1 SD plasma ApoB", "Protein sensitivity (FG AAA underpowered)")
}

# C3. IL6R
if (!is.null(dec_il6r)) {
  for (il_cfg in list(
    list("Anchor_Shared_Benefit",      "rs2228145", "Primary functional missense Asp358Ala (+1 SD sIL-6R = IL-6R blockade); Disc CAD coloc H3=0.756"),
    list("Anchor_Shared_Benefit_Sens", "rs4129267", "Intronic proxy in high LD with rs2228145"),
    list("Anchor_Shared_Benefit_Sens", "rs11265621","Top deCODE sIL-6R cis-pQTL sensitivity")
  )) {
    sub_i <- dec_il6r[SNP == il_cfg[[2]]]
    if (nrow(sub_i) == 1L) {
      add_drug_entry(il_cfg[[1]], "IL6R", paste0("deCODE_sIL6R (", il_cfg[[2]], ")"), 112L,
                     sub_i, matrix(1, 1, 1, dimnames = list(il_cfg[[2]], il_cfg[[2]])), +1,
                     "+1 SD sIL-6R (IL-6R blockade mimic)", il_cfg[[3]])
    }
  }
}

# C4. LPA
if (!is.null(lpa_u)) {
  lpa_ivs <- lpa_u[SNP %chin% c("rs10455872", "rs140570886")]
  if (nrow(lpa_ivs) >= 1L) {
    r1084 <- active29[locus == 1084L][1]
    lg    <- ukb_loc_snps[["1084"]][match(lpa_ivs$SNP, SNP)]
    R_lpa <- load_ukb_R_subset(r1084$gz_path, r1084$npz_path, lg$py_idx, lpa_ivs$SNP)
    add_drug_entry("Anchor_Shared_Benefit", "LPA", "Biochemical_Lp_a_GWAS (Primary)", 1084L,
                   lpa_ivs, R_lpa, -1, "-1 SD plasma Lp(a)", "Biochemical GWAS avoids KIV-2/aptamer artifact; 3-cohort HyPrColoc PP>=0.999")
  }
}

# C5. MMP12 & MMP1 (严格单信号共定位工具)
if (!is.null(dec_mmp12)) {
  mmp12_s <- dec_mmp12[SNP == "rs608194"]
  add_drug_entry("AAA_Coloc_Only_NoCADEvidence", "MMP12", "deCODE_MMP12 (Coloc signal rs608194)", 1711L,
                 mmp12_s, matrix(1, 1, 1, dimnames = list("rs608194","rs608194")), -1,
                 "-1 SD plasma MMP-12 (colocalized signal)",
                 "AAA supported by UKB-LD coloc.susie (Disc H4=0.9935); CAD lacks colocalization -> no CAD trade-off claim")
}
if (!is.null(dec_mmp1)) {
  mmp1_s <- dec_mmp1[SNP == "rs1144397"]
  add_drug_entry("AAA_Coloc_Only_NoCADEvidence", "MMP1", "deCODE_MMP1 (Coloc signal rs1144397)", 1711L,
                 mmp1_s, matrix(1, 1, 1, dimnames = list("rs1144397","rs1144397")), -1,
                 "-1 SD plasma MMP-1 (colocalized signal)",
                 "AAA supported by UKB-LD coloc.susie (MVP H4=0.9967); CAD lacks colocalization -> no CAD trade-off claim")
}

drug_dt <- rbindlist(drug_rows, fill = TRUE)
fwrite(drug_dt, file.path(out_dir, "P2_Clean_DrugTarget_Matrix_UKB_LD.tsv"), sep = "\t")
fwrite(data.table(
  Target = "APOC3",
  Archived_Reason = "Excluded from main anchor table: prior lead rs651821 is APOA5 5'-UTR (-3A>G) rather than an APOC3 cis-variant, and APOC3 deCODE pQTL lacks AAA colocalization (Disc H4=0.025, MVP H4=0.043, FG H4=0.633).",
  Status = "Supplementary_Negative_Record"
), file.path(out_dir, "P2_Supplementary_Excluded_APOC3_Record.tsv"), sep = "\t")

message("\n=== Part C Complete! ===")
print(drug_dt[Tier != "Anchor_Shared_Benefit_Sens",
              .(Tier, Target, Exposure_Source, Arm, N_IVs, Mean_F, OR_AAA, CI_lo_AAA, CI_hi_AAA, P_AAA,
                OR_CAD, CI_lo_CAD, CI_hi_CAD, P_CAD)])