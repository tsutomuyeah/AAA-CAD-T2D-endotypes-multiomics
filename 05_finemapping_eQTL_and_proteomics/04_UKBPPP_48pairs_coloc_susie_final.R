#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(susieR)
})

# ==============================================================================
# 1. 配置区（沿用现有路径，运行前无需修改）
# ==============================================================================
CFG <- list(
  CIS_DIR       = "UKB_PPP_pQTL/extracted_cis",
  WINDOW_DIR    = "window",
  FIXED_DIR     = "coloc_susie_results_FIXED",
  OUT_DIR       = "coloc_susie_results_FINAL",
  CHAIN_FILE    = "hg38ToHg19.over.chain",
  AAA_UNIQ_FILE = "AAA_uniq_Cholesky_for_FUMA.txt.gz",
  PYTHON_BIN    = "/Library/Frameworks/Python.framework/Versions/3.15/bin/python3",

  CIS_FLANK_BP      = 500000L,
  MIN_INFO          = 0.6,
  MIN_MAF           = 0.005,
  DROP_PALINDROMIC  = FALSE,
  SUSIE_L_PRIMARY   = 10L,
  SUSIE_L_CALIB     = 15L,      # IL6R & APOE 专项提升至 L = 15
  SUSIE_MAX_ITER    = 400L,
  SUSIE_MIN_CORR    = 0.5,
  COLOC_P1          = 1e-4,
  COLOC_P2          = 1e-4,
  COLOC_P12         = 1e-5,

  # 标准 susieR::kriging_rss 异常 SNP 剔除阈值（与既有 P2 质控保持完全一致）
  KRIGING_LOGLR_THR = 2.0,
  KRIGING_ABSZ_THR  = 2.0,
  CALIB_PROTEINS    = c("IL6R", "APOE")
)

dir.create(CFG$OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(CFG$FIXED_DIR, "rds"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(CFG$OUT_DIR, "rds_calibrated"), showWarnings = FALSE, recursive = TRUE)

LOCUS_MANIFEST <- data.table(
  protein       = c("PCSK9", "SORT1", "IL6R", "APOB", "LPL",
                    "MMP1", "MMP3", "MMP12", "LRP1", "SCARB1", "LDLR", "APOE"),
  chr           = c(1L, 1L, 1L, 2L, 8L, 11L, 11L, 11L, 12L, 12L, 19L, 19L),
  gene_start_19 = c(55505221L, 109852192L, 154377669L, 21224301L, 19759228L,
                    102660651L, 102706532L, 102733465L, 57522276L, 125261402L,
                    11200038L, 45409011L),
  gene_end_19   = c(55530525L, 109940573L, 154441926L, 21266945L, 19824769L,
                    102668891L, 102714534L, 102745711L, 57607134L, 125367214L,
                    11244492L, 45412650L),
  ld_prefix     = c(
    "chr1_54000001_57000001",
    "chr1_108000001_111000001",
    "chr1_153000001_156000001",
    "chr2_20000001_23000001",
    "chr8_18000001_21000001",
    "chr11_102000001_105000001",
    "chr11_102000001_105000001",
    "chr11_102000001_105000001",
    "chr12_56000001_59000001",
    "chr12_124000001_127000001",
    "chr19_9000001_12000001",
    "chr19_44000001_47000001"
  )
)

# ==============================================================================
# 2. 确认修复后的 Python LD 切片脚本存在
# ==============================================================================
PY_SLICER <- file.path(CFG$FIXED_DIR, "slice_npz_ld_fixed.py")
if (!file.exists(PY_SLICER)) {
  writeLines(c(
    "import sys, numpy as np, scipy.sparse as sp",
    "npz_path, idx_path, out_bin = sys.argv[1], sys.argv[2], sys.argv[3]",
    "idx = np.loadtxt(idx_path, dtype=np.int64, ndmin=1)",
    "M = sp.load_npz(npz_path).tocsr()",
    "sub = M[idx, :][:, idx].toarray().astype(np.float64)",
    "both_nz = (np.abs(sub) > 1e-7) & (np.abs(sub.T) > 1e-7)",
    "sym = np.where(both_nz, 0.5 * (sub + sub.T), sub + sub.T)",
    "np.fill_diagonal(sym, 1.0)",
    "sym = np.clip(sym, -1.0, 1.0)",
    "if sym.shape[0] >= 50:",
    "    off_abs = np.abs(sym - np.diag(np.diag(sym)))",
    "    if float(off_abs.max()) <= 0.51:",
    "        raise RuntimeError(f'LD matrix max off-diagonal |r| <= 0.51 in {npz_path}')",
    "np.asfortranarray(sym).tofile(out_bin)"
  ), PY_SLICER)
}

# ==============================================================================
# 3. 通用核心函数
# ==============================================================================
safe_fread_gz <- function(path, ...) {
  if (!file.exists(path)) stop("文件不存在: ", path)
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    fread(cmd = paste("gzip -dc", shQuote(path)), data.table = TRUE, ...)
  } else {
    fread(path, data.table = TRUE, ...)
  }
}

slice_ld_matrix_fixed <- function(npz_path, idx0, snp_names) {
  tmp_idx <- tempfile(fileext = ".txt")
  tmp_bin <- tempfile(fileext = ".bin")
  on.exit(unlink(c(tmp_idx, tmp_bin)), add = TRUE)

  writeLines(as.character(idx0), tmp_idx)
  status <- system2(CFG$PYTHON_BIN, args = c(PY_SLICER, shQuote(npz_path), shQuote(tmp_idx), shQuote(tmp_bin)))
  if (status != 0) stop("Python 切片 .npz 失败: ", npz_path)

  k <- length(idx0)
  mat <- matrix(readBin(tmp_bin, what = "numeric", n = k * k, size = 8L), nrow = k, ncol = k)
  rownames(mat) <- colnames(mat) <- snp_names
  mat
}

read_ld_snps <- function(ld_gz_path) {
  dt <- safe_fread_gz(ld_gz_path)
  setnames(dt, tolower(names(dt)))
  col_map <- c(snp = "rsid", variant = "rsid", chr = "chromosome",
               pos = "position", bp = "position", a1 = "allele1", a2 = "allele2")
  for (old in names(col_map)) {
    if (old %in% names(dt) && !(col_map[[old]] %in% names(dt))) {
      setnames(dt, old, col_map[[old]])
    }
  }
  dt[, `:=`(
    ld_idx     = seq_len(.N) - 1L,
    ld_snp     = as.character(rsid),
    chromosome = as.integer(gsub("^chr", "", as.character(chromosome), ignore.case = TRUE)),
    position   = as.integer(position),
    allele1    = toupper(as.character(allele1)),
    allele2    = toupper(as.character(allele2))
  )]
  dt[, .(ld_idx, ld_snp, chromosome, position, allele1, allele2)]
}

align_to_ld <- function(ea, nea, beta, ld_a1, ld_a2, drop_palindromic = FALSE) {
  is_pal <- (ea == "A" & nea == "T") | (ea == "T" & nea == "A") |
            (ea == "C" & nea == "G") | (ea == "G" & nea == "C")
  sign_vec <- rep(NA_real_, length(ea))
  sign_vec[ea == ld_a2 & nea == ld_a1] <-  1.0
  sign_vec[ea == ld_a1 & nea == ld_a2] <- -1.0
  if (drop_palindromic) sign_vec[is_pal] <- NA_real_
  beta * sign_vec
}

safe_runsusie <- function(D, label, L = 10L, max_iter = 400L, min_abs_corr = 0.5,
                          est_res_var = FALSE) {
  tryCatch({
    runsusie(
      D,
      L = L,
      max_iter = max_iter,
      coverage = 0.95,
      min_abs_corr = min_abs_corr,
      estimate_residual_variance = est_res_var,
      repeat_until_convergence = TRUE
    )
  }, error = function(e) {
    message("  [WARN] ", label, " (L=", L, ", est_var=", est_res_var, ") 报错: ",
            conditionMessage(e), " -> 降级 refine=TRUE 重试")
    tryCatch({
      runsusie(D, L = min(L, 10L), max_iter = 500L, coverage = 0.95,
               min_abs_corr = min_abs_corr, refine = TRUE,
               estimate_residual_variance = est_res_var)
    }, error = function(e2) {
      message("  [FAIL] ", label, " 失败: ", conditionMessage(e2))
      NULL
    })
  })
}

# 统一打包 coloc.susie 汇总行与配对表
pack_coloc_outputs <- function(gwas_name, prot, chr_i, m, se_gwas, R_sub,
                               S1, S2, res_abf, res_susie, s_gwas, s_pqtl,
                               setting_label = "Primary_L10",
                               n_krig_g = 0L, n_krig_p = 0L) {
  n_ov <- nrow(m)
  off_mat <- R_sub; diag(off_mat) <- 0
  max_ld_r <- max(abs(off_mat))

  abf_pp4 <- unname(res_abf$summary["PP.H4.abf"])
  abf_pp3 <- unname(res_abf$summary["PP.H3.abf"])
  n_cs1   <- if (!is.null(S1) && !is.null(S1$sets$cs)) length(S1$sets$cs) else 0L
  n_cs2   <- if (!is.null(S2) && !is.null(S2$sets$cs)) length(S2$sets$cs) else 0L

  status_str <- if (n_cs1 > 0 && n_cs2 > 0) "BOTH_CS" else
                if (n_cs1 > 0) "GWAS_ONLY_CS" else
                if (n_cs2 > 0) "PQTL_ONLY_CS" else "NO_CS"

  pairs_dt <- NULL
  if (!is.null(res_susie) && !is.null(res_susie$summary) && nrow(res_susie$summary) > 0L) {
    st <- copy(as.data.table(res_susie$summary))
    idx_h1  <- match(st$hit1, m$snp)
    idx_h2  <- match(st$hit2, m$snp)
    pos_cs1 <- match(st$idx1, S1$sets$cs_index)
    pos_cs2 <- match(st$idx2, S2$sets$cs_index)

    st[, `:=`(
      gwas              = gwas_name,
      protein           = prot,
      chr               = chr_i,
      analysis_setting  = setting_label,
      n_snps            = n_ov,
      n_kriging_rm_gwas = n_krig_g,
      n_kriging_rm_pqtl = n_krig_p,
      max_ld_r          = round(max_ld_r, 4),
      n_cs_gwas         = n_cs1,
      n_cs_pqtl         = n_cs2,
      cs1_size          = lengths(S1$sets$cs)[pos_cs1],
      cs1_min_abs_corr  = round(S1$sets$purity$min.abs.corr[pos_cs1], 4),
      cs2_size          = lengths(S2$sets$cs)[pos_cs2],
      cs2_min_abs_corr  = round(S2$sets$purity$min.abs.corr[pos_cs2], 4),
      pip_gwas_at_hit1  = round(S1$pip[idx_h1], 5),
      pip_pqtl_at_hit2  = round(S2$pip[idx_h2], 5),
      s_rss_gwas        = round(s_gwas, 4),
      s_rss_pqtl        = round(s_pqtl, 4),
      abf_PP.H3         = round(abf_pp3, 4),
      abf_PP.H4         = round(abf_pp4, 4),
      beta_gwas_at_hit1 = m$g_beta_aln[idx_h1],
      p_gwas_at_hit1    = 2 * pnorm(-abs(m$g_beta_aln[idx_h1] / se_gwas[idx_h1])),
      beta_pqtl_at_hit1 = m$p_beta_aln[idx_h1],
      direction_at_hit1 = ifelse(sign(m$g_beta_aln[idx_h1]) == sign(m$p_beta_aln[idx_h1]),
                                 "Concordant (+/+ or -/-)", "Antagonistic (+/-)")
    )]
    pairs_dt <- st
    best <- st[which.max(PP.H4.abf)]

    sum_dt <- data.table(
      gwas = gwas_name, protein = prot, chr = chr_i, analysis_setting = setting_label,
      n_snps = n_ov, n_kriging_rm_gwas = n_krig_g, n_kriging_rm_pqtl = n_krig_p,
      max_ld_r = round(max_ld_r, 4), status = status_str,
      n_cs_gwas = n_cs1, n_cs_pqtl = n_cs2,
      s_rss_gwas = round(s_gwas, 4), s_rss_pqtl = round(s_pqtl, 4),
      abf_PP.H3 = round(abf_pp3, 4), abf_PP.H4 = round(abf_pp4, 4),
      best_idx1 = best$idx1, best_idx2 = best$idx2,
      best_hit1 = best$hit1, best_hit2 = best$hit2,
      cs1_size = best$cs1_size, cs1_min_abs_corr = best$cs1_min_abs_corr,
      cs2_size = best$cs2_size, cs2_min_abs_corr = best$cs2_min_abs_corr,
      best_susie_PP.H3 = round(best$PP.H3.abf, 4),
      best_susie_PP.H4 = round(best$PP.H4.abf, 4),
      beta_gwas_at_best = round(best$beta_gwas_at_hit1, 5),
      p_gwas_at_best    = best$p_gwas_at_hit1,
      beta_pqtl_at_best = round(best$beta_pqtl_at_hit1, 5),
      direction_at_hit1 = best$direction_at_hit1
    )
  } else {
    sum_dt <- data.table(
      gwas = gwas_name, protein = prot, chr = chr_i, analysis_setting = setting_label,
      n_snps = n_ov, n_kriging_rm_gwas = n_krig_g, n_kriging_rm_pqtl = n_krig_p,
      max_ld_r = round(max_ld_r, 4), status = status_str,
      n_cs_gwas = n_cs1, n_cs_pqtl = n_cs2,
      s_rss_gwas = round(s_gwas, 4), s_rss_pqtl = round(s_pqtl, 4),
      abf_PP.H3 = round(abf_pp3, 4), abf_PP.H4 = round(abf_pp4, 4),
      best_idx1 = NA_integer_, best_idx2 = NA_integer_,
      best_hit1 = NA_character_, best_hit2 = NA_character_,
      cs1_size = NA_integer_, cs1_min_abs_corr = NA_real_,
      cs2_size = NA_integer_, cs2_min_abs_corr = NA_real_,
      best_susie_PP.H3 = NA_real_, best_susie_PP.H4 = NA_real_,
      beta_gwas_at_best = NA_real_, p_gwas_at_best = NA_real_,
      beta_pqtl_at_best = NA_real_, direction_at_hit1 = NA_character_
    )
  }
  list(summary = sum_dt, pairs = pairs_dt)
}

# ==============================================================================
# PART A: 补跑缺失的 AAA_uniq_Cholesky（12 个蛋白，使用修复后的真实 LD）
# ==============================================================================
message("\n======================================================================")
message("PART A: 补齐 AAA_uniq_Cholesky (12 蛋白, 真实修复 LD)")
message("======================================================================")

if (!requireNamespace("rtracklayer", quietly = TRUE) ||
    !requireNamespace("GenomicRanges", quietly = TRUE)) {
  stop("需要 Bioconductor 包: rtracklayer, GenomicRanges")
}
CHAIN_OBJ <- rtracklayer::import.chain(CFG$CHAIN_FILE)

load_pqtl_hg19 <- function(pqtl_path) {
  pq <- safe_fread_gz(pqtl_path)
  pq <- pq[
    !is.na(BETA) & !is.na(SE) & SE > 0 &
    (is.na(INFO) | INFO >= CFG$MIN_INFO) &
    A1FREQ >= CFG$MIN_MAF & A1FREQ <= (1 - CFG$MIN_MAF)
  ]
  pq[, `:=`(
    CHROM   = as.integer(gsub("^chr", "", as.character(CHROM), ignore.case = TRUE)),
    GENPOS  = as.integer(GENPOS),
    ALLELE0 = toupper(as.character(ALLELE0)),
    ALLELE1 = toupper(as.character(ALLELE1)),
    MAF     = pmin(A1FREQ, 1 - A1FREQ)
  )]
  pq <- pq[nchar(ALLELE0) == 1L & nchar(ALLELE1) == 1L]
  gr <- GenomicRanges::GRanges(
    seqnames = paste0("chr", pq$CHROM),
    ranges   = IRanges::IRanges(start = pq$GENPOS, end = pq$GENPOS)
  )
  lifted    <- rtracklayer::liftOver(gr, CHAIN_OBJ)
  keep_one  <- which(S4Vectors::elementNROWS(lifted) == 1L)
  lifted_un <- unlist(lifted[keep_one])
  pq        <- pq[keep_one]
  same_chr  <- as.character(GenomicRanges::seqnames(lifted_un)) == paste0("chr", pq$CHROM)
  pq        <- pq[same_chr]
  pq[, POS19 := as.integer(GenomicRanges::start(lifted_un)[same_chr])]
  setorder(pq, POS19, ALLELE0, ALLELE1, SE)
  pq <- unique(pq, by = c("POS19", "ALLELE0", "ALLELE1"))
  pq[, .(POS19, ALLELE0, ALLELE1, A1FREQ, MAF, N, BETA, SE)]
}

gwas_raw <- safe_fread_gz(CFG$AAA_UNIQ_FILE)
aaa_gwas <- data.table(
  g_snp = as.character(gwas_raw[["SNP"]]),
  g_chr = as.integer(gsub("^chr", "", as.character(gwas_raw[["CHR"]]), ignore.case = TRUE)),
  g_pos = as.integer(gwas_raw[["BP"]]),
  g_ea  = toupper(as.character(gwas_raw[["A1"]])),
  g_nea = toupper(as.character(gwas_raw[["A2"]])),
  g_z   = as.numeric(gwas_raw[["Z"]]),
  g_n   = as.numeric(gwas_raw[["N"]])
)
rm(gwas_raw); gc()
aaa_gwas <- aaa_gwas[!is.na(g_chr) & !is.na(g_pos) & !is.na(g_z) &
                     nchar(g_ea) == 1L & nchar(g_nea) == 1L]
setkey(aaa_gwas, g_chr, g_pos)

cis_files <- list.files(CFG$CIS_DIR, pattern = "\\.gz$", full.names = TRUE)
aaa_sum_list   <- list()
aaa_pairs_list <- list()

for (i in seq_len(nrow(LOCUS_MANIFEST))) {
  row       <- LOCUS_MANIFEST[i]
  prot      <- row$protein
  chr_i     <- row$chr
  win_start <- max(1L, row$gene_start_19 - CFG$CIS_FLANK_BP)
  win_end   <- row$gene_end_19 + CFG$CIS_FLANK_BP

  pf <- cis_files[grepl(paste0("^", prot, "_chr", chr_i, "_"), basename(cis_files))]
  ld_gz  <- file.path(CFG$WINDOW_DIR, paste0(row$ld_prefix, ".gz"))
  ld_npz <- file.path(CFG$WINDOW_DIR, paste0(row$ld_prefix, ".npz"))

  ld_dt <- read_ld_snps(ld_gz)
  ld_dt <- ld_dt[chromosome == chr_i & position >= win_start & position <= win_end &
                 nchar(allele1) == 1L & nchar(allele2) == 1L]
  ld_dt <- ld_dt[!duplicated(position) & !duplicated(ld_snp)]

  pq_dt <- load_pqtl_hg19(pf[1])
  pq_dt <- pq_dt[POS19 >= win_start & POS19 <= win_end]

  gw_sub <- aaa_gwas[g_chr == chr_i & g_pos >= win_start & g_pos <= win_end]
  gw_sub[, abs_z := abs(g_z)]
  setorder(gw_sub, g_pos, -abs_z)
  gw_sub <- unique(gw_sub, by = "g_pos")

  m <- merge(ld_dt, gw_sub, by.x = "position", by.y = "g_pos", all = FALSE)
  m <- merge(m, pq_dt, by.x = "position", by.y = "POS19", all = FALSE)

  m[, p_beta_aln := align_to_ld(ALLELE1, ALLELE0, BETA, allele1, allele2, CFG$DROP_PALINDROMIC)]
  m[, g_z_aln    := align_to_ld(g_ea, g_nea, g_z, allele1, allele2, CFG$DROP_PALINDROMIC)]
  m[, g_se_use   := 1 / sqrt(2 * MAF * (1 - MAF) * (g_n + g_z_aln^2))]
  m[, g_beta_aln := g_z_aln * g_se_use]
  m <- m[!is.na(g_beta_aln) & !is.na(g_se_use) & g_se_use > 0 & !is.na(p_beta_aln)]
  setorder(m, position)
  m <- unique(m, by = "ld_snp")
  setnames(m, "ld_snp", "snp")

  R_sub   <- slice_ld_matrix_fixed(ld_npz, m$ld_idx, m$snp)
  N_gwas  <- round(median(m$g_n, na.rm = TRUE))
  N_pqtl  <- round(median(m$N, na.rm = TRUE))
  maf_vec <- ifelse(!is.na(m$MAF) & m$MAF > 0 & m$MAF < 0.5, m$MAF, 0.05)

  D1 <- list(beta = m$g_beta_aln, varbeta = m$g_se_use^2, snp = m$snp, position = m$position,
             type = "quant", sdY = 1, N = N_gwas, MAF = maf_vec, LD = R_sub)
  D2 <- list(beta = m$p_beta_aln, varbeta = m$SE^2, snp = m$snp, position = m$position,
             type = "quant", sdY = 1, N = N_pqtl, MAF = maf_vec, LD = R_sub)

  s_gwas <- tryCatch(estimate_s_rss(D1$beta / sqrt(D1$varbeta), R_sub, n = N_gwas), error = function(e) NA_real_)
  s_pqtl <- tryCatch(estimate_s_rss(D2$beta / sqrt(D2$varbeta), R_sub, n = N_pqtl), error = function(e) NA_real_)

  res_abf <- coloc.abf(D1[names(D1) != "LD"], D2[names(D2) != "LD"],
                       p1 = CFG$COLOC_P1, p2 = CFG$COLOC_P2, p12 = CFG$COLOC_P12)
  S1 <- safe_runsusie(D1, paste0("AAA_uniq_Cholesky_", prot, "_GWAS"), L = CFG$SUSIE_L_PRIMARY)
  S2 <- safe_runsusie(D2, paste0("AAA_uniq_Cholesky_", prot, "_pQTL"), L = CFG$SUSIE_L_PRIMARY)

  res_susie <- NULL
  if (!is.null(S1) && !is.null(S2) && length(S1$sets$cs) > 0L && length(S2$sets$cs) > 0L) {
    res_susie <- tryCatch(
      coloc.susie(S1, S2, p1 = CFG$COLOC_P1, p2 = CFG$COLOC_P2, p12 = CFG$COLOC_P12),
      error = function(e) NULL
    )
  }

  saveRDS(
    list(meta = row, gwas = "AAA_uniq_Cholesky", merged = m, S1 = S1, S2 = S2,
         res_abf = res_abf, res_susie = res_susie, s_gwas = s_gwas, s_pqtl = s_pqtl),
    file.path(CFG$FIXED_DIR, "rds", sprintf("AAA_uniq_Cholesky_%s_coloc_susie_FIXED.rds", prot))
  )

  pk <- pack_coloc_outputs("AAA_uniq_Cholesky", prot, chr_i, m, m$g_se_use, R_sub,
                           S1, S2, res_abf, res_susie, s_gwas, s_pqtl, "Primary_L10")
  aaa_sum_list[[length(aaa_sum_list) + 1L]] <- pk$summary
  if (!is.null(pk$pairs)) aaa_pairs_list[[length(aaa_pairs_list) + 1L]] <- pk$pairs

  message(sprintf("[AAA_uniq_Cholesky | %-6s] n=%d | CS=(%d,%d) | s_rss=(%.4f,%.4f) | ABF_H4=%.3f | SuSiE_H4=%s",
                  prot, nrow(m), pk$summary$n_cs_gwas, pk$summary$n_cs_pqtl, s_gwas, s_pqtl,
                  pk$summary$abf_PP.H4,
                  ifelse(is.na(pk$summary$best_susie_PP.H4), "NA", sprintf("%.4f", pk$summary$best_susie_PP.H4))))
}

# ==============================================================================
# 极速修复版 PART B + PART C（无需重跑 PART A，总计约 30-60 秒）
# ==============================================================================

# 1. 重写防卡死 runsusie：严格禁止自动暴涨到 40000/50000 轮与耗时 refine
fast_runsusie <- function(D, label, L = 10L, max_iter = 300L, min_abs_corr = 0.5) {
  tryCatch({
    runsusie(
      D,
      L = L,
      max_iter = max_iter,
      coverage = 0.95,
      min_abs_corr = min_abs_corr,
      refine = FALSE,
      repeat_until_convergence = FALSE
    )
  }, error = function(e) {
    message("  [WARN] ", label, " 报错: ", conditionMessage(e), " -> 启用微小正则化重试")
    # 若原矩阵非半正定或先验方差溢出，采用 2% 对角收缩兜底
    D_fb <- D
    k <- nrow(D$LD)
    R_fb <- 0.98 * D$LD + 0.02 * diag(k)
    dimnames(R_fb) <- dimnames(D$LD)
    D_fb$LD <- R_fb
    tryCatch(
      runsusie(D_fb, L = min(L, 10L), max_iter = max_iter, coverage = 0.95,
               min_abs_corr = min_abs_corr, refine = FALSE, repeat_until_convergence = FALSE),
      error = function(e2) {
        message("  [FAIL] ", label, " 兜底仍失败: ", conditionMessage(e2))
        NULL
      }
    )
  })
}

# 2. 对症校准 PART B：IL6R 用 Zou et al. s-正则化 + L=5；APOE 用 L=15
message("\n======================================================================")
message("PART B (极速修复版): IL6R (s-reg + L=5) & APOE (L=15) 校准")
message("======================================================================")

ALL_4_GWAS      <- c("AAA_raw", "CAD_raw", "AAA_uniq_Cholesky", "CAD_uniq_Cholesky")
kriging_logs    <- list()
calib_comp_rows <- list()
calib_sum_map   <- list()
calib_pairs_map <- list()

for (prot in CFG$CALIB_PROTEINS) {
  for (gwas_name in ALL_4_GWAS) {
    rds_path <- file.path(CFG$FIXED_DIR, "rds", sprintf("%s_%s_coloc_susie_FIXED.rds", gwas_name, prot))
    if (!file.exists(rds_path)) {
      message("[SKIP] 未找到 RDS: ", rds_path)
      next
    }
    rds     <- readRDS(rds_path)
    row     <- rds$meta
    m       <- copy(rds$merged)
    chr_i   <- row$chr
    is_raw  <- grepl("_raw$", gwas_name, ignore.case = TRUE)
    se_gwas <- if ("g_se_use" %in% names(m)) m$g_se_use else m$g_se
    N_gwas  <- round(median(m$g_n, na.rm = TRUE))
    N_pqtl  <- round(median(m$N, na.rm = TRUE))
    
    ld_npz <- file.path(CFG$WINDOW_DIR, paste0(row$ld_prefix, ".npz"))
    R_full <- slice_ld_matrix_fixed(ld_npz, m$ld_idx, m$snp)
    
    z_g <- m$g_beta_aln / se_gwas
    z_p <- m$p_beta_aln / m$SE
    
    message(sprintf("\n[%s | %s] n=%d, s_orig=(%.4f, %.4f)",
                    gwas_name, prot, nrow(m), rds$s_gwas, rds$s_pqtl))
    
    # 1) 双侧 Kriging 诊断
    kg <- run_kriging_qc(z_g, R_full, N_gwas, m$snp, gwas_name, prot, "GWAS")
    kp <- run_kriging_qc(z_p, R_full, N_pqtl, m$snp, gwas_name, prot, "pQTL")
    if (!is.null(kg$log_dt)) kriging_logs[[length(kriging_logs) + 1L]] <- kg$log_dt
    if (!is.null(kp$log_dt)) kriging_logs[[length(kriging_logs) + 1L]] <- kp$log_dt
    
    rm_union <- sort(unique(c(kg$rm_idx, kp$rm_idx)))
    keep_idx <- setdiff(seq_len(nrow(m)), rm_union)
    message(sprintf("  Kriging 剔除: GWAS=%d, pQTL=%d (保留 %d SNPs)",
                    length(kg$rm_idx), length(kp$rm_idx), length(keep_idx)))
    
    m_c    <- m[keep_idx]
    se_g_c <- se_gwas[keep_idx]
    R_c    <- R_full[keep_idx, keep_idx, drop = FALSE]
    maf_c  <- ifelse(!is.na(m_c$MAF) & m_c$MAF > 0 & m_c$MAF < 0.5, m_c$MAF, 0.05)
    
    s_g_c <- tryCatch(estimate_s_rss(m_c$g_beta_aln / se_g_c, R_c, n = N_gwas), error = function(e) NA_real_)
    s_p_c <- tryCatch(estimate_s_rss(m_c$p_beta_aln / m_c$SE, R_c, n = N_pqtl), error = function(e) NA_real_)
    
    # 2) 按蛋白对症配置 L 与 s-正则化 LD 矩阵
    # - IL6R: pQTL 存在 |Z|=141 亚队列微差 (s≈0.15)，用 Zou et al. 2022 公式 R_reg=(1-s)R + sI 且 L=5
    # - APOE: LD 很干净 (s≈0.03)，提升至 L=15 释放 rs7412；若负特征值导致报错则自动微小正则化
    k_c <- nrow(R_c)
    if (prot == "IL6R") {
      L_gwas <- 5L
      L_pqtl <- 5L
      s_reg_p <- if (is.finite(s_p_c) && s_p_c > 0.05) min(s_p_c, 0.25) else 0.0
      R_gwas  <- R_c
      R_pqtl  <- if (s_reg_p > 0) (1 - s_reg_p) * R_c + s_reg_p * diag(k_c) else R_c
      dimnames(R_pqtl) <- dimnames(R_c)
      setting_used <- sprintf("Calibrated_sReg%.2f_L5", s_reg_p)
    } else {
      L_gwas <- 15L
      L_pqtl <- 15L
      R_gwas <- R_c
      R_pqtl <- R_c
      setting_used <- "Calibrated_Kriging_L15"
    }
    
    D1_c <- list(
      beta = m_c$g_beta_aln, varbeta = se_g_c^2, snp = m_c$snp, position = m_c$position,
      type = if (is_raw) "cc" else "quant", N = N_gwas, MAF = maf_c, LD = R_gwas
    )
    if (is_raw) {
      s_use <- if (grepl("^AAA", gwas_name)) 39221 / (39221 + 1086107) else 181522 / (181522 + 984168)
      if ("g_cases" %in% names(m_c) && !all(is.na(m_c$g_cases)) && !all(is.na(m_c$g_n))) {
        s_loc <- median(m_c$g_cases / m_c$g_n, na.rm = TRUE)
        if (is.finite(s_loc) && s_loc > 0.001 && s_loc < 0.999) s_use <- s_loc
      }
      D1_c$s <- s_use
    } else {
      D1_c$sdY <- 1
    }
    
    D2_c <- list(
      beta = m_c$p_beta_aln, varbeta = m_c$SE^2, snp = m_c$snp, position = m_c$position,
      type = "quant", sdY = 1, N = N_pqtl, MAF = maf_c, LD = R_pqtl
    )
    
    res_abf_c <- coloc.abf(D1_c[names(D1_c) != "LD"], D2_c[names(D2_c) != "LD"],
                           p1 = CFG$COLOC_P1, p2 = CFG$COLOC_P2, p12 = CFG$COLOC_P12)
    
    S1_c <- fast_runsusie(D1_c, paste0(gwas_name, "_", prot, "_GWAS"), L = L_gwas, max_iter = 300L)
    S2_c <- fast_runsusie(D2_c, paste0(gwas_name, "_", prot, "_pQTL"), L = L_pqtl, max_iter = 300L)
    
    res_susie_c <- NULL
    if (!is.null(S1_c) && !is.null(S2_c) && length(S1_c$sets$cs) > 0L && length(S2_c$sets$cs) > 0L) {
      res_susie_c <- tryCatch(
        coloc.susie(S1_c, S2_c, p1 = CFG$COLOC_P1, p2 = CFG$COLOC_P2, p12 = CFG$COLOC_P12),
        error = function(e) NULL
      )
    }
    
    pk_c <- pack_coloc_outputs(gwas_name, prot, chr_i, m_c, se_g_c, R_c,
                               S1_c, S2_c, res_abf_c, res_susie_c, s_g_c, s_p_c,
                               setting_label = setting_used,
                               n_krig_g = length(kg$rm_idx), n_krig_p = length(kp$rm_idx))
    
    saveRDS(
      list(meta = row, gwas = gwas_name, merged = m_c, S1 = S1_c, S2 = S2_c,
           res_abf = res_abf_c, res_susie = res_susie_c,
           s_gwas = s_g_c, s_pqtl = s_p_c, setting = setting_used),
      file.path(CFG$OUT_DIR, "rds_calibrated", sprintf("%s_%s_CALIBRATED.rds", gwas_name, prot))
    )
    
    key_id <- paste0(gwas_name, "__", prot)
    calib_sum_map[[key_id]]   <- pk_c$summary
    calib_pairs_map[[key_id]] <- pk_c$pairs
    
    h4_orig <- if (!is.null(rds$res_susie) && !is.null(rds$res_susie$summary) && nrow(rds$res_susie$summary) > 0L) {
      max(rds$res_susie$summary$PP.H4.abf)
    } else NA_real_
    
    calib_comp_rows[[length(calib_comp_rows) + 1L]] <- data.table(
      gwas             = gwas_name,
      protein          = prot,
      n_orig           = nrow(m),
      n_krig_rm_gwas   = length(kg$rm_idx),
      n_krig_rm_pqtl   = length(kp$rm_idx),
      s_gwas_before    = round(rds$s_gwas, 4),
      s_gwas_after     = round(s_g_c, 4),
      s_pqtl_before    = round(rds$s_pqtl, 4),
      s_pqtl_after     = round(s_p_c, 4),
      n_cs_gwas_after  = pk_c$summary$n_cs_gwas,
      n_cs_pqtl_before = if (!is.null(rds$S2) && !is.null(rds$S2$sets$cs)) length(rds$S2$sets$cs) else 0L,
      n_cs_pqtl_after  = pk_c$summary$n_cs_pqtl,
      max_H4_L10_orig  = round(h4_orig, 4),
      final_setting    = setting_used,
      final_best_hit1  = pk_c$summary$best_hit1,
      final_best_hit2  = pk_c$summary$best_hit2,
      final_best_H4    = pk_c$summary$best_susie_PP.H4
    )
    
    message(sprintf("  -> [%s] CS=(%d,%d) | conv=(%s,%s) | Best_H4=%s (%s vs %s)",
                    setting_used, pk_c$summary$n_cs_gwas, pk_c$summary$n_cs_pqtl,
                    ifelse(is.null(S1_c), "NULL", S1_c$converged),
                    ifelse(is.null(S2_c), "NULL", S2_c$converged),
                    ifelse(is.na(pk_c$summary$best_susie_PP.H4), "NA", sprintf("%.4f", pk_c$summary$best_susie_PP.H4)),
                    pk_c$summary$best_hit1, pk_c$summary$best_hit2))
  }
}

# ==============================================================================
# PART C: 合并完整 48 行出版级终表（自动兼容 PART A 内存或硬盘 RDS）
# ==============================================================================
message("\n======================================================================")
message("PART C: 合并完整 48 行出版级终表与 12 蛋白宽矩阵")
message("======================================================================")

# 若内存中没有 aaa_sum_list，自动从 PART A 已保存的 12 个 RDS 恢复
if (!exists("aaa_sum_list") || length(aaa_sum_list) < 12L) {
  message("从硬盘恢复 PART A (AAA_uniq_Cholesky) 的 12 个 RDS ...")
  aaa_sum_list   <- list()
  aaa_pairs_list <- list()
  for (prot in LOCUS_MANIFEST$protein) {
    rf <- file.path(CFG$FIXED_DIR, "rds", sprintf("AAA_uniq_Cholesky_%s_coloc_susie_FIXED.rds", prot))
    if (!file.exists(rf)) next
    rds <- readRDS(rf)
    ld_npz <- file.path(CFG$WINDOW_DIR, paste0(rds$meta$ld_prefix, ".npz"))
    R_tmp  <- slice_ld_matrix_fixed(ld_npz, rds$merged$ld_idx, rds$merged$snp)
    pk <- pack_coloc_outputs("AAA_uniq_Cholesky", prot, rds$meta$chr, rds$merged,
                             rds$merged$g_se_use, R_tmp, rds$S1, rds$S2,
                             rds$res_abf, rds$res_susie, rds$s_gwas, rds$s_pqtl, "Primary_L10")
    aaa_sum_list[[length(aaa_sum_list) + 1L]] <- pk$summary
    if (!is.null(pk$pairs)) aaa_pairs_list[[length(aaa_pairs_list) + 1L]] <- pk$pairs
  }
}

prev_sum   <- fread(file.path(CFG$FIXED_DIR, "FIXED_4GWAS_coloc_susie_summary.tsv"))
prev_pairs <- fread(file.path(CFG$FIXED_DIR, "FIXED_4GWAS_coloc_susie_all_cs_pairs.tsv"))
prev_sum[, `:=`(analysis_setting = "Primary_L10", n_kriging_rm_gwas = 0L, n_kriging_rm_pqtl = 0L)]
prev_pairs[, `:=`(analysis_setting = "Primary_L10", n_kriging_rm_gwas = 0L, n_kriging_rm_pqtl = 0L)]

aaa_sum_dt   <- rbindlist(aaa_sum_list, fill = TRUE)
aaa_pairs_dt <- rbindlist(aaa_pairs_list, fill = TRUE)

full_sum   <- rbindlist(list(prev_sum[gwas != "AAA_uniq_Cholesky"], aaa_sum_dt), use.names = TRUE, fill = TRUE)
full_pairs <- rbindlist(list(prev_pairs[gwas != "AAA_uniq_Cholesky"], aaa_pairs_dt), use.names = TRUE, fill = TRUE)

calib_sum_dt   <- rbindlist(calib_sum_map, use.names = TRUE, fill = TRUE)
calib_pairs_dt <- rbindlist(calib_pairs_map[!vapply(calib_pairs_map, is.null, logical(1))], use.names = TRUE, fill = TRUE)

full_sum   <- rbindlist(list(full_sum[!(protein %in% CFG$CALIB_PROTEINS)], calib_sum_dt), use.names = TRUE, fill = TRUE)
full_pairs <- rbindlist(list(full_pairs[!(protein %in% CFG$CALIB_PROTEINS)], calib_pairs_dt), use.names = TRUE, fill = TRUE)

gwas_order <- c("AAA_raw", "CAD_raw", "AAA_uniq_Cholesky", "CAD_uniq_Cholesky")
prot_order <- c("PCSK9", "SORT1", "IL6R", "APOB", "LPL",
                "MMP1", "MMP3", "MMP12", "LRP1", "SCARB1", "LDLR", "APOE")

full_sum[, gwas_ord := match(gwas, gwas_order)]
full_sum[, prot_ord := match(protein, prot_order)]
setorder(full_sum, prot_ord, gwas_ord)
full_sum[, c("gwas_ord", "prot_ord") := NULL]

full_sum[, colocalization_call := fcase(
  !is.na(best_susie_PP.H4) & best_susie_PP.H4 >= 0.80, "Strong_SuSiE_Coloc (PP.H4>=0.80)",
  !is.na(best_susie_PP.H4) & best_susie_PP.H4 >= 0.50, "Moderate_SuSiE_Coloc (0.50-0.80)",
  abf_PP.H4 >= 0.80,                                   "ABF_Only_Coloc (PP.H4>=0.80)",
  status == "BOTH_CS" & !is.na(best_susie_PP.H3) & best_susie_PP.H3 >= 0.80, "Distinct_Signals_H3 (PP.H3>=0.80)",
  status == "GWAS_ONLY_CS",                            "No_pQTL_CS",
  status == "PQTL_ONLY_CS",                            "No_GWAS_CS",
  default = "No_CS"
)]

if (nrow(full_pairs) > 0L) {
  h4_multi <- full_pairs[PP.H4.abf >= 0.80, .(
    n_coloc_pairs_H4ge08 = .N,
    all_H4ge08_hits = paste(
      sprintf("%s/%s(CS%d×%d,H4=%.3f,%s)", hit1, hit2, idx1, idx2, PP.H4.abf,
              ifelse(grepl("Concordant", direction_at_hit1), "Conc", "Antag")),
      collapse = "; "
    )
  ), by = .(gwas, protein)]
  full_sum <- merge(full_sum, h4_multi, by = c("gwas", "protein"), all.x = TRUE, sort = FALSE)
  full_sum[is.na(n_coloc_pairs_H4ge08), n_coloc_pairs_H4ge08 := 0L]
}

front_cols <- intersect(c(
  "protein", "chr", "gwas", "analysis_setting", "n_snps",
  "n_kriging_rm_gwas", "n_kriging_rm_pqtl", "s_rss_gwas", "s_rss_pqtl",
  "status", "n_cs_gwas", "n_cs_pqtl", "abf_PP.H3", "abf_PP.H4",
  "n_coloc_pairs_H4ge08", "best_idx1", "best_idx2", "best_hit1", "best_hit2",
  "cs1_size", "cs1_min_abs_corr", "cs2_size", "cs2_min_abs_corr",
  "best_susie_PP.H3", "best_susie_PP.H4",
  "beta_gwas_at_best", "p_gwas_at_best", "beta_pqtl_at_best", "direction_at_hit1",
  "colocalization_call", "all_H4ge08_hits"
), names(full_sum))
setcolorder(full_sum, front_cols)

full_sum[, cell_label := fifelse(
  !is.na(best_susie_PP.H4) & best_susie_PP.H4 >= 0.80,
  sprintf("H4=%.3f (%s, %s, n=%d)", best_susie_PP.H4, best_hit1,
          ifelse(grepl("Concordant", direction_at_hit1), "Conc", "Antag"), n_coloc_pairs_H4ge08),
  fifelse(
    !is.na(best_susie_PP.H4),
    sprintf("H4=%.3f / H3=%.3f (%s)", best_susie_PP.H4, best_susie_PP.H3, best_hit1),
    sprintf("%s (ABF_H4=%.3f)", status, abf_PP.H4)
  )
)]
wide_dt <- dcast(full_sum, protein + chr ~ gwas, value.var = "cell_label")
wide_dt[, prot_ord := match(protein, prot_order)]
setorder(wide_dt, prot_ord)
wide_dt[, prot_ord := NULL]
setcolorder(wide_dt, c("protein", "chr", intersect(gwas_order, names(wide_dt))))
full_sum[, cell_label := NULL]

fwrite(full_sum,   file.path(CFG$OUT_DIR, "FINAL_48_Publication_Summary.tsv"), sep = "\t")
fwrite(wide_dt,    file.path(CFG$OUT_DIR, "FINAL_12Proteins_Wide_4GWAS_Matrix.tsv"), sep = "\t")
fwrite(full_pairs, file.path(CFG$OUT_DIR, "FINAL_48_All_CS_Pairs.tsv"), sep = "\t")

comp_dt <- rbindlist(calib_comp_rows, fill = TRUE)
fwrite(comp_dt, file.path(CFG$OUT_DIR, "FINAL_Kriging_IL6R_APOE_Comparison.tsv"), sep = "\t")

krig_dt <- if (length(kriging_logs) > 0L) rbindlist(kriging_logs, fill = TRUE) else data.table(
  gwas=character(), protein=character(), trait=character(), SNP=character(),
  Z_obs=numeric(), Z_pred=numeric(), z_std_diff=numeric(), logLR=numeric(), is_lead_SNP=logical()
)
fwrite(krig_dt, file.path(CFG$OUT_DIR, "FINAL_Kriging_Removed_SNPs.tsv"), sep = "\t")

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  sheets <- list(
    "Wide_12Proteins_4GWAS" = wide_dt,
    "Full_48_Summary"       = full_sum,
    "All_CS_Pairs_H4ge05"   = full_pairs[PP.H4.abf >= 0.50],
    "All_CS_Pairs_Complete" = full_pairs,
    "IL6R_APOE_Calibration" = comp_dt,
    "Kriging_Removed_SNPs"  = krig_dt
  )
  for (sn in names(sheets)) {
    openxlsx::addWorksheet(wb, sn)
    openxlsx::writeDataTable(wb, sn, sheets[[sn]], tableStyle = "TableStyleLight9")
    openxlsx::setColWidths(wb, sn, cols = seq_len(ncol(sheets[[sn]])), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, file.path(CFG$OUT_DIR, "Supplementary_Table_UKBPPP_4GWAS_ColocSuSiE.xlsx"), overwrite = TRUE)
}

message("\n=== 终表完整性核验 ===")
message("总行数 = ", nrow(full_sum), " (预期: 48 行 = 12 蛋白 × 4 GWAS)")
print(table(full_sum$gwas))
message("\n=== 1. IL6R & APOE 校准前后对比 ===")
print(comp_dt)
message("\n=== 2. 12 蛋白 × 4 GWAS 出版级宽表总览 ===")
print(wide_dt)