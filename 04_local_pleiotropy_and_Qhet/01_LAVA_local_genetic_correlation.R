library(data.table)
library(lava)

# ==================== 0. 路径与参考面板自动识别 ====================
proj_dir  <- "~/CAD"
ref_dir   <- file.path(proj_dir, "lava_ref")
res1_dir  <- file.path(proj_dir, "results_phase1")
res3_dir  <- file.path(proj_dir, "results_phase3A_LAVA")
ss_dir    <- file.path(res3_dir, "lava_sumstats")

dir.create(res3_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(ss_dir,   showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

loc_file <- file.path(ref_dir, "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
stopifnot("Missing locus file in lava_ref/" = file.exists(loc_file))

# 自动检测 lava-ukb-v1.1 或 g1000_eur
has_ukb <- length(list.files(ref_dir, pattern = "^lava-ukb-v1\\.1_chr1\\.", full.names = TRUE)) > 0
has_1kg <- file.exists(file.path(ref_dir, "1000G_EUR.bim"))

if (has_ukb) {
  ref_mode   <- "ukb"
  ref_prefix <- file.path(ref_dir, "lava-ukb-v1.1")
  message("Detected LAVA UKB v1.1 binary LD reference: ", ref_prefix)
} else if (has_1kg) {
  ref_mode   <- "1kg"
  ref_prefix <- file.path(ref_dir, "1000G_EUR")
  message("Detected 1000G EUR PLINK reference: ", ref_prefix)
} else {
  stop("No LAVA reference panel found in ", ref_dir,
       ". Please place either lava-ukb-v1.1_* or g1000_eur.{bed,bim,fam} in lava_ref/.")
}

# ==================== 1. 构建参考面板全密度 GRCh37 SNP 词典 ====================
message("Loading reference SNP dictionary...")
if (ref_mode == "1kg") {
  ref_snps <- fread(paste0(ref_prefix, ".bim"), header = FALSE,
                    col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
  ref_snps <- ref_snps[CHR %in% 1:22, .(CHR, BP, SNP, A1_ref = toupper(A1_ref), A2_ref = toupper(A2_ref))]
} else {
  info_files <- file.path(ref_dir, paste0("lava-ukb-v1.1_chr", 1:22, ".info"))
  stopifnot("Missing lava-ukb-v1.1_chr*.info files" = all(file.exists(info_files)))
  ref_snps <- rbindlist(lapply(1:22, function(ch) {
    dt <- fread(info_files[ch])
    hdr <- names(dt)
    c_snp <- intersect(c("ID", "SNP", "RSID", "rsid"), hdr)[1]
    c_bp  <- intersect(c("BP", "POS", "POSITION"), hdr)[1]
    c_a1  <- intersect(c("A1", "ALT", "EA"), hdr)[1]
    c_a2  <- intersect(c("A2", "REF", "OA"), hdr)[1]
    data.table(CHR = ch, BP = as.integer(dt[[c_bp]]), SNP = as.character(dt[[c_snp]]),
               A1_ref = toupper(dt[[c_a1]]), A2_ref = toupper(dt[[c_a2]]))
  }))
}
ref_snps <- ref_snps[nchar(A1_ref) == 1L & nchar(A2_ref) == 1L & !duplicated(SNP)]
ref_id_set <- ref_snps$SNP
message(sprintf("Reference SNP dictionary loaded: %s biallelic autosomal SNPs.", format(nrow(ref_snps), big.mark = ",")))

comp_base <- function(x) chartr("ACGT", "TGCA", x)
alleles_ok <- function(a1, a2, r1, r2) {
  d <- (a1 == r1 & a2 == r2) | (a1 == r2 & a2 == r1)
  c1 <- comp_base(a1); c2 <- comp_base(a2)
  c_m <- (c1 == r1 & c2 == r2) | (c1 == r2 & c2 == r1)
  d | c_m
}

# ==================== 2. 格式化 6 个全密度结局 GWAS 为 LAVA 输入 (SNP A1 A2 Z N) ====================
# 2.1 meta-AAAgen (GRCh37 -> 参考面板全密度 rsID)
prep_lava_aaagen <- function(in_f, out_f) {
  if (file.exists(out_f)) return(invisible(NULL))
  message("Formatting AAA_AAAgen for LAVA (full-density GRCh37 mapping)...")
  dt <- fread(in_f, select = c("chr", "pos", "ref", "alt", "N", "AF", "Effectsize", "Effectsize_SD"))
  setnames(dt, c("chr", "pos", "ref", "alt", "N", "AF", "Effectsize", "Effectsize_SD"),
           c("CHR", "BP", "A2", "A1", "N", "AF", "BETA", "SE"))
  dt <- dt[CHR %in% 1:22 & AF >= 0.01 & AF <= 0.99 & is.finite(BETA) & is.finite(SE) & SE > 0]
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
  m <- merge(dt, ref_snps[!duplicated(paste(CHR, BP, sep = ":"))], by = c("CHR", "BP"))
  m <- m[alleles_ok(A1, A2, A1_ref, A2_ref) & !duplicated(SNP)]
  m[, Z := BETA / SE]
  out <- m[is.finite(Z), .(SNP, A1, A2, Z, N)]
  fwrite(out, out_f, sep = "\t", compress = "gzip")
  message(sprintf("  AAA_AAAgen LAVA SNPs: %s", format(nrow(out), big.mark = ",")))
}

# 2.2 Aragam CAD (GCST90132314.h.tsv.gz)
prep_lava_aragam <- function(in_f, out_f) {
  if (file.exists(out_f)) return(invisible(NULL))
  message("Formatting CAD_Aragam for LAVA...")
  hdr <- names(fread(in_f, nrows = 0))
  pick <- function(v) intersect(v, hdr)[1]
  c_snp  <- pick(c("hm_rsid", "rsid", "SNP"))
  c_a1   <- pick(c("hm_effect_allele", "effect_allele", "A1"))
  c_a2   <- pick(c("hm_other_allele", "other_allele", "A2"))
  c_eaf  <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "EAF"))
  c_beta <- pick(c("hm_beta", "beta", "BETA"))
  c_se   <- pick(c("standard_error", "SE"))
  dt <- fread(in_f, select = na.omit(c(c_snp, c_a1, c_a2, c_eaf, c_beta, c_se)),
              na.strings = c("NA", "#NA", "", "NaN"))
  setnames(dt, c(c_snp, c_a1, c_a2, c_eaf, c_beta, c_se), c("SNP", "A1", "A2", "EAF", "BETA", "SE"))
  dt <- dt[SNP %chin% ref_id_set & is.finite(BETA) & is.finite(SE) & SE > 0 &
             (is.na(EAF) | (EAF >= 0.01 & EAF <= 0.99))]
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2), Z = BETA / SE, N = 1165690L)]
  dt <- dt[is.finite(Z) & !duplicated(SNP), .(SNP, A1, A2, Z, N)]
  fwrite(dt, out_f, sep = "\t", compress = "gzip")
  message(sprintf("  CAD_Aragam LAVA SNPs: %s", format(nrow(dt), big.mark = ",")))
}

# 2.3 MVP EUR (AAA / CAD: OR + CI/P -> Z)
prep_lava_mvp <- function(in_f, out_f, label) {
  if (file.exists(out_f)) return(invisible(NULL))
  message("Formatting ", label, " for LAVA...")
  dt <- fread(in_f,
              select = c("rsid", "effect_allele", "other_allele", "effect_allele_frequency",
                         "odds_ratio", "ci_lower", "ci_upper", "p_value", "n", "r2"),
              na.strings = c("NA", "#NA", "", "NaN"))
  dt <- dt[rsid %chin% ref_id_set & is.finite(odds_ratio) & odds_ratio > 0 &
             (is.na(effect_allele_frequency) | (effect_allele_frequency >= 0.01 & effect_allele_frequency <= 0.99)) &
             (is.na(r2) | r2 >= 0.6)]
  dt[, BETA := log(odds_ratio)]
  z975 <- qnorm(0.975)
  dt[, SE_ci := fifelse(is.finite(ci_upper) & is.finite(ci_lower) & ci_upper > ci_lower & ci_lower > 0,
                        (log(ci_upper) - log(ci_lower)) / (2 * z975), NA_real_)]
  # 正常 P 值用精确 qnorm(P/2)，极端极小 P 值回退至 BETA / SE_ci 防下溢
  dt[, Z := fifelse(is.finite(p_value) & p_value > 1e-300 & p_value < 1,
                    sign(BETA) * abs(qnorm(p_value / 2)),
                    BETA / SE_ci)]
  dt <- dt[is.finite(Z) & !duplicated(rsid),
           .(SNP = rsid, A1 = toupper(effect_allele), A2 = toupper(other_allele), Z, N = as.integer(n))]
  fwrite(dt, out_f, sep = "\t", compress = "gzip")
  message(sprintf("  %s LAVA SNPs: %s", label, format(nrow(dt), big.mark = ",")))
}

# 2.4 FinnGen R13 (AAA / CAD) + 同步自动推算 AAA_FinnGen 病例对照数
prep_lava_finngen <- function(in_f, out_f, label, known_cases = NA_integer_, known_ctrls = NA_integer_) {
  meta_f <- sub("\\.txt\\.gz$", ".meta.rds", out_f)
  if (file.exists(out_f) && file.exists(meta_f)) return(readRDS(meta_f))
  message("Formatting ", label, " for LAVA...")
  dt <- fread(in_f, select = c("ref", "alt", "rsids", "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"))
  dt <- dt[af_alt >= 0.01 & af_alt <= 0.99 & is.finite(beta) & is.finite(sebeta) & sebeta > 0]
  dt[, SNP := fifelse(rsids %chin% ref_id_set, rsids, NA_character_)]
  multi_idx <- which(is.na(dt$SNP) & grepl(",", dt$rsids, fixed = TRUE))
  if (length(multi_idx) > 0) {
    sp <- strsplit(dt$rsids[multi_idx], ",", fixed = TRUE)
    dt$SNP[multi_idx] <- vapply(sp, function(v) {
      hit <- v[v %chin% ref_id_set]; if (length(hit) > 0) hit[1] else NA_character_
    }, character(1))
  }
  dt <- dt[!is.na(SNP) & !duplicated(SNP)]

  if (is.finite(known_cases) && is.finite(known_ctrls)) {
    n_cases <- as.integer(known_cases); n_ctrls <- as.integer(known_ctrls)
  } else {
    # 从常见 SNP 的病例/对照等位基因频率与 SE 稳健反推总样本与病例数
    sub_c <- dt[af_alt >= 0.20 & af_alt <= 0.50 & abs(af_alt_cases - af_alt_controls) > 0.005]
    w_est    <- median((sub_c$af_alt - sub_c$af_alt_controls) / (sub_c$af_alt_cases - sub_c$af_alt_controls), na.rm = TRUE)
    w_est    <- min(max(w_est, 0.002), 0.25)
    neff_est <- median(2 / (dt[af_alt >= 0.20 & af_alt <= 0.50, sebeta^2 * af_alt * (1 - af_alt)]), na.rm = TRUE)
    n_tot    <- round(neff_est / (4 * w_est * (1 - w_est)))
    n_cases  <- as.integer(round(n_tot * w_est))
    n_ctrls  <- as.integer(n_tot - n_cases)
    message(sprintf("  [Auto-estimated %s] w=%.4f, Neff=%.0f -> cases=%d, controls=%d",
                    label, w_est, neff_est, n_cases, n_ctrls))
  }

  out <- dt[, .(SNP, A1 = toupper(alt), A2 = toupper(ref), Z = beta / sebeta, N = n_cases + n_ctrls)]
  out <- out[is.finite(Z)]
  fwrite(out, out_f, sep = "\t", compress = "gzip")
  meta <- list(cases = n_cases, controls = n_ctrls)
  saveRDS(meta, meta_f)
  message(sprintf("  %s LAVA SNPs: %s", label, format(nrow(out), big.mark = ",")))
  meta
}

f_aaa_disc <- file.path(ss_dir, "AAA_AAAgen.lava.txt.gz")
f_cad_disc <- file.path(ss_dir, "CAD_Aragam.lava.txt.gz")
f_aaa_mvp  <- file.path(ss_dir, "AAA_MVP.lava.txt.gz")
f_cad_mvp  <- file.path(ss_dir, "CAD_MVP.lava.txt.gz")
f_aaa_fg   <- file.path(ss_dir, "AAA_FinnGen.lava.txt.gz")
f_cad_fg   <- file.path(ss_dir, "CAD_FinnGen.lava.txt.gz")

prep_lava_aaagen(file.path(proj_dir, "meta-AAAgen-final-sumstat.txt.gz"), f_aaa_disc)
prep_lava_aragam(file.path(proj_dir, "GCST90132314.h.tsv.gz"),            f_cad_disc)
prep_lava_mvp(file.path(proj_dir, "GCST90475994.tsv.gz"),                 f_aaa_mvp, "AAA_MVP")
prep_lava_mvp(file.path(proj_dir, "GCST90475936.tsv.gz"),                 f_cad_mvp, "CAD_MVP")
fg_aaa_meta <- prep_lava_finngen(file.path(proj_dir, "finngen_R13_I9_ABAORTANEUR.gz"), f_aaa_fg, "AAA_FinnGen")
fg_cad_meta <- prep_lava_finngen(file.path(proj_dir, "finngen_R13_I9_CORATHER.gz"),    f_cad_fg, "CAD_FinnGen",
                                 known_cases = 67091L, known_ctrls = 396043L)

# ==================== 3. 从 Outcome_7x7_LDSC.rds 构建样本重叠矩阵 ====================
out_ldsc <- readRDS(file.path(res1_dir, "Outcome_7x7_LDSC.rds"))
all_names <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
               "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
I_mat <- out_ldsc$I
dimnames(I_mat) <- list(all_names, all_names)
# LAVA 要求将 LDSC 截距矩阵转为相关矩阵（对角线为 1）
overlap_cor_full <- cov2cor(I_mat)
diag(overlap_cor_full) <- 1.0
message("\nLDSC-derived LAVA sample overlap correlation matrix:")
print(round(overlap_cor_full[1:6, 1:6], 4))

# ==================== 4. 通用 LAVA 2,495 区块双变量扫描函数 ====================
loci <- read.loci(loc_file)
n_loci <- nrow(loci)
message(sprintf("\nLoaded %d LD-independent genomic blocks for LAVA.", n_loci))

run_lava_pair <- function(arm_name, info_dt, univ_thresh = 1e-4) {
  out_u <- file.path(res3_dir, paste0("LAVA_univ_",  arm_name, ".tsv"))
  out_b <- file.path(res3_dir, paste0("LAVA_bivar_", arm_name, ".tsv"))
  if (file.exists(out_u) && file.exists(out_b)) {
    message("Cached results found for arm: ", arm_name, " (skipping).")
    return(list(univ = fread(out_u), bivar = fread(out_b)))
  }

  info_f <- file.path(res3_dir, paste0("info_", arm_name, ".txt"))
  ov_f   <- file.path(res3_dir, paste0("overlap_", arm_name, ".txt"))
  fwrite(info_dt, info_f, sep = "\t")

  pnames <- info_dt$phenotype
  ov_sub <- overlap_cor_full[pnames, pnames, drop = FALSE]
  write.table(ov_sub, ov_f, quote = FALSE, sep = "\t", row.names = TRUE, col.names = TRUE)

  message(sprintf("\n=== Running LAVA Arm: %s (%s vs %s; overlap r = %.4f) ===",
                  arm_name, pnames[1], pnames[2], ov_sub[1, 2]))
  input <- process.input(
    input.info.file     = info_f,
    sample.overlap.file = ov_f,
    ref.prefix          = ref_prefix,
    phenos              = pnames
  )

  u_list <- vector("list", n_loci)
  b_list <- vector("list", n_loci)

  for (i in seq_len(n_loci)) {
    if (i %% 250 == 0 || i == n_loci) {
      message(sprintf("  [%s] Locus %d / %d (%.1f%%)", arm_name, i, n_loci, 100 * i / n_loci))
    }
    loc <- tryCatch(suppressWarnings(process.locus(loci[i, ], input)), error = function(e) NULL)
    if (is.null(loc)) next

    loc_meta <- data.table(locus = loc$id, chr = loc$chr, start = loc$start, stop = loc$stop,
                           n.snps = loc$n.snps, n.pcs = loc$K)
    ub <- tryCatch(suppressWarnings(run.univ.bivar(loc, univ.thresh = univ_thresh)),
                   error = function(e) NULL)
    if (is.null(ub)) next

    if (!is.null(ub$univ) && nrow(ub$univ) > 0) {
      u_list[[i]] <- cbind(loc_meta, as.data.table(ub$univ))
    }
    if (!is.null(ub$bivar) && nrow(ub$bivar) > 0 && all(pnames %in% loc$phenos)) {
      b_list[[i]] <- cbind(loc_meta, as.data.table(ub$bivar))
    }
  }

  univ_dt  <- rbindlist(u_list, fill = TRUE)
  bivar_dt <- rbindlist(b_list, fill = TRUE)

  if (nrow(bivar_dt) > 0) {
    n_tests <- nrow(bivar_dt)
    bivar_dt[, `:=`(
      arm        = arm_name,
      n_biv_test = n_tests,
      FDR_bivar  = p.adjust(p, method = "BH"),
      Bonf_sig   = p < (0.05 / n_tests),
      direction  = fifelse(rho > 0, "Positive_Shared", "Negative_Antagonistic")
    )]
    setorder(bivar_dt, p)
  }

  fwrite(univ_dt,  out_u, sep = "\t")
  fwrite(bivar_dt, out_b, sep = "\t")
  message(sprintf("  [%s DONE] Univariate rows: %d | Bivariate tested loci: %d | FDR<0.05: %d | Bonf: %d",
                  arm_name, nrow(univ_dt), nrow(bivar_dt),
                  if (nrow(bivar_dt) > 0) sum(bivar_dt$FDR_bivar < 0.05, na.rm = TRUE) else 0L,
                  if (nrow(bivar_dt) > 0) sum(bivar_dt$Bonf_sig, na.rm = TRUE) else 0L))
  list(univ = univ_dt, bivar = bivar_dt)
}

# ==================== 5. 依次运行三套研究臂 ====================
# 5.1 主发现臂：AAA_AAAgen vs CAD_Aragam
info_disc <- data.table(
  phenotype  = c("AAA_AAAgen", "CAD_Aragam"),
  cases      = c(39221L, 181522L),
  controls   = c(1086107L, 984168L),
  prevalence = c(0.015, 0.060),
  filename   = c(f_aaa_disc, f_cad_disc)
)
res_disc <- run_lava_pair("Discovery_AAAgen_Aragam", info_disc, univ_thresh = 1e-4)

# 5.2 零 UKB 重叠复现臂 1：AAA_MVP vs CAD_MVP
info_mvp <- data.table(
  phenotype  = c("AAA_MVP", "CAD_MVP"),
  cases      = c(16289L, 124302L),
  controls   = c(427111L, 300039L),
  prevalence = c(0.015, 0.060),
  filename   = c(f_aaa_mvp, f_cad_mvp)
)
res_mvp <- run_lava_pair("ZeroOverlap_MVP", info_mvp, univ_thresh = 1e-4)

# 5.3 零 UKB 重叠复现臂 2：AAA_FinnGen vs CAD_FinnGen
info_fg <- data.table(
  phenotype  = c("AAA_FinnGen", "CAD_FinnGen"),
  cases      = c(fg_aaa_meta$cases, fg_cad_meta$cases),
  controls   = c(fg_aaa_meta$controls, fg_cad_meta$controls),
  prevalence = c(0.015, 0.060),
  filename   = c(f_aaa_fg, f_cad_fg)
)
res_fg <- run_lava_pair("ZeroOverlap_FinnGen", info_fg, univ_thresh = 1e-4)

# ==================== 6. 跨三臂合并与局部热点汇总表 ====================
if (nrow(res_disc$bivar) > 0) {
  # 合并主发现的单变量 local h2 p值（方便核对是否同样通过严格 0.05/2495 = 2e-5 门控）
  u_wide <- dcast(res_disc$univ, locus ~ phen, value.var = c("h2.obs", "p"))
  sum_dt <- merge(res_disc$bivar, u_wide, by = "locus", all.x = TRUE)
  sum_dt[, pass_strict_univ_2e5 := (p_AAA_AAAgen < 0.05 / n_loci) & (p_CAD_Aragam < 0.05 / n_loci)]

  if (nrow(res_mvp$bivar) > 0) {
    sum_dt <- merge(sum_dt,
                    res_mvp$bivar[, .(locus, rho_MVP = rho, p_MVP = p, FDR_MVP = FDR_bivar)],
                    by = "locus", all.x = TRUE)
  }
  if (nrow(res_fg$bivar) > 0) {
    sum_dt <- merge(sum_dt,
                    res_fg$bivar[, .(locus, rho_FG = rho, p_FG = p, FDR_FG = FDR_bivar)],
                    by = "locus", all.x = TRUE)
  }
  setorder(sum_dt, p)
  fwrite(sum_dt, file.path(res3_dir, "Phase3A_LAVA_AAA_vs_CAD_Merged_Summary.tsv"), sep = "\t")
  message("\n=== Phase 3A LAVA Complete! Top 15 local genetic correlation loci: ===")
  print(sum_dt[1:min(15, nrow(sum_dt)),
               .(locus, chr, start, stop, rho, p, FDR_bivar, Bonf_sig, direction, rho_MVP, p_MVP, rho_FG, p_FG)])
}

proj_dir <- "~/CAD"
ref_dir  <- file.path(proj_dir, "lava_ref")
res3_dir <- file.path(proj_dir, "results_phase3A_LAVA")

cat("LAVA version:", as.character(packageVersion("LAVA")), "\n")
cat("R version:", R.version.string, "\n")

loci  <- read.loci(file.path(ref_dir, "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile"))
input <- process.input(
  input.info.file     = file.path(res3_dir, "info_Discovery_AAAgen_Aragam.txt"),
  sample.overlap.file = file.path(res3_dir, "overlap_Discovery_AAAgen_Aragam.txt"),
  ref.prefix          = file.path(ref_dir, "1000G_EUR"),
  phenos              = c("AAA_AAAgen", "CAD_Aragam")
)

# 定位 9p21 (chr9:22125503) 和 SORT1 (chr1:109817590) 两个必双显著区块
idx_9p21  <- which(loci$CHR == 9 & loci$START <= 22125503  & loci$STOP >= 22125503)[1]
idx_sort1 <- which(loci$CHR == 1 & loci$START <= 109817590 & loci$STOP >= 109817590)[1]
cat("9p21 row:", idx_9p21, "| SORT1 row:", idx_sort1, "\n")

for (idx in c(idx_9p21, idx_sort1)) {
  cat("\n--- Testing locus row", idx, "(ID =", loci$LOC[idx], ") ---\n")
  loc <- process.locus(loci[idx, ], input)
  cat("is.null(loc):", is.null(loc), "| phenos:", paste(loc$phenos, collapse = ", "),
      "| n.snps:", loc$n.snps, "| K:", loc$K, "\n")
  if (!is.null(loc)) {
    print(run.univ(loc))
    cat("Calling run.bivar(loc)...\n")
    print(run.bivar(loc))
  }
}
library(data.table)
library(LAVA, lib.loc = "~/R_LAVA_lib")

proj_dir   <- "~/CAD"
ref_dir    <- file.path(proj_dir, "lava_ref")
res3_dir   <- file.path(proj_dir, "results_phase3A_LAVA")
loc_file   <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
ref_prefix <- file.path(ref_dir,  "1000G_EUR")

# 1. 清理刚才因缺 matrixsampling 产生的残缺 LAVA 输出缓存（保留已格式化的 lava_sumstats 与 info/overlap）
old_res <- list.files(res3_dir, pattern = "^LAVA_(univ|bivar)_.*\\.tsv$", full.names = TRUE)
if (length(old_res) > 0) {
  file.remove(old_res)
  message("Removed ", length(old_res), " old incomplete LAVA result files.")
}

loci   <- read.loci(loc_file)
n_loci <- nrow(loci)

run_lava_pair_clean <- function(arm_name, pnames, univ_thresh = 1e-4) {
  out_u  <- file.path(res3_dir, paste0("LAVA_univ_",  arm_name, ".tsv"))
  out_b  <- file.path(res3_dir, paste0("LAVA_bivar_", arm_name, ".tsv"))
  info_f <- file.path(res3_dir, paste0("info_",       arm_name, ".txt"))
  ov_f   <- file.path(res3_dir, paste0("overlap_",    arm_name, ".txt"))
  
  message(sprintf("\n=== Running LAVA Arm: %s (%s vs %s) ===", arm_name, pnames[1], pnames[2]))
  input <- process.input(
    input.info.file     = info_f,
    sample.overlap.file = ov_f,
    ref.prefix          = ref_prefix,
    phenos              = pnames
  )
  
  u_list <- vector("list", n_loci)
  b_list <- vector("list", n_loci)
  err_biv_shown <- 0L
  
  for (i in seq_len(n_loci)) {
    if (i %% 250 == 0 || i == n_loci) {
      message(sprintf("  [%s] Locus %d / %d (%.1f%%)", arm_name, i, n_loci, 100 * i / n_loci))
    }
    loc <- tryCatch(suppressWarnings(process.locus(loci[i, ], input)), error = function(e) NULL)
    if (is.null(loc)) next
    
    loc_meta <- data.table(locus = loc$id, chr = loc$chr, start = loc$start, stop = loc$stop,
                           n.snps = loc$n.snps, n.pcs = loc$K)
    
    # 独立运行单变量检验
    u_res <- tryCatch(suppressWarnings(run.univ(loc)), error = function(e) NULL)
    if (is.null(u_res) || nrow(u_res) == 0) next
    u_dt <- cbind(loc_meta, as.data.table(u_res))
    u_list[[i]] <- u_dt
    
    # 仅当两个表型均保留且同时通过单变量门控时，独立运行双变量检验
    if (all(pnames %in% u_dt$phen) && all(u_dt[phen %in% pnames, p] < univ_thresh, na.rm = TRUE)) {
      b_res <- tryCatch(
        suppressWarnings(run.bivar(loc)),
        error = function(e) {
          if (err_biv_shown < 5L) {
            err_biv_shown <<- err_biv_shown + 1L
            message(sprintf("  [WARN bivar locus %s] %s", loc$id, conditionMessage(e)))
          }
          NULL
        }
      )
      if (!is.null(b_res) && nrow(b_res) > 0) {
        b_list[[i]] <- cbind(loc_meta, as.data.table(b_res))
      }
    }
  }
  
  univ_dt  <- rbindlist(u_list, fill = TRUE)
  bivar_dt <- rbindlist(b_list, fill = TRUE)
  
  if (nrow(bivar_dt) > 0) {
    n_tests <- nrow(bivar_dt)
    bivar_dt[, `:=`(
      arm        = arm_name,
      n_biv_test = n_tests,
      FDR_bivar  = p.adjust(p, method = "BH"),
      Bonf_sig   = p < (0.05 / n_tests),
      direction  = fifelse(rho > 0, "Positive_Shared", "Negative_Antagonistic")
    )]
    setorder(bivar_dt, p)
    fwrite(bivar_dt, out_b, sep = "\t")
  }
  fwrite(univ_dt, out_u, sep = "\t")
  
  message(sprintf("  [%s DONE] Univ loci: %d | Bivar tested: %d | FDR<0.05: %d | Bonf: %d | Neg_rho(FDR<0.05): %d",
                  arm_name, uniqueN(univ_dt$locus), nrow(bivar_dt),
                  if (nrow(bivar_dt) > 0) sum(bivar_dt$FDR_bivar < 0.05, na.rm = TRUE) else 0L,
                  if (nrow(bivar_dt) > 0) sum(bivar_dt$Bonf_sig, na.rm = TRUE) else 0L,
                  if (nrow(bivar_dt) > 0) sum(bivar_dt$FDR_bivar < 0.05 & bivar_dt$rho < 0, na.rm = TRUE) else 0L))
  list(univ = univ_dt, bivar = bivar_dt)
}

# 2. 运行三套臂
res_disc <- run_lava_pair_clean("Discovery_AAAgen_Aragam", c("AAA_AAAgen", "CAD_Aragam"), univ_thresh = 1e-4)
res_mvp  <- run_lava_pair_clean("ZeroOverlap_MVP",         c("AAA_MVP",    "CAD_MVP"),    univ_thresh = 1e-4)
res_fg   <- run_lava_pair_clean("ZeroOverlap_FinnGen",     c("AAA_FinnGen","CAD_FinnGen"),univ_thresh = 1e-4)

# 3. 跨三臂汇总并导出 Phase3A_LAVA_AAA_vs_CAD_Merged_Summary.tsv
if (nrow(res_disc$bivar) > 0) {
  u_wide <- dcast(res_disc$univ, locus ~ phen, value.var = c("h2.obs", "p"))
  sum_dt <- merge(res_disc$bivar, u_wide, by = "locus", all.x = TRUE)
  sum_dt[, pass_strict_univ_2e5 := (p_AAA_AAAgen < 0.05 / n_loci) & (p_CAD_Aragam < 0.05 / n_loci)]
  
  if (nrow(res_mvp$bivar) > 0) {
    sum_dt <- merge(sum_dt,
                    res_mvp$bivar[, .(locus, rho_MVP = rho, p_MVP = p, FDR_MVP = FDR_bivar)],
                    by = "locus", all.x = TRUE)
  }
  if (nrow(res_fg$bivar) > 0) {
    sum_dt <- merge(sum_dt,
                    res_fg$bivar[, .(locus, rho_FG = rho, p_FG = p, FDR_FG = FDR_bivar)],
                    by = "locus", all.x = TRUE)
  }
  setorder(sum_dt, p)
  fwrite(sum_dt, file.path(res3_dir, "Phase3A_LAVA_AAA_vs_CAD_Merged_Summary.tsv"), sep = "\t")
  message("\n=== Phase 3A LAVA Complete! Top 15 local genetic correlation loci: ===")
  print(sum_dt[1:min(15, nrow(sum_dt)),
               .(locus, chr, start, stop, rho, p, FDR_bivar, Bonf_sig, direction, rho_MVP, p_MVP, rho_FG, p_FG)])
}
