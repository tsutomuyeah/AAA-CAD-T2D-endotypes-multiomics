library(data.table)

raw_dir   <- "~/CAD/raw"
p0_dir    <- path.expand("~/slsdsc_work/p0_results")
ext_dir   <- file.path(p0_dir, "glycemic_ext")
out_dir   <- file.path(ext_dir, "step5_pulit_bmi")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
plink_bin <- path.expand("~/slsdsc_work/plink2_mac_arm64_20261107/plink2")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. 自动定位 Pulit 2019 全基因组填充 BMI 文件（请确保已放入 ~/CAD/raw）
pulit_cands <- list.files(raw_dir, pattern = "bmi\\.giant-ukbb|pulit.*bmi", full.names = TRUE, ignore.case = TRUE)
pulit_cands <- pulit_cands[!grepl("HapMap2_only", basename(pulit_cands), ignore.case = TRUE)]
if (length(pulit_cands) == 0L) stop("未在 ~/CAD/raw 找到 Pulit 2019 全量 BMI 文件（bmi.giant-ukbb.meta-analysis.combined.23May2018.txt.gz），请下载后放入该目录或手动指定 pulit_bmi_f。")
pulit_bmi_f <- pulit_cands[which.max(file.info(pulit_cands)$size)]
message("Using Pulit 2019 full-imputed BMI: ", pulit_bmi_f)

# 读取已核验路径
path_dt       <- fread(file.path(ext_dir, "Detected_Outcome_GWAS_Paths.tsv"))
outcome_paths <- setNames(path_dt$Path, path_dt$Outcome)
cov_dt        <- fread(file.path(ext_dir, "Detected_Covariate_GWAS_Paths.tsv"))
cov_paths     <- setNames(cov_dt$Path, cov_dt$Covariate)

# 定位全量 Suzuki 2024 EUR T2D
search_roots <- unique(c("~/CAD", path.expand("~/slsdsc_work")))
all_files <- unlist(lapply(search_roots, function(rt) if (dir.exists(rt)) list.files(rt, recursive = TRUE, full.names = TRUE) else character(0)))
suz_hits  <- all_files[grepl("Suzuki.*2024.*T2DGGI.*EUR|T2DGGI.*EUR.*sumstats", basename(all_files), ignore.case = TRUE) &
                       !grepl("\\.sumstats\\.gz$", basename(all_files), ignore.case = TRUE)]
suz_t2d_f <- suz_hits[which.max(file.info(suz_hits)$size)]

# 加载 1000G EUR bim (GRCh37)
if (!exists("bim_full")) {
  message("Loading 1000G EUR bim (chr1-22)...")
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg)]
  }))
}
bim_pos <- bim_full[!duplicated(paste(CHR, BP))]

suz_all     <- fread(file.path(p0_dir, "Suzuki2024_T2D_8Clusters_EUR_IVs.tsv"))
suz_all[, `:=`(Chr = as.integer(Chr), Pos_b37 = as.integer(Pos_b37))]
suz_mah_all <- fread(file.path(ext_dir, "Suzuki_Mahajan2018_noUKBB_Clumped_IVs.tsv"))

# 2. 打印 Pulit 2019 表头，提取全部 GWS 变异并用 PLINK2 聚并独立 BMI IV，同时一次性抽取所有簇变异的 BMI 效应
hdr_p <- names(fread(pulit_bmi_f, nrows = 0))
writeLines(paste("Pulit 2019 BMI header:", paste(hdr_p, collapse = ", ")), file.path(out_dir, "Pulit2019_Header.txt"))
message("Pulit 2019 header: ", paste(hdr_p, collapse = ", "))

pick <- function(hdr, cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
p_chr <- pick(hdr_p, c("chr", "chromosome", "chrom"))
p_pos <- pick(hdr_p, c("pos", "bp", "base_pair_location", "position"))
p_snp <- pick(hdr_p, c("snp", "rsid", "variant_id", "id"))
p_ea  <- pick(hdr_p, c("tested_allele", "effect_allele", "a1", "ea", "alt"))
p_nea <- pick(hdr_p, c("other_allele", "non_effect_allele", "a2", "nea", "ref"))
p_b   <- pick(hdr_p, c("beta", "b", "effect"))
p_se  <- pick(hdr_p, c("se", "standard_error"))
p_p   <- pick(hdr_p, c("p", "p_value", "pval", "pvalue"))
p_eaf <- pick(hdr_p, c("freq_tested_allele", "eaf", "effect_allele_frequency", "af"))

message("Reading Pulit 2019 full-imputed BMI summary statistics (1-pass scan)...")
pulit_raw <- fread(pulit_bmi_f, select = na.omit(c(p_chr, p_pos, p_snp, p_ea, p_nea, p_b, p_se, p_p, p_eaf)))
setnames(pulit_raw, old = c(p_chr, p_pos, p_snp, p_ea, p_nea, p_b, p_se, p_p),
         new = c("CHR", "BP", "SNP_raw", "EA", "NEA", "BETA", "SE", "P"))
if (!is.na(p_eaf)) setnames(pulit_raw, p_eaf, "EAF") else pulit_raw[, EAF := NA_real_]

pulit_raw[, `:=`(
  CHR  = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR), ignore.case = TRUE))),
  BP   = suppressWarnings(as.integer(BP)),
  SNP  = sub(":.*$", "", as.character(SNP_raw)),   # 兼容 Pulit 常见的 "rs12345:A:G" 格式
  EA   = toupper(as.character(EA)),
  NEA  = toupper(as.character(NEA)),
  BETA = suppressWarnings(as.numeric(BETA)),
  SE   = suppressWarnings(as.numeric(SE)),
  P    = suppressWarnings(as.numeric(P)),
  EAF  = suppressWarnings(as.numeric(EAF))
)]
pulit_raw <- pulit_raw[CHR %in% 1:22 & !is.na(BP) & is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P)]

# 核对 Pulit 2019 对 Suzuki 8 组簇 IVs 的覆盖度（按 rsID + (CHR, BP) 双轨匹配）
cl_snps_all <- unique(suz_mah_all$Index_SNV)
cl_pos_dt   <- bim_full[SNP_1kg %in% cl_snps_all, .(CHR, BP, SNP = SNP_1kg)][!duplicated(paste(CHR, BP))]

p_by_rs  <- pulit_raw[SNP %in% cl_snps_all, .(SNP, EA, NEA, BETA, SE, P, EAF)]
miss_rs  <- setdiff(cl_snps_all, p_by_rs$SNP)
p_by_pos <- if (length(miss_rs) > 0L) {
  m <- merge(pulit_raw[, .(CHR, BP, EA, NEA, BETA, SE, P, EAF)], cl_pos_dt[SNP %in% miss_rs], by = c("CHR", "BP"))
  m[, .(SNP, EA, NEA, BETA, SE, P, EAF)]
} else data.table()
pulit_cl_stats <- rbindlist(list(p_by_rs, p_by_pos))[order(P)][!duplicated(SNP)]

cov_audit <- suz_mah_all[, .(
  n_total_clumped = .N,
  n_matched_Pulit2019 = sum(Index_SNV %in% pulit_cl_stats$SNP),
  pct_Pulit2019 = round(100 * mean(Index_SNV %in% pulit_cl_stats$SNP), 1)
), by = Cluster]
fwrite(cov_audit, file.path(out_dir, "Pulit2019_Cluster_Coverage_Audit.tsv"), sep = "\t")
cat("\n=== Pulit 2019 BMI Coverage Across Clumped Suzuki Clusters ===\n")
print(cov_audit)

# 用 PLINK2 聚并 Pulit 2019 独立 GWS BMI IVs (r2 < 0.001, 10 Mb)
message("\nClumping Pulit 2019 GWS BMI IVs via PLINK2 (r2 < 0.001, 10 Mb)...")
p_gws <- pulit_raw[P < 5e-8 & SNP %in% bim_full$SNP_1kg][order(P)][!duplicated(SNP)]
td <- tempfile("pulit_bmi_"); dir.create(td)
kept_bmi <- character(0)
for (chr in sort(unique(p_gws$CHR))) {
  sub <- p_gws[CHR == chr, .(ID = SNP, P = P)]
  in_f <- file.path(td, sprintf("c%d.txt", chr)); out_p <- file.path(td, sprintf("c%d_out", chr))
  fwrite(sub, in_f, sep = "\t")
  system(sprintf("%s --bfile %s --clump %s --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000 --out %s",
                 shQuote(plink_bin), shQuote(file.path(plink_dir, sprintf("1000G.EUR.QC.%d", chr))),
                 shQuote(in_f), shQuote(out_p)), ignore.stdout = TRUE, ignore.stderr = TRUE)
  cf <- paste0(out_p, ".clumps")
  if (file.exists(cf) && file.info(cf)$size > 0) {
    cl <- fread(cf); id_col <- intersect(c("ID", "SNP"), names(cl))[1]
    kept_bmi <- c(kept_bmi, as.character(cl[[id_col]]))
  }
}
unlink(td, recursive = TRUE)
message(sprintf("  Pulit 2019 independent GWS BMI IVs: %d", length(kept_bmi)))

# 抽取联合池 (簇 IVs + Pulit BMI IVs) 的 Pulit BMI 统计量后释放大内存
union_snps <- unique(c(cl_snps_all, kept_bmi))
union_pos  <- bim_full[SNP_1kg %in% union_snps, .(CHR, BP, SNP = SNP_1kg)][!duplicated(paste(CHR, BP))]

pulit_union <- pulit_raw[SNP %in% union_snps, .(SNP, EA, NEA, BETA, SE, P, EAF)]
miss_u <- setdiff(union_snps, pulit_union$SNP)
if (length(miss_u) > 0L) {
  mu <- merge(pulit_raw[, .(CHR, BP, EA, NEA, BETA, SE, P, EAF)], union_pos[SNP %in% miss_u], by = c("CHR", "BP"))
  pulit_union <- rbindlist(list(pulit_union, mu[, .(SNP, EA, NEA, BETA, SE, P, EAF)]))
}
pulit_union <- pulit_union[order(P)][!duplicated(SNP)]
rm(pulit_raw, p_gws); gc()

# 3. 通用 GWAS 读取器（复用已验证版本）
read_gwas_snps <- function(filepath, target_snps, target_pos_dt = NULL) {
  is_zip <- grepl("\\.zip$", filepath, ignore.case = TRUE)
  rf <- function(sel = NULL, nr = Inf) {
    if (is_zip) {
      zl <- unzip(filepath, list = TRUE)
      ent <- zl$Name[!grepl("^__MACOSX|/$", zl$Name)]
      ent <- ent[which.max(zl$Length[match(ent, zl$Name)])]
      cmd <- sprintf("unzip -p %s %s", shQuote(filepath), shQuote(ent))
      if (is.null(sel)) fread(cmd = cmd, nrows = nr) else fread(cmd = cmd, select = sel)
    } else {
      if (is.null(sel)) fread(filepath, nrows = nr) else fread(filepath, select = sel)
    }
  }
  hdr <- names(rf(nr = 0L))
  pk <- function(cs) { m <- hdr[tolower(hdr) %in% tolower(cs)]; if (length(m) > 0L) m[1] else NA_character_ }
  c_snps <- hdr[tolower(hdr) %in% c("rsid", "rsids", "hm_rsid", "snp", "variant", "variant_id", "markername", "id")]
  c_chr  <- pk(c("chromosome", "chromsome", "chrom", "#chrom", "chr", "hm_chrom"))
  c_bp   <- pk(c("base_pair_location", "pos", "bp", "genpos", "position", "hm_pos"))
  c_ea   <- pk(c("hm_effect_allele", "effect_allele", "effectallele", "a1", "ea", "alt", "tested_allele"))
  c_nea  <- pk(c("hm_other_allele", "other_allele", "otherallele", "non_effect_allele", "noneffect_allele", "noneffectallele", "a2", "nea", "ref"))
  c_b    <- pk(c("hm_beta", "beta", "b", "effect", "effectsize", "log_odds", "logor"))
  c_or   <- pk(c("hm_odds_ratio", "odds_ratio", "or"))
  c_se   <- pk(c("standard_error", "se", "sebeta", "stderr", "effectsize_sd"))
  c_lo   <- pk(c("ci_lower", "hm_ci_lower")); c_hi <- pk(c("ci_upper", "hm_ci_upper"))
  c_p    <- pk(c("p_value", "pval", "p", "pvalue"))
  c_mlp  <- pk(c("neg_log_10_p_value", "log10p", "mlogp", "minus_log10_pval"))
  use_or <- is.na(c_b) && !is.na(c_or); if (use_or) c_b <- c_or
  dt <- rf(sel = na.omit(unique(c(c_snps, c_chr, c_bp, c_ea, c_nea, c_b, c_se, c_lo, c_hi, c_p, c_mlp))))
  setnames(dt, old = c(c_ea, c_nea, c_b), new = c("EA", "NEA", "BETA_raw"))
  if (!is.na(c_se))  setnames(dt, c_se, "SE_raw")   else dt[, SE_raw := NA_real_]
  if (!is.na(c_lo))  setnames(dt, c_lo, "CI_lo")    else dt[, CI_lo := NA_real_]
  if (!is.na(c_hi))  setnames(dt, c_hi, "CI_hi")    else dt[, CI_hi := NA_real_]
  if (!is.na(c_p))   setnames(dt, c_p,  "P_raw")    else dt[, P_raw := NA_real_]
  if (!is.na(c_mlp)) setnames(dt, c_mlp,"MLP_raw")  else dt[, MLP_raw := NA_real_]
  if (!is.na(c_chr)) setnames(dt, c_chr,"CHR_raw")
  if (!is.na(c_bp))  setnames(dt, c_bp, "BP_raw")
  matched <- data.table()
  for (sc in c_snps) {
    if (!(sc %in% names(dt))) next
    sv <- sub(",.*$", "", as.character(dt[[sc]]))
    idx <- which(sv %in% target_snps)
    if (length(idx) >= 20L) { matched <- copy(dt[idx]); matched[, SNP := sv[idx]]; break }
  }
  if (nrow(matched) < 20L && !is.null(target_pos_dt) && all(c("CHR_raw", "BP_raw") %in% names(dt))) {
    if ("SNP" %in% names(dt)) dt[, SNP := NULL]
    dt[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR_raw), ignore.case = TRUE))),
              BP  = suppressWarnings(as.integer(BP_raw)))]
    matched <- merge(dt[CHR %in% 1:22 & !is.na(BP)], target_pos_dt, by = c("CHR", "BP"))
  }
  matched[, `:=`(
    EA = toupper(as.character(EA)), NEA = toupper(as.character(NEA)),
    BETA = if (use_or) suppressWarnings(log(as.numeric(BETA_raw))) else suppressWarnings(as.numeric(BETA_raw)),
    SE = suppressWarnings(as.numeric(SE_raw)), P = suppressWarnings(as.numeric(P_raw)),
    MLP = suppressWarnings(as.numeric(MLP_raw)), CI_lo = suppressWarnings(as.numeric(CI_lo)), CI_hi = suppressWarnings(as.numeric(CI_hi))
  )]
  matched[!is.finite(P) & is.finite(MLP), P := 10^(-MLP)]
  need_se <- !is.finite(matched$SE) | matched$SE <= 0
  if (any(need_se)) {
    ok <- need_se & is.finite(matched$CI_lo) & is.finite(matched$CI_hi) & matched$CI_hi > matched$CI_lo
    if (use_or) matched[ok & CI_lo > 0, SE := (log(CI_hi) - log(CI_lo)) / (2 * qnorm(0.975))]
    else        matched[ok, SE := (CI_hi - CI_lo) / (2 * qnorm(0.975))]
    need2 <- (!is.finite(matched$SE) | matched$SE <= 0) & is.finite(matched$BETA) & abs(matched$BETA) > 0 & is.finite(matched$P) & matched$P > 0 & matched$P < 1
    matched[need2, SE := abs(BETA / qnorm(P / 2, lower.tail = FALSE))]
  }
  matched <- matched[is.finite(BETA) & is.finite(SE) & SE > 0 & !is.na(EA) & !is.na(NEA)]
  matched[!is.finite(P), P := 2 * pnorm(-abs(BETA / SE))]
  matched[order(P)][!duplicated(SNP)][, .(SNP, EA, NEA, BETA, SE, P)]
}

message("\nLoading full Suzuki 2024 T2D & 6 outcome GWAS on ", length(union_snps), " union SNPs...")
t2d_union <- read_gwas_snps(suz_t2d_f, union_snps, union_pos)
out_union <- lapply(names(outcome_paths), function(nm) read_gwas_snps(outcome_paths[[nm]], union_snps, union_pos))
names(out_union) <- names(outcome_paths)

# MVMR 引擎
is_pal <- function(a1, a2) (a1=="A"&a2=="T")|(a1=="T"&a2=="A")|(a1=="C"&a2=="G")|(a1=="G"&a2=="C")

align_to_ref <- function(ref_dt, add_dt, pfx) {
  add_sub <- add_dt[, .(SNP, EA_add = EA, NEA_add = NEA, BETA_add = BETA, SE_add = SE)]
  m <- merge(ref_dt, add_sub, by = "SNP")
  m[, al := fifelse(EA == EA_add & NEA == NEA_add, 1L, fifelse(EA == NEA_add & NEA == EA_add, -1L, 0L))]
  m <- m[al != 0L & !is_pal(EA, NEA)]
  m[, (paste0("b_", pfx)) := al * BETA_add]
  m[, (paste0("se_", pfx)) := SE_add]
  m[, c("EA_add", "NEA_add", "BETA_add", "SE_add", "al") := NULL]
  m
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
  list(n_ivs = L, beta1 = beta_hat[1], se1 = se_hat[1], p1 = 2 * pnorm(-abs(beta_hat[1] / se_hat[1])),
       F_cond_cluster = F_cond[1], F_cond_cov = min(F_cond[-1]), Q_A = Q_A, Q_A_p = Q_A_p)
}

prune_union_1mb <- function(snps_pri, snps_sec, excl_tcf7l2 = FALSE) {
  d <- union_pos[SNP %in% unique(c(snps_pri, snps_sec))]
  if (excl_tcf7l2) d <- d[!(CHR == 10L & BP >= 114000000L & BP <= 115500000L)]
  d[, pri := fifelse(SNP %in% snps_pri, 1L, 2L)]
  d <- d[order(pri, CHR, BP)]
  keep <- logical(nrow(d))
  for (i in seq_len(nrow(d))) {
    prev <- which(keep)
    if (length(prev) == 0L) { keep[i] <- TRUE; next }
    sc <- d$CHR[prev] == d$CHR[i]
    if (!any(sc) || all(abs(d$BP[prev[sc]] - d$BP[i]) >= 1000000L)) keep[i] <- TRUE
  }
  d$SNP[keep]
}

filter_bmi_other_clusters <- function(sec_snps, current_cluster) {
  if (current_cluster == "All_T2D_Pooled") return(sec_snps)
  other_suz <- suz_all[Cluster != current_cluster, .(CHR = Chr, START = pmax(1L, Pos_b37 - 500000L), STOP = Pos_b37 + 500000L)]
  setkey(other_suz, CHR, START, STOP)
  sec_pos <- union_pos[SNP %in% sec_snps, .(SNP, CHR, START = BP, STOP = BP)]
  ov <- foverlaps(sec_pos, other_suz, by.x = c("CHR", "START", "STOP"), nomatch = 0L)
  setdiff(sec_snps, unique(ov$SNP))
}

target_clusters <- c("Beta cell +PI", "Beta cell -PI", "Residual glycaemic",
                     "Metabolic syndrome", "Body fat", "Obesity", "Lipodystrophy", "All_T2D_Pooled")
arms_cfg <- list(Discovery = c(AAA = "AAA_Disc", CAD = "CAD_Disc"),
                 MVP_EUR   = c(AAA = "AAA_MVP",  CAD = "CAD_MVP"),
                 FinnGen   = c(AAA = "AAA_FG",   CAD = "CAD_FG"))

# 4. 跑全部 3 套 Pulit 2019 BMI MVMR 设计：
#    (A) ClusterOnly_Suzuki, (B) ClusterOnly_Mahajan, (C) UnionIV_Suzuki
res_rows <- list()
for (cl_nm in target_clusters) {
  subsets <- if (cl_nm %in% c("Beta cell +PI", "All_T2D_Pooled")) c("Full", "Excl_TCF7L2") else "Full"
  for (ss in subsets) {
    excl_tcf <- (ss == "Excl_TCF7L2")
    d_cl <- suz_mah_all[Cluster == cl_nm]
    if (excl_tcf) d_cl <- d_cl[!(Chr == 10L & Pos_b37 >= 114000000L & Pos_b37 <= 115500000L)]
    cl_snps <- unique(d_cl$Index_SNV)

    designs <- list(
      ClusterOnly_Suzuki  = d_cl[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele,
                                     b_T2D = as.numeric(EUR_Beta_T2D), se_T2D = as.numeric(EUR_SE_T2D))],
      ClusterOnly_Mahajan = d_cl[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele,
                                     b_T2D = as.numeric(Beta_Mah_aligned), se_T2D = as.numeric(SE_noUKB))]
    )
    # 构建 UnionIV_Suzuki
    bmi_clean <- filter_bmi_other_clusters(kept_bmi, cl_nm)
    use_u <- prune_union_1mb(cl_snps, bmi_clean, excl_tcf7l2 = excl_tcf)
    cl_suz <- d_cl[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele,
                       b_T2D = as.numeric(EUR_Beta_T2D), se_T2D = as.numeric(EUR_SE_T2D))]
    add_suz <- t2d_union[SNP %in% setdiff(use_u, cl_suz$SNP), .(SNP, EA, NEA, b_T2D = BETA, se_T2D = SE)]
    designs[["UnionIV_Suzuki"]] <- rbindlist(list(cl_suz[SNP %in% use_u], add_suz), fill = TRUE)

    for (d_nm in names(designs)) {
      base_d <- designs[[d_nm]][is.finite(b_T2D) & is.finite(se_T2D) & se_T2D > 0][!duplicated(SNP)]
      dat <- align_to_ref(base_d, pulit_union, "BMI")
      if (nrow(dat) <= 3L) next
      for (an in names(arms_cfg)) {
        for (dis in c("AAA", "CAD")) {
          d_out <- align_to_ref(dat, out_union[[arms_cfg[[an]][[dis]]]], "OUT")
          if (nrow(d_out) <= 3L) next
          res <- run_mvmr_sw(as.matrix(d_out[, .(b_T2D, b_BMI)]), as.matrix(d_out[, .(se_T2D, se_BMI)]),
                             d_out$b_OUT, d_out$se_OUT)
          if (!is.null(res)) {
            res_rows[[length(res_rows) + 1L]] <- data.table(
              Design = d_nm, Arm = an, Cluster = cl_nm, Subset = ss, Outcome = dis,
              n_ivs_total = res$n_ivs, n_cluster_ivs = sum(d_out$SNP %in% cl_snps),
              F_cond_cluster = res$F_cond_cluster, F_cond_BMI = res$F_cond_cov,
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

res_full <- rbindlist(res_rows)
fwrite(res_full, file.path(out_dir, "Step5_Pulit2019_BMI_MVMR_Full.tsv"), sep = "\t")

res_cmp <- merge(
  res_full[Outcome == "AAA", .(Design, Arm, Cluster, Subset, n_tot = n_ivs_total, n_cl = n_cluster_ivs,
                               F_cl = round(F_cond_cluster, 1), F_BMI = round(F_cond_BMI, 1),
                               beta_AAA = mvmr_beta, se_AAA = mvmr_se,
                               OR_AAA = mvmr_or, CI_lo_AAA = or_lo, CI_hi_AAA = or_hi, P_AAA = mvmr_p)],
  res_full[Outcome == "CAD", .(Design, Arm, Cluster, Subset,
                               beta_CAD = mvmr_beta, se_CAD = mvmr_se,
                               OR_CAD = mvmr_or, CI_lo_CAD = or_lo, CI_hi_CAD = or_hi, P_CAD = mvmr_p)],
  by = c("Design", "Arm", "Cluster", "Subset")
)
res_cmp[, `:=`(Z_diff = (beta_AAA - beta_CAD) / sqrt(se_AAA^2 + se_CAD^2))]
res_cmp[, P_diff := 2 * pnorm(-abs(Z_diff))]
fwrite(res_cmp, file.path(out_dir, "Step5_Pulit2019_BMI_MVMR_AAA_vs_CAD.tsv"), sep = "\t")

sink(file.path(out_dir, "Step5_Pulit2019_Summary.txt"))
cat("=== PULIT 2019 FULL-IMPUTED BMI COVERAGE AUDIT ===\n")
print(cov_audit)
cat("\n=== PULIT 2019 BMI MVMR: KEY CLUSTERS (WITH OR AND 95% CI) ===\n")
key_sub <- res_cmp[Cluster %in% c("Beta cell +PI", "Beta cell -PI", "Metabolic syndrome", "Obesity", "Lipodystrophy")]
key_sub[, `:=`(
  AAA_OR_CI = sprintf("%.3f (%.3f–%.3f)", OR_AAA, CI_lo_AAA, CI_hi_AAA),
  CAD_OR_CI = sprintf("%.3f (%.3f–%.3f)", OR_CAD, CI_lo_CAD, CI_hi_CAD)
)]
print(key_sub[, .(Design, Arm, Cluster, Subset, n_tot, n_cl, F_cl, F_BMI,
                  AAA_OR_CI, P_AAA = signif(P_AAA, 3),
                  CAD_OR_CI, P_CAD = signif(P_CAD, 3), P_diff = signif(P_diff, 3))])
sink()
message("Step 5 complete! Results written to: ", out_dir)