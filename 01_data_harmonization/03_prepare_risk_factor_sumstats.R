library(data.table)
library(readxl)

# ======= 1. 修改为你本地实际路径 =======
f_smkinit <- "~/CAD/p0_risk_factors/GSCAN_SmkInit_2022_GWAS_SUMMARY_STATS_EUR.txt.gz"
f_cigday  <- "~/CAD/p0_risk_factors/GSCAN_CigDay_2022_GWAS_SUMMARY_STATS_EUR.txt.gz"
f_sbp     <- "~/CAD/p0_risk_factors/GCST90310294.h.tsv.gz"
f_t2d_zip <- "~/CAD/p0_risk_factors/Suzuki.Nature2024.T2DGGI.EUR.sumstats.zip"
supp_xlsx <- "~/CAD/submit/Supplementary_Tables_S1-S17_FROZEN_v2.xlsx"

ldsc_sum_dir <- path.expand("~/CAD/munged_outcomes")
base_ref_dir <- path.expand("~/slsdsc_work/ref/baseline_v1.2")
out_p0_dir   <- path.expand("~/slsdsc_work/p0_results")
dir.create(out_p0_dir, showWarnings = FALSE, recursive = TRUE)

# ======= 2. 读取 HapMap3 基准 SNP 表 (GRCh37 CHR/BP/SNP) =======
hm3_ref <- rbindlist(lapply(1:22, function(chr) {
  fread(file.path(base_ref_dir, sprintf("baseline.%d.l2.ldscore.gz", chr)),
        select = c("CHR", "SNP", "BP"))
}))
setkey(hm3_ref, SNP)
message(sprintf("Loaded HapMap3 reference: %d SNPs", nrow(hm3_ref)))

# 读取 101 个 Q_SNP 位点 (GRCh37)
qsnp101 <- as.data.table(read_excel(supp_xlsx, sheet = "Table_S5_QSNP_101Loci_TAA",
                                    range = "A31:AI132"))
qsnp101[, `:=`(CHR = as.integer(CHR), BP = as.integer(BP))]

# 通用读取器（兼容 .gz 与 .zip）
read_gwas_any <- function(path) {
  if (grepl("\\.zip$", path, ignore.case = TRUE)) {
    td <- tempfile("unzip_gwas_")
    dir.create(td)
    files <- unzip(path, exdir = td)
    target <- files[which.max(file.info(files)$size)]
    message("Unzipped target: ", basename(target))
    return(fread(target))
  }
  fread(path)
}

pick_col <- function(nm, cands) {
  hit <- cands[tolower(cands) %in% tolower(nm)]
  if (length(hit) == 0) return(NULL)
  nm[match(tolower(hit[1]), tolower(nm))]
}

process_trait <- function(path, tag, default_n = NA_real_) {
  message("\n=== Processing: ", tag, " ===")
  dt <- read_gwas_any(path)
  nm <- names(dt)
  message("Columns: ", paste(nm, collapse = ", "))

  c_snp  <- pick_col(nm, c("hm_rsid", "RSID", "rsID", "rsid", "SNP", "variant_id", "MarkerName"))
  c_a1   <- pick_col(nm, c("hm_effect_allele", "EFFECT_ALLELE", "EffectAllele", "effect_allele", "A1", "EA", "ALT", "Allele1"))
  c_a2   <- pick_col(nm, c("hm_other_allele", "OTHER_ALLELE", "OtherAllele", "other_allele", "A2", "NEA", "REF", "Allele2"))
  c_beta <- pick_col(nm, c("hm_beta", "BETA", "beta", "Effect", "b"))
  c_se   <- pick_col(nm, c("standard_error", "SE", "se", "StdErr"))
  c_z    <- pick_col(nm, c("Z", "Zscore", "z_score"))
  c_p    <- pick_col(nm, c("p_value", "PVALUE", "P", "p", "PVAL", "P_value"))
  c_n    <- pick_col(nm, c("EFFECTIVE_N", "Neff", "N_eff", "N", "n", "sample_size"))
  c_chr  <- pick_col(nm, c("CHR", "chromosome", "chr", "Chromosome"))
  c_bp   <- pick_col(nm, c("POS", "base_pair_location", "BP", "Position", "pos"))

  if (is.null(c_a1) || is.null(c_a2)) stop("Missing A1/A2 in ", tag)

  # 若无 rsid 列（如部分 GRCh37/38 文件），尝试用 CHR+BP 匹配 HapMap3
  if (is.null(c_snp)) {
    if (is.null(c_chr) || is.null(c_bp)) stop("Neither rsid nor CHR+BP found in ", tag)
    dt[, CHR_tmp := as.integer(gsub("^chr", "", as.character(get(c_chr)), ignore.case = TRUE))]
    dt[, BP_tmp  := as.integer(get(c_bp))]
    dt <- merge(dt, hm3_ref, by.x = c("CHR_tmp", "BP_tmp"), by.y = c("CHR", "BP"))
    c_snp <- "SNP"
  }

  z_vec <- if (!is.null(c_z)) {
    as.numeric(dt[[c_z]])
  } else if (!is.null(c_beta) && !is.null(c_se)) {
    as.numeric(dt[[c_beta]]) / as.numeric(dt[[c_se]])
  } else {
    stop("Missing Z and BETA+SE in ", tag)
  }

  p_vec <- if (!is.null(c_p)) as.numeric(dt[[c_p]]) else 2 * pnorm(-abs(z_vec))
  n_vec <- if (!is.null(c_n)) as.numeric(dt[[c_n]]) else rep(default_n, nrow(dt))
  if (all(is.na(n_vec))) stop("Sample size N missing for ", tag)

  std <- data.table(
    SNP = as.character(dt[[c_snp]]),
    A1  = toupper(as.character(dt[[c_a1]])),
    A2  = toupper(as.character(dt[[c_a2]])),
    Z   = z_vec,
    P   = p_vec,
    N   = n_vec
  )
  std <- std[!is.na(SNP) & nzchar(SNP) & is.finite(Z) & nchar(A1) == 1L & nchar(A2) == 1L]
  std <- std[!duplicated(SNP)]

  # 1) 导出 LDSC .sumstats.gz (仅保留 HapMap3 SNPs)
  hm3_out <- std[SNP %in% hm3_ref$SNP, .(SNP, A1, A2, Z, N)]
  out_gz  <- file.path(ldsc_sum_dir, paste0(tag, ".sumstats.gz"))
  fwrite(hm3_out, out_gz, sep = "\t", compress = "gzip")
  message(sprintf("Saved LDSC sumstats: %s (%d HM3 SNPs, median N = %.0f)",
                  out_gz, nrow(hm3_out), median(hm3_out$N, na.rm = TRUE)))

  # 2) 核查与 101 个 Q_SNP 位点的重叠（按 rsID 映射到 GRCh37 坐标，±500 kb 窗口 + 精确 SNP 匹配）
  gws <- std[P < 5e-8 | abs(Z) > 5.45131]
  # 精确 SNP 匹配
  exact_hit <- merge(qsnp101[, .(SNP, locus, CHR, BP, qsnp_class)],
                     std[, .(SNP, Z_trait = Z, P_trait = P)], by = "SNP", all.x = TRUE)
  # 窗口匹配 (±500 kb，通过 HM3 映射 GRCh37 坐标，避免 37/38 错位)
  gws_37 <- merge(gws[, .(SNP, Z_gws = Z, P_gws = P)], hm3_ref, by = "SNP")
  win_hits <- qsnp101[, {
    sub <- gws_37[CHR == .BY$CHR & abs(BP - .BY$BP) <= 500000L]
    if (nrow(sub) == 0L) {
      .(n_gws_500kb = 0L, top_gws_snp = NA_character_, top_gws_Z = NA_real_, top_gws_P = NA_real_)
    } else {
      idx <- which.max(abs(sub$Z_gws))
      .(n_gws_500kb = nrow(sub), top_gws_snp = sub$SNP[idx],
        top_gws_Z = sub$Z_gws[idx], top_gws_P = sub$P_gws[idx])
    }
  }, by = .(SNP, locus, CHR, BP, qsnp_class)]

  ov <- merge(exact_hit, win_hits[, .(SNP, n_gws_500kb, top_gws_snp, top_gws_Z, top_gws_P)], by = "SNP")
  ov[, trait := tag]
  message(sprintf("[%s] Q_SNP 101 loci overlap: exact P<5e-8 = %d/101 | +-500kb GWS = %d/101 (44 opp-sign: %d/44)",
                  tag,
                  sum(ov$P_trait < 5e-8, na.rm = TRUE),
                  sum(ov$n_gws_500kb > 0, na.rm = TRUE),
                  sum(ov[qsnp_class == "Antagonistic_OppositeSign_BothSig", n_gws_500kb > 0], na.rm = TRUE)))
  ov
}

ov_smk <- process_trait(f_smkinit, "SmkInit", default_n = 2669029)
ov_cig <- process_trait(f_cigday,  "CigDay",  default_n = 618489)
ov_sbp <- process_trait(f_sbp,     "SBP",     default_n = 1028980)
# 直接在当前 R 会话中补跑 T2D_EUR（复用内存中的 hm3_ref, qsnp101, ov_smk, ov_cig, ov_sbp）
dt_t2d <- read_gwas_any(f_t2d_zip)

dt_t2d[, `:=`(
  CHR_tmp = as.integer(Chromsome),
  BP_tmp  = as.integer(Position),
  A1      = toupper(as.character(EffectAllele)),
  A2      = toupper(as.character(NonEffectAllele)),
  Z       = as.numeric(Beta) / as.numeric(SE),
  P       = as.numeric(Pval),
  N       = as.numeric(Neff)
)]

# 通过 GRCh37 坐标匹配 HapMap3 rsID（同时过滤非单碱基和无效值）
dt_t2d <- dt_t2d[is.finite(Z) & nchar(A1) == 1L & nchar(A2) == 1L]
dt_t2d_hm3 <- merge(dt_t2d[, .(CHR_tmp, BP_tmp, A1, A2, Z, P, N)],
                    hm3_ref,
                    by.x = c("CHR_tmp", "BP_tmp"), by.y = c("CHR", "BP"))
dt_t2d_hm3 <- dt_t2d_hm3[order(-N, P)][!duplicated(SNP)]

# 1) 导出 T2D_EUR.sumstats.gz
out_t2d_gz <- file.path(ldsc_sum_dir, "T2D_EUR.sumstats.gz")
fwrite(dt_t2d_hm3[, .(SNP, A1, A2, Z, N)], out_t2d_gz, sep = "\t", compress = "gzip")
message(sprintf("Saved LDSC sumstats: %s (%d HM3 SNPs, median Neff = %.0f)",
                out_t2d_gz, nrow(dt_t2d_hm3), median(dt_t2d_hm3$N, na.rm = TRUE)))

# 2) 核查与 101 个 Q_SNP 位点的重叠（直接使用全量 GRCh37 坐标，不限于 HM3）
exact_hit <- merge(qsnp101[, .(SNP, locus, CHR, BP, qsnp_class)],
                   dt_t2d[, .(CHR_tmp, BP_tmp, Z_trait = Z, P_trait = P)][order(P_trait)][!duplicated(paste(CHR_tmp, BP_tmp))],
                   by.x = c("CHR", "BP"), by.y = c("CHR_tmp", "BP_tmp"), all.x = TRUE)

gws_t2d <- dt_t2d[P < 5e-8 | abs(Z) > 5.45131, .(CHR = CHR_tmp, BP = BP_tmp, Z_gws = Z, P_gws = P)]
gws_t2d <- merge(gws_t2d, hm3_ref, by = c("CHR", "BP"), all.x = TRUE)

win_hits <- qsnp101[, {
  sub <- gws_t2d[CHR == .BY$CHR & abs(BP - .BY$BP) <= 500000L]
  if (nrow(sub) == 0L) {
    .(n_gws_500kb = 0L, top_gws_snp = NA_character_, top_gws_Z = NA_real_, top_gws_P = NA_real_)
  } else {
    idx <- which.max(abs(sub$Z_gws))
    top_id <- ifelse(!is.na(sub$SNP[idx]), sub$SNP[idx], sprintf("%d:%d", sub$CHR[idx], sub$BP[idx]))
    .(n_gws_500kb = nrow(sub), top_gws_snp = top_id,
      top_gws_Z = sub$Z_gws[idx], top_gws_P = sub$P_gws[idx])
  }
}, by = .(SNP, locus, CHR, BP, qsnp_class)]

ov_t2d <- merge(exact_hit, win_hits[, .(SNP, n_gws_500kb, top_gws_snp, top_gws_Z, top_gws_P)], by = "SNP")
ov_t2d[, trait := "T2D_EUR"]

message(sprintf("[T2D_EUR] Q_SNP 101 loci overlap: exact P<5e-8 = %d/101 | +-500kb GWS = %d/101 (44 opp-sign: %d/44)",
                sum(ov_t2d$P_trait < 5e-8, na.rm = TRUE),
                sum(ov_t2d$n_gws_500kb > 0, na.rm = TRUE),
                sum(ov_t2d[qsnp_class == "Antagonistic_OppositeSign_BothSig", n_gws_500kb > 0], na.rm = TRUE)))

# 3) 合并全部 4 个暴露的重叠审计表并输出
ov_all <- rbindlist(list(ov_smk, ov_cig, ov_sbp, ov_t2d), use.names = TRUE, fill = TRUE)
fwrite(ov_all, file.path(out_p0_dir, "P0_QSNP101_Smoking_SBP_T2D_Overlap.tsv"), sep = "\t")
message("Saved overlap audit: ", file.path(out_p0_dir, "P0_QSNP101_Smoking_SBP_T2D_Overlap.tsv"))

# 4) 核验 4 个 .sumstats.gz 文件是否全部就位
print(file.info(file.path(ldsc_sum_dir, paste0(c("SmkInit", "CigDay", "SBP", "T2D_EUR"), ".sumstats.gz")))[, "size", drop = FALSE])