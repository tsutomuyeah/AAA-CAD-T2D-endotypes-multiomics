library(data.table)

raw_dir   <- "~/CAD/raw"
p0_dir    <- path.expand("~/slsdsc_work/p0_results")
out_dir   <- file.path(p0_dir, "glycemic_ext")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
plink_bin <- path.expand("~/slsdsc_work/plink2_mac_arm64_20261107/plink2")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(plink_bin))
message("Using PLINK2: ", plink_bin)

# 1. 读入 1000G EUR 全量 bim（供无 rsID 的胰岛素原映射与聚并核对）
if (!exists("bim_full")) {
  message("Loading 1000G EUR bim (chr1-22)...")
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg, A1_ref, A2_ref)]
  }))
  bim_pos <- bim_full[!duplicated(paste(CHR, BP))]
}

clump_gws <- function(dt_gws, trait_tag) {
  dt_gws <- dt_gws[CHR %in% 1:22 & is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P) & P < 5e-8]
  in_bim <- dt_gws$SNP %in% bim_full$SNP_1kg
  if (any(!in_bim)) {
    m_pos <- merge(dt_gws[!in_bim], bim_pos[, .(CHR, BP, SNP_1kg)], by = c("CHR", "BP"), all.x = TRUE)
    m_pos[!is.na(SNP_1kg), SNP := SNP_1kg]
    m_pos[, SNP_1kg := NULL]
    dt_gws <- rbind(dt_gws[in_bim], m_pos[SNP %in% bim_full$SNP_1kg])
  }
  dt_gws <- dt_gws[order(P)][!duplicated(SNP)]
  if (nrow(dt_gws) == 0L) return(dt_gws)
  
  td <- tempfile(paste0("clump_", trait_tag, "_")); dir.create(td)
  kept <- character(0)
  for (chr in sort(unique(dt_gws$CHR))) {
    sub <- dt_gws[CHR == chr, .(ID = SNP, P = P)]
    in_f  <- file.path(td, sprintf("c%d.txt", chr))
    out_p <- file.path(td, sprintf("c%d_out", chr))
    fwrite(sub, in_f, sep = "\t")
    cmd <- sprintf("%s --bfile %s --clump %s --clump-p1 5e-8 --clump-r2 0.001 --clump-kb 10000 --out %s",
                   shQuote(plink_bin),
                   shQuote(file.path(plink_dir, sprintf("1000G.EUR.QC.%d", chr))),
                   shQuote(in_f), shQuote(out_p))
    status <- system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
    cf2 <- paste0(out_p, ".clumps")
    cf1 <- paste0(out_p, ".clumped")
    cf  <- if (file.exists(cf2)) cf2 else if (file.exists(cf1)) cf1 else NA_character_
    if (!is.na(cf) && file.info(cf)$size > 0) {
      cl <- fread(cf)
      id_col <- intersect(c("ID", "SNP"), names(cl))[1]
      if (!is.na(id_col) && nrow(cl) > 0L) kept <- c(kept, as.character(cl[[id_col]]))
    } else if (status != 0L) {
      warning(sprintf("PLINK2 clump returned status %d on %s chr%d", status, trait_tag, chr))
    }
  }
  unlink(td, recursive = TRUE)
  res <- dt_gws[SNP %in% kept][order(CHR, BP)]
  res[, `:=`(Trait = trait_tag, F_stat = (BETA / SE)^2)]
  res
}

# 2. 提取 6 个连续血糖/胰岛功能性状的独立 GWS 工具变量
extract_glycemic_ivs <- function(fname, tag, has_rsid = TRUE) {
  message("Extracting GWS IVs for ", tag, "...")
  fp <- file.path(raw_dir, fname)
  if (has_rsid) {
    dt <- fread(fp, select = c("variant", "chromosome", "base_pair_location", "effect_allele", "other_allele",
                               "effect_allele_frequency", "beta", "standard_error", "p_value", "sample_size"))
    setnames(dt, c("SNP", "CHR", "BP", "EA", "NEA", "EAF", "BETA", "SE", "P", "N"))
  } else {
    dt <- fread(fp, select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                               "effect_allele_frequency", "beta", "standard_error", "p_value", "sample_size"))
    setnames(dt, c("CHR", "BP", "EA", "NEA", "EAF", "BETA", "SE", "P", "N"))
    dt[, SNP := NA_character_]
  }
  dt[, `:=`(CHR = suppressWarnings(as.integer(CHR)), BP = suppressWarnings(as.integer(BP)),
            P = as.numeric(P), BETA = as.numeric(BETA), SE = as.numeric(SE),
            EAF = as.numeric(EAF), N = as.numeric(N),
            EA = toupper(EA), NEA = toupper(NEA))]
  n_thr <- 0.50 * quantile(dt$N, 0.90, na.rm = TRUE)
  gws <- dt[CHR %in% 1:22 & !is.na(P) & P < 5e-8 & N >= n_thr]
  if (!has_rsid) {
    gws <- merge(gws[, !"SNP"], bim_pos[, .(CHR, BP, SNP = SNP_1kg)], by = c("CHR", "BP"))
  }
  ivs <- clump_gws(gws, tag)
  message(sprintf("  %s: %d GWS SNPs -> %d independent IVs (median F = %.1f, min F = %.1f)",
                  tag, nrow(gws), nrow(ivs),
                  if (nrow(ivs) > 0) median(ivs$F_stat) else NA_real_,
                  if (nrow(ivs) > 0) min(ivs$F_stat) else NA_real_))
  ivs
}

iv_cfg <- list(
  list("MAGIC1000G_FG_EUR.tsv.gz",                 "FG_adjBMI",      TRUE),
  list("MAGIC1000G_2hGlu_EUR.tsv.gz",              "TwoHGlu_adjBMI", TRUE),
  list("MAGIC1000G_HbA1c_EUR.tsv.gz",              "HbA1c_all",      TRUE),
  list("MAGIC1000G_FI_EUR.tsv.gz",                 "FI_adjBMI",      TRUE),
  list("PROInoBMI_META_GWAS_CAT_20221113.tsv.gz",  "PROI_noBMI",     FALSE),
  list("PROIadjBMI_META_GWAS_CAT_20221113.tsv.gz", "PROI_adjBMI",    FALSE)
)
ivs_all <- rbindlist(lapply(iv_cfg, function(x) extract_glycemic_ivs(x[[1]], x[[2]], x[[3]])), fill = TRUE)

# 3. 用 Vuckovic 2020 MCH & MCHC 过滤 HbA1c 红细胞途径变异
hba1c_snps <- unique(ivs_all[Trait == "HbA1c_all", SNP])
message(sprintf("\nScreening %d HbA1c IVs against Vuckovic 2020 MCH & MCHC...", length(hba1c_snps)))
read_rbc <- function(fname, label) {
  d <- fread(file.path(raw_dir, fname), select = c("hm_rsid", "variant_id", "p_value", "beta", "standard_error"))
  d[, SNP := fifelse(!is.na(hm_rsid) & nzchar(hm_rsid), hm_rsid, variant_id)]
  d <- d[SNP %in% hba1c_snps, .(SNP, P_rbc = as.numeric(p_value), Z_rbc = abs(as.numeric(beta) / as.numeric(standard_error)))]
  d <- d[order(P_rbc)][!duplicated(SNP)]
  setnames(d, c("SNP", paste0("P_", label), paste0("Z_", label)))
  d
}
mch  <- read_rbc("32888494-GCST90002390-EFO_0004527.h.tsv.gz", "MCH")
mchc <- read_rbc("32888494-GCST90002391-EFO_0004528.h.tsv.gz", "MCHC")

hb_tbl <- merge(ivs_all[Trait == "HbA1c_all"], mch, by = "SNP", all.x = TRUE)
hb_tbl <- merge(hb_tbl, mchc, by = "SNP", all.x = TRUE)
hb_tbl[, P_RBC_min := pmin(P_MCH, P_MCHC, na.rm = TRUE)]
hb_tbl[!is.finite(P_RBC_min), P_RBC_min := 1.0]
hb_tbl[, Erythrocytic_GWS := P_RBC_min < 5e-8]
hb_tbl[, Erythrocytic_1e4 := P_RBC_min < 1e-4]

message(sprintf("  HbA1c IVs: total=%d | Erythrocytic (MCH/MCHC P<5e-8)=%d -> Glycemic-only=%d | Strict (P<1e-4) Glycemic=%d",
                nrow(hb_tbl), sum(hb_tbl$Erythrocytic_GWS), sum(!hb_tbl$Erythrocytic_GWS), sum(!hb_tbl$Erythrocytic_1e4)))

hb_glyc <- copy(hb_tbl[Erythrocytic_GWS == FALSE]); hb_glyc[, Trait := "HbA1c_glycemic"]
hb_glyc_strict <- copy(hb_tbl[Erythrocytic_1e4 == FALSE]); hb_glyc_strict[, Trait := "HbA1c_glycemic_strict"]

ivs_export <- rbindlist(list(
  ivs_all,
  hb_glyc[, intersect(names(ivs_all), names(hb_glyc)), with = FALSE],
  hb_glyc_strict[, intersect(names(ivs_all), names(hb_glyc_strict)), with = FALSE]
), fill = TRUE)
fwrite(ivs_export, file.path(out_dir, "Glycemic_Clumped_IVs.tsv"), sep = "\t")
fwrite(hb_tbl, file.path(out_dir, "HbA1c_Erythrocytic_Audit.tsv"), sep = "\t")

# 4. 读取 Mahajan 2018b T2D-noUKBB 外部权重并对齐 Suzuki 2024 分簇变异
message("\nMapping Suzuki 2024 cluster IVs to Mahajan 2018b T2D-noUKBB weights...")
zip_f <- file.path(raw_dir, "Mahajan.NatGenet2018b.T2D-noUKBB.European.zip")
zlist <- unzip(zip_f, list = TRUE)
data_entry <- zlist$Name[grepl("\\.txt$|\\.tsv$|\\.gz$", zlist$Name, ignore.case = TRUE) & !grepl("^__MACOSX", zlist$Name)]
data_entry <- data_entry[which.max(zlist$Length[match(data_entry, zlist$Name)])]
message("  Reading zip entry: ", data_entry)

suz <- fread(file.path(p0_dir, "Suzuki2024_T2D_8Clusters_EUR_IVs.tsv"))
suz[, `:=`(Chr = as.integer(Chr), Pos_b37 = as.integer(Pos_b37),
           Risk_Allele = toupper(Risk_Allele), Other_Allele = toupper(Other_Allele))]
suz_keys <- unique(paste0(suz$Chr, ":", suz$Pos_b37))

mah <- fread(cmd = sprintf("unzip -p %s %s", shQuote(zip_f), shQuote(data_entry)),
             select = c("SNP", "Chr", "Pos", "EA", "NEA", "EAF", "Beta", "SE", "Pvalue"))
mah <- mah[SNP %in% suz_keys]
mah[, `:=`(Chr = as.integer(Chr), Pos_b37 = as.integer(Pos),
           EA = toupper(EA), NEA = toupper(NEA),
           Beta_noUKB = as.numeric(Beta), SE_noUKB = as.numeric(SE), P_noUKB = as.numeric(Pvalue))]

m_suz <- merge(suz, mah[, .(Chr, Pos_b37, EA, NEA, Beta_noUKB, SE_noUKB, P_noUKB)],
               by = c("Chr", "Pos_b37"), allow.cartesian = TRUE)
m_suz[, align := fifelse(EA == Risk_Allele & NEA == Other_Allele,  1L,
                         fifelse(EA == Other_Allele & NEA == Risk_Allele, -1L, 0L))]
m_suz <- m_suz[align != 0L]
m_suz[, `:=`(Beta_Mah_aligned = align * Beta_noUKB, F_Mah = (Beta_noUKB / SE_noUKB)^2)]
m_suz <- m_suz[order(EUR_P_T2D)][!duplicated(paste(Cluster, Index_SNV))]

prune_1mb <- function(d) {
  d <- d[EUR_P_T2D < 5e-8][order(EUR_P_T2D)]
  keep <- logical(nrow(d))
  for (i in seq_len(nrow(d))) {
    if (i == 1L) { keep[i] <- TRUE; next }
    prev <- which(keep)
    same_chr <- d$Chr[prev] == d$Chr[i]
    if (!any(same_chr) || all(abs(d$Pos_b37[prev[same_chr]] - d$Pos_b37[i]) >= 1000000L)) keep[i] <- TRUE
  }
  d[keep]
}
suz_mah_pruned <- rbindlist(lapply(split(m_suz, by = "Cluster"), prune_1mb))
fwrite(suz_mah_pruned, file.path(out_dir, "Suzuki_Clusters_Mahajan2018_noUKBB_IVs.tsv"), sep = "\t")
cat("\n=== Suzuki Clusters Mapped to Mahajan 2018b noUKBB Weights (pruned >=1Mb) ===\n")
print(suz_mah_pruned[, .(n_IVs = .N,
                         n_dir_match = sum(Beta_Mah_aligned > 0),
                         median_F_Mah = round(median(F_Mah), 1),
                         min_F_Mah = round(min(F_Mah), 1)), by = Cluster])

# 5. 打印本地结局 GWAS 与 EstBB ApoB 路径（供 Step 3 零报错直连）
cat("\n=== ~/CAD/sumstats_paths.tsv ===\n")
print(fread("~/CAD/sumstats_paths.tsv"))
cat("\n=== EstBB ApoB entry in Tambets_EstBB_249_manifest.tsv ===\n")
man <- fread("~/CAD/Tambets_EstBB_249_manifest.tsv")
print(man[apply(man, 1, function(r) any(grepl("^ApoB$|Apolipoprotein B", r, ignore.case = TRUE)))][1:min(3, .N)])