library(data.table)
library(GenomicSEM)

# ==================== 0. 路径配置（与截图目录一致） ====================
proj_dir   <- "."  # 请先 setwd() 到截图所示文件夹，或改为绝对路径如 "~/AAA_CAD_project"
hm3_list   <- file.path(proj_dir, "w_hm3.snplist")
ld_dir     <- file.path(proj_dir, "eur_w_ld_chr")
munge_est  <- file.path(proj_dir, "munged_estbb")
out_hm3    <- file.path(proj_dir, "outcomes_hm3")
munge_out  <- file.path(proj_dir, "munged_outcomes")
res_dir    <- file.path(proj_dir, "results_phase1")

dir.create(out_hm3,   showWarnings = FALSE, recursive = TRUE)
dir.create(munge_out, showWarnings = FALSE, recursive = TRUE)
dir.create(res_dir,   showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

# ==================== 1. 构建 GRCh37 HapMap3 映射表（专供 meta-AAAgen） ====================
hm3_ref <- fread(hm3_list)
setnames(hm3_ref, 1:3, c("SNP", "A1_hm3", "A2_hm3"))
hm3_snps <- unique(hm3_ref$SNP)

comp_base <- function(x) chartr("ACGT", "TGCA", toupper(x))
alleles_match <- function(a1, a2, r1, r2) {
  a1 <- toupper(a1); a2 <- toupper(a2); r1 <- toupper(r1); r2 <- toupper(r2)
  direct <- (a1 == r1 & a2 == r2) | (a1 == r2 & a2 == r1)
  c1 <- comp_base(a1); c2 <- comp_base(a2)
  comp   <- (c1 == r1 & c2 == r2) | (c1 == r2 & c2 == r1)
  direct | comp
}

build_hg19_hm3_map <- function() {
  ld_dt <- rbindlist(lapply(file.path(ld_dir, paste0(1:22, ".l2.ldscore.gz")),
                            fread, select = c("CHR", "SNP", "BP")))
  m <- merge(ld_dt, hm3_ref, by = "SNP")
  m <- m[!duplicated(paste(CHR, BP, sep = ":"))]
  setkey(m, CHR, BP)
  m
}

# ==================== 2. 标准化 7 个结局文件到 HapMap3 ====================
# 2.1 meta-AAAgen (GRCh37 / hg19, 无 rsid)
prep_aaagen <- function(in_f, out_f) {
  if (file.exists(out_f)) return(invisible(NULL))
  message("Standardizing meta-AAAgen (hg19 -> HapMap3 rsID)...")
  hg19_map <- build_hg19_hm3_map()
  dt <- fread(in_f, select = c("chr", "pos", "ref", "alt", "N", "AF", "Effectsize", "Effectsize_SD", "pvalue"))
  setnames(dt,
           c("chr", "pos", "ref", "alt", "N", "AF", "Effectsize", "Effectsize_SD", "pvalue"),
           c("CHR", "BP", "A2", "A1", "N_tot", "EAF", "BETA", "SE", "P"))
  dt <- merge(dt, hg19_map, by = c("CHR", "BP"))
  dt <- dt[alleles_match(A1, A2, A1_hm3, A2_hm3)]
  dt <- dt[is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P) & P > 0 & !duplicated(SNP)]
  neff_max <- 4 / (1 / 39221 + 1 / 1086107)
  n_max_obs <- max(1125328, quantile(dt$N_tot, 0.99, na.rm = TRUE))
  dt[, N := pmin(N_tot * (neff_max / n_max_obs), neff_max)]
  out <- dt[, .(SNP, CHR, BP, A1 = toupper(A1), A2 = toupper(A2), EAF, BETA, SE, P, N)]
  fwrite(out, out_f, sep = "\t", compress = "gzip")
  message(sprintf("  AAA_AAAgen kept %s HapMap3 SNPs (median Neff = %.0f)",
                  format(nrow(out), big.mark = ","), median(out$N)))
}

# 2.2 MVP EUR (OR + CI -> BETA/SE, per-SNP exact Neff)
prep_mvp <- function(in_f, out_f, label) {
  if (file.exists(out_f)) return(invisible(NULL))
  message("Standardizing ", label, " (MVP OR -> BETA/SE)...")
  dt <- fread(in_f,
              select = c("rsid", "chromosome", "base_pair_location", "effect_allele", "other_allele",
                         "effect_allele_frequency", "odds_ratio", "ci_lower", "ci_upper", "p_value",
                         "num_cases", "num_controls", "r2"),
              na.strings = c("NA", "#NA", "", "NaN"))
  dt <- dt[rsid %chin% hm3_snps]
  dt <- dt[is.finite(odds_ratio) & odds_ratio > 0 & is.finite(p_value) & p_value > 0 &
             (is.na(r2) | r2 >= 0.6)]
  dt[, BETA := log(odds_ratio)]
  z975 <- qnorm(0.975)
  dt[, SE := fifelse(is.finite(ci_upper) & is.finite(ci_lower) & ci_upper > ci_lower & ci_lower > 0,
                     (log(ci_upper) - log(ci_lower)) / (2 * z975),
                     abs(BETA) / abs(qnorm(pmax(p_value, 1e-300) / 2)))]
  dt[, N := 4 / (1 / num_cases + 1 / num_controls)]
  dt <- dt[is.finite(BETA) & is.finite(SE) & SE > 0 & !duplicated(rsid)]
  out <- dt[, .(SNP = rsid, CHR = chromosome, BP = base_pair_location,
                A1 = toupper(effect_allele), A2 = toupper(other_allele),
                EAF = effect_allele_frequency, BETA, SE, P = p_value, N)]
  fwrite(out, out_f, sep = "\t", compress = "gzip")
  message(sprintf("  %s kept %s HapMap3 SNPs (median Neff = %.0f)",
                  label, format(nrow(out), big.mark = ","), median(out$N)))
}

# 2.3 FinnGen R13 (alt=A1, ref=A2, 处理多 rsids, 精确或稳健反推 Neff)
prep_finngen <- function(in_f, out_f, label, known_neff = NA_real_) {
  if (file.exists(out_f)) return(invisible(NULL))
  message("Standardizing ", label, " (FinnGen R13)...")
  dt <- fread(in_f, select = c("#chrom", "pos", "ref", "alt", "rsids", "pval", "beta", "sebeta", "af_alt"))
  setnames(dt, "#chrom", "CHR")
  # 先直接匹配单 rsID，再拯救含逗号的多重 rsids
  dt[, SNP := fifelse(rsids %chin% hm3_snps, rsids, NA_character_)]
  multi_idx <- which(is.na(dt$SNP) & grepl(",", dt$rsids, fixed = TRUE))
  if (length(multi_idx) > 0) {
    sp <- strsplit(dt$rsids[multi_idx], ",", fixed = TRUE)
    rescued <- vapply(sp, function(v) {
      hit <- v[v %chin% hm3_snps]
      if (length(hit) > 0) hit[1] else NA_character_
    }, character(1))
    dt$SNP[multi_idx] <- rescued
  }
  dt <- dt[!is.na(SNP) & is.finite(beta) & is.finite(sebeta) & sebeta > 0 & is.finite(pval) & pval > 0]
  dt <- dt[!duplicated(SNP)]
  neff_est <- median(dt[af_alt >= 0.20 & af_alt <= 0.50, 2 / (sebeta^2 * af_alt * (1 - af_alt))], na.rm = TRUE)
  neff_use <- if (is.finite(known_neff)) known_neff else neff_est
  message(sprintf("  %s kept %s HapMap3 SNPs (SE-implied Neff = %.0f; using Neff = %.0f)",
                  label, format(nrow(dt), big.mark = ","), neff_est, neff_use))
  out <- dt[, .(SNP, CHR, BP = pos, A1 = toupper(alt), A2 = toupper(ref),
                EAF = af_alt, BETA = beta, SE = sebeta, P = pval, N = neff_use)]
  fwrite(out, out_f, sep = "\t", compress = "gzip")
}

# 2.4 Aragam EUR CAD (GCST90132314.h.tsv.gz, harmonized)
prep_aragam <- function(in_f, out_f) {
  if (file.exists(out_f)) return(invisible(NULL))
  message("Standardizing CAD_Aragam (GCST90132314.h.tsv.gz)...")
  hdr <- names(fread(in_f, nrows = 0))
  pick <- function(cands) intersect(cands, hdr)[1]
  c_snp  <- pick(c("hm_rsid", "rsid", "SNP"))
  c_chr  <- pick(c("hm_chrom", "chromosome", "CHR"))
  c_pos  <- pick(c("hm_pos", "base_pair_location", "BP"))
  c_a1   <- pick(c("hm_effect_allele", "effect_allele", "A1"))
  c_a2   <- pick(c("hm_other_allele", "other_allele", "A2"))
  c_eaf  <- pick(c("hm_effect_allele_frequency", "effect_allele_frequency", "EAF"))
  c_beta <- pick(c("hm_beta", "beta", "BETA"))
  c_se   <- pick(c("standard_error", "SE"))
  c_p    <- pick(c("p_value", "P"))
  old_cols <- c(c_snp, c_chr, c_pos, c_a1, c_a2, c_eaf, c_beta, c_se, c_p)
  new_cols <- c("SNP", "CHR", "BP", "A1", "A2", "EAF", "BETA", "SE", "P")
  keep <- !is.na(old_cols)
  dt <- fread(in_f, select = old_cols[keep], na.strings = c("NA", "#NA", "", "NaN"))
  setnames(dt, old_cols[keep], new_cols[keep])
  if (!("EAF" %in% names(dt))) dt[, EAF := NA_real_]
  dt <- dt[SNP %chin% hm3_snps & is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P) & P > 0]
  dt <- dt[!duplicated(SNP)]
  neff_cad <- 4 / (1 / 181522 + 1 / 984168)  # 613,021.1
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2), N = neff_cad)]
  fwrite(dt[, .(SNP, CHR, BP, A1, A2, EAF, BETA, SE, P, N)], out_f, sep = "\t", compress = "gzip")
  message(sprintf("  CAD_Aragam kept %s HapMap3 SNPs (Neff = %.0f)", format(nrow(dt), big.mark = ","), neff_cad))
}

# 执行 7 个结局预处理
prep_aaagen(file.path(proj_dir, "meta-AAAgen-final-sumstat.txt.gz"), file.path(out_hm3, "AAA_AAAgen_hm3.tsv.gz"))
prep_mvp(file.path(proj_dir, "GCST90475994.tsv.gz"),                 file.path(out_hm3, "AAA_MVP_hm3.tsv.gz"), "AAA_MVP")
prep_finngen(file.path(proj_dir, "finngen_R13_I9_ABAORTANEUR.gz"),   file.path(out_hm3, "AAA_FinnGen_hm3.tsv.gz"), "AAA_FinnGen")
prep_aragam(file.path(proj_dir, "GCST90132314.h.tsv.gz"),            file.path(out_hm3, "CAD_Aragam_hm3.tsv.gz"))
prep_mvp(file.path(proj_dir, "GCST90475936.tsv.gz"),                 file.path(out_hm3, "CAD_MVP_hm3.tsv.gz"), "CAD_MVP")
prep_finngen(file.path(proj_dir, "finngen_R13_I9_CORATHER.gz"),      file.path(out_hm3, "CAD_FinnGen_hm3.tsv.gz"), "CAD_FinnGen",
             known_neff = 4 / (1 / 67091 + 1 / 396043))
prep_finngen(file.path(proj_dir, "finngen_R13_I9_THAORTANEUR.gz"),   file.path(out_hm3, "TAA_FinnGen_hm3.tsv.gz"), "TAA_FinnGen")

# ==================== 3. 对 7 个结局运行 GenomicSEM::munge() ====================
outcome_names <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen", "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
pop_prevs     <- c(0.015,        0.015,     0.015,         0.060,        0.060,     0.060,         0.005)

old_wd <- getwd()
setwd(munge_out)
on.exit(setwd(old_wd), add = TRUE)

todo_out <- outcome_names[!file.exists(file.path(munge_out, paste0(outcome_names, ".sumstats.gz")))]
if (length(todo_out) > 0) {
  munge(
    files       = file.path(out_hm3, paste0(todo_out, "_hm3.tsv.gz")),
    hm3         = hm3_list,
    trait.names = todo_out,
    N           = NULL,      # 直接读取文件内精确逐点 Neff 列
    maf.filter  = 0.01,
    log.name    = "munge_outcomes"
  )
}
setwd(old_wd)

library(data.table)
library(GenomicSEM)

# 1. 统一使用绝对路径（彻底杜绝 setwd 导致相对路径失效）
proj_dir  <- "~/CAD"
ld_dir    <- file.path(proj_dir, "eur_w_ld_chr")
munge_est <- file.path(proj_dir, "munged_estbb")
munge_out <- file.path(proj_dir, "munged_outcomes")
res_dir   <- file.path(proj_dir, "results_phase1")
log_dir   <- file.path(res_dir,  "ldsc_logs")

dir.create(munge_out, showWarnings = FALSE, recursive = TRUE)
dir.create(res_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir,   showWarnings = FALSE, recursive = TRUE)

outcome_names <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
                   "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
pop_prevs     <- c(0.015, 0.015, 0.015, 0.060, 0.060, 0.060, 0.005)

# 2. 将根目录已生成的 7 个 .sumstats.gz 移入 munged_outcomes/
root_ss <- file.path(proj_dir, paste0(outcome_names, ".sumstats.gz"))
dest_ss <- file.path(munge_out, paste0(outcome_names, ".sumstats.gz"))
to_move <- file.exists(root_ss) & !file.exists(dest_ss)
if (any(to_move)) {
  file.rename(root_ss[to_move], dest_ss[to_move])
}
# 顺手把根目录的 munge / ldsc 日志移到 ldsc_logs 保持整洁
old_logs <- list.files(proj_dir, pattern = "_(munge|ldsc)\\.log$", full.names = TRUE)
if (length(old_logs) > 0) file.rename(old_logs, file.path(log_dir, basename(old_logs)))

stopifnot(all(file.exists(dest_ss)))
message("All 7 munged outcome files verified in: ", munge_out)

# 3. 切入日志目录运行第 4 步（7 x 7 结局间 LDSC），所有输入均为绝对路径
setwd(log_dir)
on.exit(setwd(proj_dir), add = TRUE)

message("\nRunning 7 x 7 Outcome LDSC matrix...")
out_ldsc <- ldsc(
  traits          = dest_ss,
  sample.prev     = rep(0.5, length(outcome_names)),
  population.prev = pop_prevs,
  ld              = ld_dir,
  wld             = ld_dir,
  trait.names     = outcome_names,
  stand           = TRUE
)
saveRDS(out_ldsc, file.path(res_dir, "Outcome_7x7_LDSC.rds"))
outcome_names <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
                   "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")

# 1. 直接读取已保存的 7 x 7 LDSC 结果，补齐行列名并导出
out_ldsc <- readRDS(file.path(res_dir, "Outcome_7x7_LDSC.rds"))
dimnames(out_ldsc$S_Stand) <- list(outcome_names, outcome_names)
dimnames(out_ldsc$I)       <- list(outcome_names, outcome_names)

fwrite(data.table(Trait = outcome_names, as.data.table(out_ldsc$S_Stand)),
       file.path(res_dir, "Outcome_7x7_rg_matrix.tsv"), sep = "\t")
fwrite(data.table(Trait = outcome_names, as.data.table(out_ldsc$I)),
       file.path(res_dir, "Outcome_7x7_intercept_matrix.tsv"), sep = "\t")
print(round(out_ldsc$S_Stand, 3))

# 2. 清理 GenomicSEM 残留 log 文件连接的小工具（防 300+ 次循环触及 128 连接上限）
close_ldsc_logs <- function() {
  con_tab <- showConnections(all = FALSE)
  if (nrow(con_tab) > 0) {
    ids <- as.integer(rownames(con_tab)[grepl("_ldsc\\.log$", con_tab[, "description"])])
    for (cid in ids) try(close(getConnection(cid)), silent = TRUE)
  }
}

# 3. 3 性状联合 LDSC + Delta 法检验 rg(AAA,M) vs rg(CAD,M)
delta_test_3trait <- function(ldsc_obj) {
  S <- ldsc_obj$S; V <- ldsc_obj$V; I <- ldsc_obj$I
  s11 <- S[1, 1]; s22 <- S[2, 2]; s33 <- S[3, 3]
  s31 <- S[3, 1]; s32 <- S[3, 2]
  rg_aaa <- s31 / sqrt(s11 * s33)
  rg_cad <- s32 / sqrt(s22 * s33)
  diff   <- rg_aaa - rg_cad
  
  g1 <- c(-0.5 * rg_aaa / s11, 0, 1 / sqrt(s11 * s33), 0, 0, -0.5 * rg_aaa / s33)
  g2 <- c(0, 0, 0, -0.5 * rg_cad / s22, 1 / sqrt(s22 * s33), -0.5 * rg_cad / s33)
  gd <- g1 - g2
  
  se_aaa  <- sqrt(max(0, as.numeric(t(g1) %*% V %*% g1)))
  se_cad  <- sqrt(max(0, as.numeric(t(g2) %*% V %*% g2)))
  se_diff <- sqrt(max(0, as.numeric(t(gd) %*% V %*% gd)))
  
  list(
    rg_AAA = rg_aaa, SE_AAA = se_aaa, P_AAA = 2 * pnorm(-abs(rg_aaa / se_aaa)), int_AAA_M = I[3, 1],
    rg_CAD = rg_cad, SE_CAD = se_cad, P_CAD = 2 * pnorm(-abs(rg_cad / se_cad)), int_CAD_M = I[3, 2],
    delta_rg = diff, SE_diff = se_diff, Z_diff = diff / se_diff, P_diff = 2 * pnorm(-abs(diff / se_diff)),
    h2_M = s33
  )
}

run_pair_scan <- function(aaa_name, cad_name, trait_ids, out_tsv) {
  done_dt  <- if (file.exists(out_tsv)) fread(out_tsv) else data.table()
  done_ids <- if (nrow(done_dt) > 0) done_dt$biomarker_id else character()
  todo_ids <- setdiff(trait_ids, done_ids)
  message(sprintf("\nScanning [%s vs %s]: %d to run (%d already cached)...",
                  aaa_name, cad_name, length(todo_ids), length(done_ids)))
  
  f_aaa <- file.path(munge_out, paste0(aaa_name, ".sumstats.gz"))
  f_cad <- file.path(munge_out, paste0(cad_name, ".sumstats.gz"))
  rows  <- list()
  
  for (k in seq_along(todo_ids)) {
    bid <- todo_ids[k]
    f_m <- file.path(munge_est, paste0(bid, ".sumstats.gz"))
    res <- tryCatch({
      invisible(capture.output(
        obj <- ldsc(
          traits          = c(f_aaa, f_cad, f_m),
          sample.prev     = c(0.5, 0.5, NA),
          population.prev = c(0.015, 0.060, NA),
          ld              = ld_dir,
          wld             = ld_dir,
          trait.names     = c("AAA", "CAD", bid),
          stand           = FALSE
        )
      ))
      as.data.table(c(list(biomarker_id = bid, AAA_cohort = aaa_name, CAD_cohort = cad_name),
                      delta_test_3trait(obj)))
    }, error = function(e) {
      data.table(biomarker_id = bid, AAA_cohort = aaa_name, CAD_cohort = cad_name,
                 rg_AAA = NA_real_, SE_AAA = NA_real_, P_AAA = NA_real_, int_AAA_M = NA_real_,
                 rg_CAD = NA_real_, SE_CAD = NA_real_, P_CAD = NA_real_, int_CAD_M = NA_real_,
                 delta_rg = NA_real_, SE_diff = NA_real_, Z_diff = NA_real_, P_diff = NA_real_, h2_M = NA_real_)
    })
    close_ldsc_logs()
    rows[[length(rows) + 1L]] <- res
    if (k %% 25 == 0 || k == length(todo_ids)) {
      done_dt <- rbindlist(c(list(done_dt), rows), fill = TRUE)
      fwrite(done_dt, out_tsv, sep = "\t")
      rows <- list()
      gc(FALSE)
      message(sprintf("  Progress [%s vs %s]: %d / %d saved.", aaa_name, cad_name, k, length(todo_ids)))
    }
  }
  final_dt <- fread(out_tsv)
  final_dt[, `:=`(
    FDR_AAA  = p.adjust(P_AAA,  method = "BH"),
    FDR_CAD  = p.adjust(P_CAD,  method = "BH"),
    FDR_diff = p.adjust(P_diff, method = "BH")
  )]
  fwrite(final_dt[order(P_diff)], out_tsv, sep = "\t")
  final_dt
}

setwd(log_dir)
on.exit(setwd(proj_dir), add = TRUE)

annot_all <- fread(file.path(proj_dir, "Tambets_EstBB_249_manifest.tsv"))
core_45   <- fread(file.path(res_dir,  "EstBB_core_dimensions_selected.tsv"))

# 4. 主发现全量 249 项扫描
res_disc <- run_pair_scan(
  "AAA_AAAgen", "CAD_Aragam", annot_all$biomarker_id,
  file.path(res_dir, "Phase1_LDSC_AAAgen_vs_Aragam_EstBB249.tsv")
)
res_disc_full <- merge(res_disc, annot_all[, .(biomarker_id, `Biomarker name`, Group, Subgroup, is_core_81)],
                       by = "biomarker_id", all.x = TRUE)
res_disc_full[, is_core_45 := biomarker_id %in% core_45$biomarker_id]
fwrite(res_disc_full[order(P_diff)],
       file.path(res_dir, "Phase1_LDSC_AAAgen_vs_Aragam_EstBB249_annotated.tsv"), sep = "\t")

# 5. 零 UKB 重叠独立复现（45 核心维度）
res_mvp <- run_pair_scan(
  "AAA_MVP", "CAD_MVP", core_45$biomarker_id,
  file.path(res_dir, "Phase1_LDSC_MVP_ZeroOverlap_Core45.tsv")
)
res_fg <- run_pair_scan(
  "AAA_FinnGen", "CAD_FinnGen", core_45$biomarker_id,
  file.path(res_dir, "Phase1_LDSC_FinnGen_ZeroOverlap_Core45.tsv")
)

setwd(proj_dir)
message("\n=== Phase 1 Global LDSC & Divergence Scan Complete! ===")