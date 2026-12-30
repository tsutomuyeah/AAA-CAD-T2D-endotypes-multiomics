library(data.table)
library(GenomicSEM)
library(LAVA, lib.loc = "~/R_LAVA_lib")

# ==================== 0. 绝对路径配置 ====================
proj_dir   <- "~/CAD"
ld_dir     <- file.path(proj_dir, "eur_w_ld_chr")
hm3_list   <- file.path(proj_dir, "w_hm3.snplist")
ref_dir    <- file.path(proj_dir, "lava_ref")
loc_file   <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
ref_prefix <- file.path(ref_dir,  "1000G_EUR")

munge_out  <- file.path(proj_dir, "munged_outcomes")
meta_hm3   <- file.path(proj_dir, "meta_eur_hm3_slim")
meta_com   <- file.path(proj_dir, "meta_eur_common_slim")
munge_meta <- file.path(proj_dir, "munged_meta_eur18")

res3a_dir  <- file.path(proj_dir, "results_phase3A_LAVA")
res3b_dir  <- file.path(proj_dir, "results_phase3B_mediation")
log_dir    <- file.path(res3b_dir, "ldsc_logs")

dir.create(munge_meta, showWarnings = FALSE, recursive = TRUE)
dir.create(res3b_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir,    showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

close_ldsc_logs <- function() {
  con_tab <- showConnections(all = FALSE)
  if (nrow(con_tab) > 0) {
    ids <- as.integer(rownames(con_tab)[grepl("_ldsc\\.log$", con_tab[, "description"])])
    for (cid in ids) try(close(getConnection(cid)), silent = TRUE)
  }
}

# ==================== 1. 匹配 18 项 Tambets_meta_EUR 精简文件与代谢物名 ====================
mf_meta <- fread(file.path(proj_dir, "Tambets_meta_EUR_249_manifest.tsv"))

f_hm3 <- sort(list.files(meta_hm3, pattern = "\\.tsv\\.gz$", full.names = TRUE))
f_com <- sort(list.files(meta_com, pattern = "\\.tsv\\.gz$", full.names = TRUE))

dt_hm3 <- data.table(hm3_path = f_hm3, study_accession = sub(".*(GCST[0-9]+).*", "\\1", basename(f_hm3)))
dt_com <- data.table(com_path = f_com, study_accession = sub(".*(GCST[0-9]+).*", "\\1", basename(f_com)))

meta18 <- merge(merge(dt_hm3, dt_com, by = "study_accession"),
                mf_meta[, .(study_accession, biomarker_id, `Biomarker name`, Group)],
                by = "study_accession")
setorder(meta18, biomarker_id)
message(sprintf("Matched %d priority Tambets_meta_EUR traits cleanly:", nrow(meta18)))
print(meta18[, .(biomarker_id, study_accession, Group)])
stopifnot(nrow(meta18) == 18L)

# ==================== 2. 批量 munge 18 项 meta_EUR_hm3 ====================
old_wd <- getwd()
setwd(munge_meta)
on.exit(setwd(old_wd), add = TRUE)

todo_m <- meta18[!file.exists(file.path(munge_meta, paste0(biomarker_id, ".sumstats.gz")))]
if (nrow(todo_m) > 0) {
  message(sprintf("Munging %d Tambets_meta_EUR traits...", nrow(todo_m)))
  munge(
    files       = todo_m$hm3_path,
    hm3         = hm3_list,
    trait.names = todo_m$biomarker_id,
    N           = NULL,      # 使用文件内逐点精确 N 列
    maf.filter  = 0.01,
    log.name    = "munge_meta_eur18"
  )
}
setwd(old_wd)

# ==================== 3. 模块 1：22 性状联合 LDSC（4 结局 + 18 meta_EUR） ====================
ldsc22_rds <- file.path(res3b_dir, "LDSC_22traits_4Outcomes_18metaEUR.rds")
out4_names <- c("AAA_AAAgen", "CAD_Aragam", "AAA_MVP", "CAD_MVP")
all22_names <- c(out4_names, meta18$biomarker_id)

if (file.exists(ldsc22_rds)) {
  ldsc22 <- readRDS(ldsc22_rds)
  message("Loaded cached 22-trait LDSC object.")
} else {
  message("\n=== Module 1: Running 22-trait joint LDSC (4 outcomes + 18 Tambets_meta_EUR) ===")
  setwd(log_dir)
  traits22 <- c(
    file.path(munge_out,  paste0(out4_names,          ".sumstats.gz")),
    file.path(munge_meta, paste0(meta18$biomarker_id, ".sumstats.gz"))
  )
  ldsc22 <- ldsc(
    traits          = traits22,
    sample.prev     = c(0.5, 0.5, 0.5, 0.5, rep(NA, 18)),
    population.prev = c(0.015, 0.060, 0.015, 0.060, rep(NA, 18)),
    ld              = ld_dir,
    wld             = ld_dir,
    trait.names     = all22_names,
    stand           = TRUE
  )
  close_ldsc_logs()
  setwd(proj_dir)
  dimnames(ldsc22$S)       <- list(all22_names, all22_names)
  dimnames(ldsc22$S_Stand) <- list(all22_names, all22_names)
  dimnames(ldsc22$I)       <- list(all22_names, all22_names)
  saveRDS(ldsc22, ldsc22_rds)
}

# 3.1 提取 18 项高功效全局 4 潜因子验证结果（Discovery 与 Zero-Overlap MVP）
subset_SV3 <- function(obj, keep3) {
  idx <- match(keep3, colnames(obj$S))
  p   <- ncol(obj$S)
  mid <- matrix(0L, p, p)
  mid[lower.tri(mid, diag = TRUE)] <- seq_len(p * (p + 1L) / 2L)
  mid[upper.tri(mid)] <- t(mid)[upper.tri(mid)]
  v_idx <- mid[idx, idx][lower.tri(mid[idx, idx], diag = TRUE)]
  list(S = obj$S[idx, idx], V = obj$V[v_idx, v_idx], I = obj$I[idx, idx])
}

latent_4f <- function(S, V, I) {
  s11 <- S[1,1]; s21 <- S[2,1]; s31 <- S[3,1]; s22 <- S[2,2]; s32 <- S[3,2]; s33 <- S[3,3]
  r12 <- s21 / sqrt(s11 * s22); r13 <- s31 / sqrt(s11 * s33); r23 <- s32 / sqrt(s22 * s33)
  d_sh <- sqrt(2 * (1 + r12)); d_dv <- sqrt(2 * (1 - r12)); den <- sqrt(1 - r12^2)

  rg_sh <- (r13 + r23) / d_sh; rg_div <- (r13 - r23) / d_dv
  rg_au <- (r13 - r12 * r23) / den; rg_cu <- (r23 - r12 * r13) / den
  diff  <- r13 - r23

  dr12 <- c(-0.5*r12/s11, 1/sqrt(s11*s22), 0, -0.5*r12/s22, 0, 0)
  dr13 <- c(-0.5*r13/s11, 0, 1/sqrt(s11*s33), 0, 0, -0.5*r13/s33)
  dr23 <- c(0, 0, 0, -0.5*r23/s22, 1/sqrt(s22*s33), -0.5*r23/s33)

  g_sh <- (dr13 + dr23) / d_sh - 0.5 * ((r13 + r23) / (d_sh * (1 + r12))) * dr12
  g_dv <- (dr13 - dr23) / d_dv + 0.5 * ((r13 - r23) / (d_dv * (1 - r12))) * dr12
  g_au <- (dr13 - r12 * dr23) / den + ((r12 * r13 - r23) / (den^3)) * dr12
  g_cu <- (dr23 - r12 * dr13) / den + ((r12 * r23 - r13) / (den^3)) * dr12
  g_df <- dr13 - dr23

  se <- function(g) sqrt(max(0, as.numeric(t(g) %*% V %*% g)))
  se_aaa <- se(dr13); se_cad <- se(dr23); se_df <- se(g_df)
  se_sh  <- se(g_sh); se_dv  <- se(g_dv); se_au <- se(g_au); se_cu <- se(g_cu)

  list(
    rg_AAA = r13, SE_AAA = se_aaa, P_AAA = 2*pnorm(-abs(r13/se_aaa)), int_AAA_M = I[3,1],
    rg_CAD = r23, SE_CAD = se_cad, P_CAD = 2*pnorm(-abs(r23/se_cad)), int_CAD_M = I[3,2],
    delta_rg = diff, SE_diff = se_df, P_diff = 2*pnorm(-abs(diff/se_df)),
    rg_Shared = rg_sh, P_Shared = 2*pnorm(-abs(rg_sh/se_sh)),
    rg_Div = rg_div, P_Div = 2*pnorm(-abs(rg_div/se_dv)),
    rg_AAA_uniq = rg_au, SE_AAA_uniq = se_au, P_AAA_uniq = 2*pnorm(-abs(rg_au/se_au)),
    rg_CAD_uniq = rg_cu, SE_CAD_uniq = se_cu, P_CAD_uniq = 2*pnorm(-abs(rg_cu/se_cu))
  )
}

val_rows <- rbindlist(lapply(list(c("AAA_AAAgen", "CAD_Aragam", "Discovery_metaEUR18"),
                                  c("AAA_MVP",    "CAD_MVP",    "ZeroOverlap_MVP_metaEUR18")), function(cfg) {
  dt <- rbindlist(lapply(meta18$biomarker_id, function(bid) {
    sv <- subset_SV3(ldsc22, c(cfg[1], cfg[2], bid))
    as.data.table(c(list(arm = cfg[3], biomarker_id = bid), latent_4f(sv$S, sv$V, sv$I)))
  }))
  dt[, `:=`(
    FDR_diff     = p.adjust(P_diff,     method = "BH"),
    FDR_AAA_uniq = p.adjust(P_AAA_uniq, method = "BH"),
    FDR_CAD_uniq = p.adjust(P_CAD_uniq, method = "BH")
  )]
  dt
}))
fwrite(val_rows, file.path(res3b_dir, "Phase3B_Global_Validation_metaEUR18_N599k.tsv"), sep = "\t")
message("Saved high-power N=599k global validation table.")

# ==================== 4. 锁定 Phase 3B 靶向区块（97 FDR<0.05 + 9 双强正交 = 106 区块） ====================
p3a <- fread(file.path(res3a_dir, "Phase3A_LAVA_AAA_vs_CAD_Merged_Summary.tsv"))
target_fdr  <- p3a[FDR_bivar < 0.05, locus]
target_orth <- p3a[p_AAA_AAAgen < 1e-15 & p_CAD_Aragam < 1e-15 & p > 0.2, locus]
target_ids  <- sort(unique(c(target_fdr, target_orth)))
message(sprintf("\nLocked %d target loci for Phase 3B local mediation (%d FDR<0.05 + %d dual-strong orthogonal).",
                length(target_ids), length(target_fdr), length(setdiff(target_orth, target_fdr))))

loci_all <- read.loci(loc_file)
loci_sub <- loci_all[loci_all$LOC %in% target_ids, ]

proj_dir   <- "~/CAD"
ref_dir    <- file.path(proj_dir, "lava_ref")
loc_file   <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
ref_prefix <- file.path(ref_dir,  "1000G_EUR")

meta_com   <- file.path(proj_dir, "meta_eur_common_slim")
res3a_dir  <- file.path(proj_dir, "results_phase3A_LAVA")
res3b_dir  <- file.path(proj_dir, "results_phase3B_mediation")
meta5_dir  <- file.path(res3b_dir, "lava_meta18_5col")
dir.create(meta5_dir, showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

# 1. 读取已保存的 22 性状 LDSC 对象与 18 项元数据
ldsc22  <- readRDS(file.path(res3b_dir, "LDSC_22traits_4Outcomes_18metaEUR.rds"))
mf_meta <- fread(file.path(proj_dir, "Tambets_meta_EUR_249_manifest.tsv"))
f_com   <- sort(list.files(meta_com, pattern = "\\.tsv\\.gz$", full.names = TRUE))
meta18  <- merge(
  data.table(com_path = f_com, study_accession = sub(".*(GCST[0-9]+).*", "\\1", basename(f_com))),
  mf_meta[, .(study_accession, biomarker_id, `Biomarker name`, Group)],
  by = "study_accession"
)
setorder(meta18, biomarker_id)

# 2. 锁定 106 个靶向区块并提取 1000G_EUR.bim 内的目标 rsID（GRCh37 精确对齐）
p3a <- fread(file.path(res3a_dir, "Phase3A_LAVA_AAA_vs_CAD_Merged_Summary.tsv"))
target_ids <- sort(unique(c(
  p3a[FDR_bivar < 0.05, locus],
  p3a[p_AAA_AAAgen < 1e-15 & p_CAD_Aragam < 1e-15 & p > 0.2, locus]
)))
loci_all <- read.loci(loc_file)
loci_sub <- loci_all[loci_all$LOC %in% target_ids, ]

bim <- fread(paste0(ref_prefix, ".bim"), header = FALSE,
             col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))
target_snps <- unique(unlist(lapply(seq_len(nrow(loci_sub)), function(k) {
  bim[CHR == loci_sub$CHR[k] & BP >= loci_sub$START[k] & BP <= loci_sub$STOP[k], SNP]
})))
message(sprintf("Extracted %s target-locus SNPs across %d blocks.", format(length(target_snps), big.mark = ","), nrow(loci_sub)))

# 3. 为 18 项高优代谢物生成标准 5 列 (SNP A1 A2 Z N) LAVA 输入文件（防 BETA/Z 双列冲突）
meta18[, lava5_path := file.path(meta5_dir, paste0(biomarker_id, ".lava.txt.gz"))]
for (i in seq_len(nrow(meta18))) {
  out_f <- meta18$lava5_path[i]
  if (!file.exists(out_f)) {
    dt <- fread(meta18$com_path[i], select = c("SNP", "A1", "A2", "Z", "N"), showProgress = FALSE)
    dt <- dt[SNP %chin% target_snps & is.finite(Z) & !duplicated(SNP)]
    fwrite(dt, out_f, sep = "\t", compress = "gzip")
  }
}
message("Prepared clean 5-column LAVA files for all 18 priority metabolites.")

# 4. 运行靶向三元条件 LAVA 偏相关（显式写 na = "NA" 修复第 3 行列数报错）
ov22 <- cov2cor(ldsc22$I)
diag(ov22) <- 1.0

run_lava_mediation_arm <- function(arm_name, aaa_phen, cad_phen, aaa_cases, aaa_ctrls, cad_cases, cad_ctrls) {
  out_univ <- file.path(res3b_dir, paste0("LAVA3B_univ_",  arm_name, ".tsv"))
  out_biv  <- file.path(res3b_dir, paste0("LAVA3B_bivar_", arm_name, ".tsv"))
  out_pcor <- file.path(res3b_dir, paste0("LAVA3B_pcor_",  arm_name, ".tsv"))
  if (file.exists(out_pcor)) {
    message("Cached Phase 3B results found for ", arm_name, " (skipping).")
    return(list(pcor = fread(out_pcor), bivar = fread(out_biv)))
  }
  
  pnames <- c(aaa_phen, cad_phen, meta18$biomarker_id)
  info_dt <- rbind(
    data.table(
      phenotype  = c(aaa_phen, cad_phen),
      cases      = c(aaa_cases, cad_cases),
      controls   = c(aaa_ctrls, cad_ctrls),
      prevalence = c(0.015, 0.060),
      filename   = file.path(res3a_dir, "lava_sumstats", paste0(c(aaa_phen, cad_phen), ".lava.txt.gz"))
    ),
    data.table(
      phenotype  = meta18$biomarker_id,
      cases      = NA_integer_,
      controls   = NA_integer_,
      prevalence = NA_real_,
      filename   = meta18$lava5_path
    )
  )
  info_f <- file.path(res3b_dir, paste0("info20_",    arm_name, ".txt"))
  ov_f   <- file.path(res3b_dir, paste0("overlap20_", arm_name, ".txt"))
  fwrite(info_dt, info_f, sep = "\t", na = "NA")
  write.table(ov22[pnames, pnames], ov_f, quote = FALSE, sep = "\t", row.names = TRUE, col.names = TRUE)
  
  message(sprintf("\n=== Running Phase 3B Targeted LAVA Mediation: %s (%d loci x 20 traits) ===",
                  arm_name, nrow(loci_sub)))
  input <- process.input(
    input.info.file     = info_f,
    sample.overlap.file = ov_f,
    ref.prefix          = ref_prefix,
    phenos              = pnames
  )
  
  u_list <- list(); b_list <- list(); p_list <- list()
  u_k <- 0L; b_k <- 0L; p_k <- 0L
  
  for (i in seq_len(nrow(loci_sub))) {
    if (i %% 20 == 0 || i == nrow(loci_sub)) {
      message(sprintf("  [%s] Target locus %d / %d (ID=%s)", arm_name, i, nrow(loci_sub), loci_sub$LOC[i]))
    }
    loc <- tryCatch(suppressWarnings(process.locus(loci_sub[i, ], input)), error = function(e) NULL)
    if (is.null(loc)) next
    if (!all(c(aaa_phen, cad_phen) %in% loc$phenos)) next
    
    meta_loc <- data.table(locus = loc$id, chr = loc$chr, start = loc$start, stop = loc$stop,
                           n.snps = loc$n.snps, n.pcs = loc$K)
    
    u_res <- tryCatch(suppressWarnings(run.univ(loc)), error = function(e) NULL)
    if (is.null(u_res) || nrow(u_res) == 0) next
    u_dt <- as.data.table(u_res)
    u_k <- u_k + 1L; u_list[[u_k]] <- cbind(meta_loc, u_dt)
    
    p_aaa <- u_dt[phen == aaa_phen, p]
    p_cad <- u_dt[phen == cad_phen, p]
    if (length(p_aaa) == 0 || length(p_cad) == 0 || is.na(p_aaa) || is.na(p_cad) || p_aaa >= 1e-4 || p_cad >= 1e-4) next
    
    b_base <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(aaa_phen, cad_phen))), error = function(e) NULL)
    if (is.null(b_base) || nrow(b_base) == 0) next
    rho_raw <- b_base$rho[1]
    p_raw   <- b_base$p[1]
    
    sig_mets <- u_dt[phen %in% meta18$biomarker_id & p < 1e-4, phen]
    if (length(sig_mets) == 0) {
      p_k <- p_k + 1L
      p_list[[p_k]] <- cbind(meta_loc, data.table(
        mediator = "NONE_SIG_METABOLITE", rho_raw = rho_raw, p_raw = p_raw,
        rho_M_AAA = NA_real_, p_M_AAA = NA_real_, rho_M_CAD = NA_real_, p_M_CAD = NA_real_,
        pcor = rho_raw, pcor_p = p_raw, delta_rho = 0, attenuation_pct = 0
      ))
      next
    }
    
    for (m_id in sig_mets) {
      bm_aaa <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(m_id, aaa_phen))), error = function(e) NULL)
      bm_cad <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(m_id, cad_phen))), error = function(e) NULL)
      
      if (!is.null(bm_aaa) && nrow(bm_aaa) > 0) {
        b_k <- b_k + 1L; b_list[[b_k]] <- cbind(meta_loc, as.data.table(bm_aaa))
      }
      if (!is.null(bm_cad) && nrow(bm_cad) > 0) {
        b_k <- b_k + 1L; b_list[[b_k]] <- cbind(meta_loc, as.data.table(bm_cad))
      }
      
      pc <- tryCatch(suppressWarnings(run.pcor(loc, target = c(aaa_phen, cad_phen), phenos = m_id)),
                     error = function(e) NULL)
      if (!is.null(pc) && nrow(pc) > 0) {
        pc_dt <- as.data.table(pc)
        pcor_val <- if ("pcor" %in% names(pc_dt)) pc_dt$pcor[1] else pc_dt$rho[1]
        pcor_p   <- pc_dt$p[1]
        r_ma <- if (!is.null(bm_aaa) && nrow(bm_aaa) > 0) bm_aaa$rho[1] else NA_real_
        p_ma <- if (!is.null(bm_aaa) && nrow(bm_aaa) > 0) bm_aaa$p[1]   else NA_real_
        r_mc <- if (!is.null(bm_cad) && nrow(bm_cad) > 0) bm_cad$rho[1] else NA_real_
        p_mc <- if (!is.null(bm_cad) && nrow(bm_cad) > 0) bm_cad$p[1]   else NA_real_
        
        att_pct <- if (is.finite(rho_raw) && abs(rho_raw) > 1e-6 && is.finite(pcor_val)) {
          100 * (abs(rho_raw) - sign(rho_raw) * pcor_val) / abs(rho_raw)
        } else NA_real_
        
        p_k <- p_k + 1L
        p_list[[p_k]] <- cbind(meta_loc, data.table(
          mediator        = m_id,
          rho_raw         = rho_raw,
          p_raw           = p_raw,
          rho_M_AAA       = r_ma,
          p_M_AAA         = p_ma,
          rho_M_CAD       = r_mc,
          p_M_CAD         = p_mc,
          pcor            = pcor_val,
          pcor_p          = pcor_p,
          delta_rho       = rho_raw - pcor_val,
          attenuation_pct = att_pct
        ))
      }
    }
  }
  
  univ_dt <- rbindlist(u_list, fill = TRUE)
  biv_dt  <- rbindlist(b_list, fill = TRUE)
  pcor_dt <- rbindlist(p_list, fill = TRUE)
  
  if (nrow(biv_dt) > 0) {
    biv_dt[, FDR_bivar := p.adjust(p, method = "BH")]
    fwrite(biv_dt[order(p)], out_biv, sep = "\t")
  }
  if (nrow(pcor_dt) > 0) {
    setorder(pcor_dt, locus, -attenuation_pct)
    fwrite(pcor_dt, out_pcor, sep = "\t")
  }
  fwrite(univ_dt, out_univ, sep = "\t")
  
  if (nrow(pcor_dt) > 0) {
    top_med <- pcor_dt[, .SD[1], by = locus]
    top_med[, locus_mechanism := fcase(
      mediator == "NONE_SIG_METABOLITE",                                           "Metabolite_Independent_Vascular",
      abs(rho_raw) >= 0.25 & is.finite(attenuation_pct) & attenuation_pct >= 50,   "Strongly_Metabolite_Mediated",
      abs(rho_raw) >= 0.25 & is.finite(attenuation_pct) & attenuation_pct >= 20,   "Partially_Metabolite_Mediated",
      default = "Metabolite_Independent_or_Residual"
    )]
    setorder(top_med, p_raw)
    fwrite(top_med, file.path(res3b_dir, paste0("LAVA3B_TopMediator_Summary_", arm_name, ".tsv")), sep = "\t")
    message(sprintf("  [%s DONE] Top mediator breakdown:", arm_name))
    print(table(top_med$locus_mechanism))
  }
  list(pcor = pcor_dt, bivar = biv_dt)
}


# 1. 确保 18 项高优代谢物的 5 列 LAVA 文件全部就绪（已生成的自动跳过）
ldsc22  <- readRDS(file.path(res3b_dir, "LDSC_22traits_4Outcomes_18metaEUR.rds"))
mf_meta <- fread(file.path(proj_dir, "Tambets_meta_EUR_249_manifest.tsv"))
f_com   <- sort(list.files(meta_com, pattern = "\\.tsv\\.gz$", full.names = TRUE))
meta18  <- merge(
  data.table(com_path = f_com, study_accession = sub(".*(GCST[0-9]+).*", "\\1", basename(f_com))),
  mf_meta[, .(study_accession, biomarker_id, `Biomarker name`, Group)],
  by = "study_accession"
)
setorder(meta18, biomarker_id)

p3a <- fread(file.path(res3a_dir, "Phase3A_LAVA_AAA_vs_CAD_Merged_Summary.tsv"))
target_ids <- sort(unique(c(
  p3a[FDR_bivar < 0.05, locus],
  p3a[p_AAA_AAAgen < 1e-15 & p_CAD_Aragam < 1e-15 & p > 0.2, locus]
)))
loci_all <- read.loci(loc_file)
loci_sub <- loci_all[loci_all$LOC %in% target_ids, ]

need_build <- !file.exists(file.path(meta5_dir, paste0(meta18$biomarker_id, ".lava.txt.gz")))
if (any(need_build)) {
  bim <- fread(paste0(ref_prefix, ".bim"), header = FALSE,
               col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))
  target_snps <- unique(unlist(lapply(seq_len(nrow(loci_sub)), function(k) {
    bim[CHR == loci_sub$CHR[k] & BP >= loci_sub$START[k] & BP <= loci_sub$STOP[k], SNP]
  })))
  for (i in which(need_build)) {
    out_f <- file.path(meta5_dir, paste0(meta18$biomarker_id[i], ".lava.txt.gz"))
    dt <- fread(meta18$com_path[i], select = c("SNP", "A1", "A2", "Z", "N"), showProgress = FALSE)
    dt <- dt[SNP %chin% target_snps & is.finite(Z) & !duplicated(SNP)]
    fwrite(dt, out_f, sep = "\t", compress = "gzip")
  }
}

# 2. 修复后的 Phase 3B 运行函数（直接拼接 5 列路径并校验文件存在）
ov22 <- cov2cor(ldsc22$I)
diag(ov22) <- 1.0

run_lava_mediation_arm <- function(arm_name, aaa_phen, cad_phen, aaa_cases, aaa_ctrls, cad_cases, cad_ctrls) {
  out_univ <- file.path(res3b_dir, paste0("LAVA3B_univ_",  arm_name, ".tsv"))
  out_biv  <- file.path(res3b_dir, paste0("LAVA3B_bivar_", arm_name, ".tsv"))
  out_pcor <- file.path(res3b_dir, paste0("LAVA3B_pcor_",  arm_name, ".tsv"))
  if (file.exists(out_pcor)) {
    message("Cached Phase 3B results found for ", arm_name, " (skipping).")
    return(list(pcor = fread(out_pcor), bivar = fread(out_biv)))
  }
  
  pnames <- c(aaa_phen, cad_phen, meta18$biomarker_id)
  info_dt <- rbind(
    data.table(
      phenotype  = c(aaa_phen, cad_phen),
      cases      = c(aaa_cases, cad_cases),
      controls   = c(aaa_ctrls, cad_ctrls),
      prevalence = c(0.015, 0.060),
      filename   = file.path(res3a_dir, "lava_sumstats", paste0(c(aaa_phen, cad_phen), ".lava.txt.gz"))
    ),
    data.table(
      phenotype  = meta18$biomarker_id,
      cases      = NA_integer_,
      controls   = NA_integer_,
      prevalence = NA_real_,
      filename   = file.path(meta5_dir, paste0(meta18$biomarker_id, ".lava.txt.gz"))
    )
  )
  stopifnot("Missing input files in info_dt" = all(file.exists(info_dt$filename)))
  
  info_f <- file.path(res3b_dir, paste0("info20_",    arm_name, ".txt"))
  ov_f   <- file.path(res3b_dir, paste0("overlap20_", arm_name, ".txt"))
  fwrite(info_dt, info_f, sep = "\t", na = "NA")
  write.table(ov22[pnames, pnames], ov_f, quote = FALSE, sep = "\t", row.names = TRUE, col.names = TRUE)
  
  message(sprintf("\n=== Running Phase 3B Targeted LAVA Mediation: %s (%d loci x 20 traits) ===",
                  arm_name, nrow(loci_sub)))
  input <- process.input(
    input.info.file     = info_f,
    sample.overlap.file = ov_f,
    ref.prefix          = ref_prefix,
    phenos              = pnames
  )
  
  u_list <- list(); b_list <- list(); p_list <- list()
  u_k <- 0L; b_k <- 0L; p_k <- 0L
  
  for (i in seq_len(nrow(loci_sub))) {
    if (i %% 20 == 0 || i == nrow(loci_sub)) {
      message(sprintf("  [%s] Target locus %d / %d (ID=%s)", arm_name, i, nrow(loci_sub), loci_sub$LOC[i]))
    }
    loc <- tryCatch(suppressWarnings(process.locus(loci_sub[i, ], input)), error = function(e) NULL)
    if (is.null(loc)) next
    if (!all(c(aaa_phen, cad_phen) %in% loc$phenos)) next
    
    meta_loc <- data.table(locus = loc$id, chr = loc$chr, start = loc$start, stop = loc$stop,
                           n.snps = loc$n.snps, n.pcs = loc$K)
    
    u_res <- tryCatch(suppressWarnings(run.univ(loc)), error = function(e) NULL)
    if (is.null(u_res) || nrow(u_res) == 0) next
    u_dt <- as.data.table(u_res)
    u_k <- u_k + 1L; u_list[[u_k]] <- cbind(meta_loc, u_dt)
    
    p_aaa <- u_dt[phen == aaa_phen, p]
    p_cad <- u_dt[phen == cad_phen, p]
    if (length(p_aaa) == 0 || length(p_cad) == 0 || is.na(p_aaa) || is.na(p_cad) || p_aaa >= 1e-4 || p_cad >= 1e-4) next
    
    b_base <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(aaa_phen, cad_phen))), error = function(e) NULL)
    if (is.null(b_base) || nrow(b_base) == 0) next
    rho_raw <- b_base$rho[1]
    p_raw   <- b_base$p[1]
    
    sig_mets <- u_dt[phen %in% meta18$biomarker_id & p < 1e-4, phen]
    if (length(sig_mets) == 0) {
      p_k <- p_k + 1L
      p_list[[p_k]] <- cbind(meta_loc, data.table(
        mediator = "NONE_SIG_METABOLITE", rho_raw = rho_raw, p_raw = p_raw,
        rho_M_AAA = NA_real_, p_M_AAA = NA_real_, rho_M_CAD = NA_real_, p_M_CAD = NA_real_,
        pcor = rho_raw, pcor_p = p_raw, delta_rho = 0, attenuation_pct = 0
      ))
      next
    }
    
    for (m_id in sig_mets) {
      bm_aaa <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(m_id, aaa_phen))), error = function(e) NULL)
      bm_cad <- tryCatch(suppressWarnings(run.bivar(loc, phenos = c(m_id, cad_phen))), error = function(e) NULL)
      
      if (!is.null(bm_aaa) && nrow(bm_aaa) > 0) {
        b_k <- b_k + 1L; b_list[[b_k]] <- cbind(meta_loc, as.data.table(bm_aaa))
      }
      if (!is.null(bm_cad) && nrow(bm_cad) > 0) {
        b_k <- b_k + 1L; b_list[[b_k]] <- cbind(meta_loc, as.data.table(bm_cad))
      }
      
      pc <- tryCatch(suppressWarnings(run.pcor(loc, target = c(aaa_phen, cad_phen), phenos = m_id)),
                     error = function(e) NULL)
      if (!is.null(pc) && nrow(pc) > 0) {
        pc_dt <- as.data.table(pc)
        pcor_val <- if ("pcor" %in% names(pc_dt)) pc_dt$pcor[1] else pc_dt$rho[1]
        pcor_p   <- pc_dt$p[1]
        r_ma <- if (!is.null(bm_aaa) && nrow(bm_aaa) > 0) bm_aaa$rho[1] else NA_real_
        p_ma <- if (!is.null(bm_aaa) && nrow(bm_aaa) > 0) bm_aaa$p[1]   else NA_real_
        r_mc <- if (!is.null(bm_cad) && nrow(bm_cad) > 0) bm_cad$rho[1] else NA_real_
        p_mc <- if (!is.null(bm_cad) && nrow(bm_cad) > 0) bm_cad$p[1]   else NA_real_
        
        att_pct <- if (is.finite(rho_raw) && abs(rho_raw) > 1e-6 && is.finite(pcor_val)) {
          100 * (abs(rho_raw) - sign(rho_raw) * pcor_val) / abs(rho_raw)
        } else NA_real_
        
        p_k <- p_k + 1L
        p_list[[p_k]] <- cbind(meta_loc, data.table(
          mediator        = m_id,
          rho_raw         = rho_raw,
          p_raw           = p_raw,
          rho_M_AAA       = r_ma,
          p_M_AAA         = p_ma,
          rho_M_CAD       = r_mc,
          p_M_CAD         = p_mc,
          pcor            = pcor_val,
          pcor_p          = pcor_p,
          delta_rho       = rho_raw - pcor_val,
          attenuation_pct = att_pct
        ))
      }
    }
  }
  
  univ_dt <- rbindlist(u_list, fill = TRUE)
  biv_dt  <- rbindlist(b_list, fill = TRUE)
  pcor_dt <- rbindlist(p_list, fill = TRUE)
  
  if (nrow(biv_dt) > 0) {
    biv_dt[, FDR_bivar := p.adjust(p, method = "BH")]
    fwrite(biv_dt[order(p)], out_biv, sep = "\t")
  }
  if (nrow(pcor_dt) > 0) {
    setorder(pcor_dt, locus, -attenuation_pct)
    fwrite(pcor_dt, out_pcor, sep = "\t")
  }
  fwrite(univ_dt, out_univ, sep = "\t")
  
  if (nrow(pcor_dt) > 0) {
    top_med <- pcor_dt[, .SD[1], by = locus]
    top_med[, locus_mechanism := fcase(
      mediator == "NONE_SIG_METABOLITE",                                           "Metabolite_Independent_Vascular",
      abs(rho_raw) >= 0.25 & is.finite(attenuation_pct) & attenuation_pct >= 50,   "Strongly_Metabolite_Mediated",
      abs(rho_raw) >= 0.25 & is.finite(attenuation_pct) & attenuation_pct >= 20,   "Partially_Metabolite_Mediated",
      default = "Metabolite_Independent_or_Residual"
    )]
    setorder(top_med, p_raw)
    fwrite(top_med, file.path(res3b_dir, paste0("LAVA3B_TopMediator_Summary_", arm_name, ".tsv")), sep = "\t")
    message(sprintf("  [%s DONE] Top mediator breakdown:", arm_name))
    print(table(top_med$locus_mechanism))
  }
  list(pcor = pcor_dt, bivar = biv_dt)
}

# 3. 正式运行主发现臂与零重叠 MVP 复现臂
res3b_disc <- run_lava_mediation_arm(
  "Discovery_metaEUR18", "AAA_AAAgen", "CAD_Aragam",
  39221L, 1086107L, 181522L, 984168L
)

res3b_mvp <- run_lava_mediation_arm(
  "ZeroOverlap_MVP_metaEUR18", "AAA_MVP", "CAD_MVP",
  16289L, 427111L, 124302L, 300039L
)

message("\n=== Phase 3B Complete! ===")
