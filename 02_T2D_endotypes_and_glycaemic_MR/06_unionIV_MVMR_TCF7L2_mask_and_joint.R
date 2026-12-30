library(data.table)

raw_dir   <- "~/CAD/raw"
p0_dir    <- path.expand("~/slsdsc_work/p0_results")
out_dir   <- file.path(p0_dir, "glycemic_ext")
plink_dir <- path.expand("~/slsdsc_work/ref/1000G_EUR_Phase3_plink")
plink_bin <- path.expand("~/slsdsc_work/plink2_mac_arm64_20261107/plink2")

path_dt   <- fread(file.path(out_dir, "Detected_Outcome_GWAS_Paths.tsv"))
outcome_paths <- setNames(path_dt$Path, path_dt$Outcome)
cov_dt    <- fread(file.path(out_dir, "Detected_Covariate_GWAS_Paths.tsv"))
cov_paths <- setNames(cov_dt$Path, cov_dt$Covariate)

if (!exists("bim_full")) {
  bim_full <- rbindlist(lapply(1:22, function(chr) {
    fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)),
          header = FALSE, col.names = c("CHR", "SNP_1kg", "CM", "BP", "A1_ref", "A2_ref"))[, .(
            CHR = as.integer(CHR), BP = as.integer(BP), SNP_1kg)]
  }))
}
bim_pos <- bim_full[!duplicated(paste(CHR, BP))]

suz_all     <- fread(file.path(p0_dir, "Suzuki2024_T2D_8Clusters_EUR_IVs.tsv"))
suz_all[, `:=`(Chr = as.integer(Chr), Pos_b37 = as.integer(Pos_b37))]
suz_mah_all <- fread(file.path(out_dir, "Suzuki_Mahajan2018_noUKBB_Clumped_IVs.tsv"))

# 若内存中已有 cov_ivs_list / cov_stats / t2d_pool / out_mvmr 则直接复用，否则自动重载
stopifnot(exists("cov_ivs_list"), exists("cov_stats"), exists("t2d_pool"), exists("out_mvmr"), exists("union_pos_dt"))

is_pal <- function(a1, a2) (a1=="A"&a2=="T")|(a1=="T"&a2=="A")|(a1=="C"&a2=="G")|(a1=="G"&a2=="C")

align_to_ref <- function(ref_dt, add_dt, pfx) {
  add_sub <- add_dt[, .(SNP, EA_add = EA, NEA_add = NEA, BETA_add = BETA, SE_add = SE)]
  m <- merge(ref_dt, add_sub, by = "SNP")
  m[, al := fifelse(EA == EA_add & NEA == NEA_add, 1L, fifelse(EA == NEA_add & NEA == EA_add, -1L, 0L))]
  m <- m[al != 0L & !is_pal(EA, NEA)]
  m[, (paste0("b_", pfx))  := al * BETA_add]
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
  list(n_ivs = L, K = K, beta1 = beta_hat[1], se1 = se_hat[1], p1 = 2 * pnorm(-abs(beta_hat[1] / se_hat[1])),
       F_cond_cluster = F_cond[1], F_cond_cov_min = min(F_cond[-1]), Q_A = Q_A, Q_A_p = Q_A_p)
}

prune_union_1mb <- function(snps_pri, snps_sec, excl_tcf7l2 = FALSE) {
  d <- union_pos_dt[SNP %in% unique(c(snps_pri, snps_sec))]
  # 修复 1：若为 Excl_TCF7L2，彻底屏蔽整个 10q25 TCF7L2 窗口（包括协变量带入的 SNP）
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

# 辅助函数：剔除落入“其他 T2D 分簇 +-500kb”内的协变量 IV，避免偷渡其他 T2D 亚型信号
filter_cov_snps_other_clusters <- function(sec_snps, current_cluster) {
  if (current_cluster == "All_T2D_Pooled") return(sec_snps)
  other_suz <- suz_all[Cluster != current_cluster, .(CHR = Chr, START = pmax(1L, Pos_b37 - 500000L), STOP = Pos_b37 + 500000L)]
  setkey(other_suz, CHR, START, STOP)
  sec_pos <- union_pos_dt[SNP %in% sec_snps, .(SNP, CHR, START = BP, STOP = BP)]
  ov <- foverlaps(sec_pos, other_suz, by.x = c("CHR", "START", "STOP"), nomatch = 0L)
  setdiff(sec_snps, unique(ov$SNP))
}

target_clusters <- c("Beta cell +PI", "Beta cell -PI", "Residual glycaemic",
                     "Metabolic syndrome", "Body fat", "Obesity", "Lipodystrophy", "All_T2D_Pooled")
arms_cfg <- list(Discovery = c(AAA = "AAA_Disc", CAD = "CAD_Disc"),
                 MVP_EUR   = c(AAA = "AAA_MVP",  CAD = "CAD_MVP"),
                 FinnGen   = c(AAA = "AAA_FG",   CAD = "CAD_FG"))

# 修复 2：拆掉共线 Joint_All，改为无共线的 Joint_BMI_ApoB_DBP 和 Joint_BMI_ApoB_SBP
cov_models <- list(
  BMI  = "BMI",
  ApoB = "ApoB",
  DBP  = "DBP",
  SBP  = "SBP",
  Joint_BMI_ApoB_DBP = c("BMI", "ApoB", "DBP"),
  Joint_BMI_ApoB_SBP = c("BMI", "ApoB", "SBP")
)

mvmr_clean <- list()
for (cl_nm in target_clusters) {
  subsets <- if (cl_nm == "Beta cell +PI") c("Full", "Excl_TCF7L2") else "Full"
  for (ss in subsets) {
    excl_tcf <- (ss == "Excl_TCF7L2")
    cl_d <- suz_mah_all[Cluster == cl_nm]
    if (excl_tcf) cl_d <- cl_d[!(Chr == 10L & Pos_b37 >= 114000000L & Pos_b37 <= 115500000L)]
    cl_snps <- unique(cl_d$Index_SNV)
    cl_ref <- cl_d[, .(SNP = Index_SNV, EA = Risk_Allele, NEA = Other_Allele,
                       BETA = as.numeric(EUR_Beta_T2D), SE = as.numeric(EUR_SE_T2D),
                       P = as.numeric(EUR_P_T2D), EAF = as.numeric(EUR_EAF))][is.finite(BETA) & SE > 0][!duplicated(SNP)]
    for (m_nm in names(cov_models)) {
      c_vec <- cov_models[[m_nm]]
      sec_raw <- unique(unlist(lapply(c_vec, function(cn) cov_ivs_list[[cn]]$SNP)))
      # 剔除落入其他 7 个 T2D 分簇 +-500kb 内的协变量 IV
      sec_clean <- filter_cov_snps_other_clusters(sec_raw, cl_nm)
      use_snps <- prune_union_1mb(cl_snps, sec_clean, excl_tcf7l2 = excl_tcf)
      t2d_base <- rbindlist(list(cl_ref[SNP %in% use_snps], t2d_pool[SNP %in% setdiff(use_snps, cl_ref$SNP)]), fill = TRUE)
      t2d_base <- t2d_base[is.finite(BETA) & SE > 0][!duplicated(SNP)]
      dat <- copy(t2d_base[, .(SNP, EA, NEA, b_T2D = BETA, se_T2D = SE)])
      for (cn in c_vec) dat <- align_to_ref(dat, cov_stats[[cn]], cn)
      if (nrow(dat) <= length(c_vec) + 2L) next
      for (an in names(arms_cfg)) {
        for (dis in c("AAA", "CAD")) {
          d_out <- align_to_ref(dat, out_mvmr[[arms_cfg[[an]][[dis]]]], "OUT")
          if (nrow(d_out) <= length(c_vec) + 2L) next
          b_cols <- c("b_T2D", paste0("b_", c_vec)); se_cols <- c("se_T2D", paste0("se_", c_vec))
          res <- run_mvmr_sw(as.matrix(d_out[, ..b_cols]), as.matrix(d_out[, ..se_cols]), d_out$b_OUT, d_out$se_OUT)
          if (!is.null(res)) {
            mvmr_clean[[length(mvmr_clean) + 1L]] <- data.table(
              Arm = an, Cluster = cl_nm, Subset = ss, Covariate_Model = m_nm, Outcome = dis,
              n_ivs_total = res$n_ivs, n_cluster_ivs = sum(d_out$SNP %in% cl_snps),
              F_cond_cluster = res$F_cond_cluster, F_cond_cov_min = res$F_cond_cov_min,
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

res3c_full <- rbindlist(mvmr_clean)
fwrite(res3c_full, file.path(out_dir, "Res3_Clean_MVMR_Full.tsv"), sep = "\t")
res3c_cmp <- merge(
  res3c_full[Outcome == "AAA", .(Arm, Cluster, Subset, Covariate_Model, n_ivs = n_ivs_total, n_cl = n_cluster_ivs,
                                 F_cl = round(F_cond_cluster, 1), F_cov = round(F_cond_cov_min, 1),
                                 beta_AAA = mvmr_beta, se_AAA = mvmr_se, or_AAA = mvmr_or, p_AAA = mvmr_p, Q_A_p_AAA = Q_A_p)],
  res3c_full[Outcome == "CAD", .(Arm, Cluster, Subset, Covariate_Model,
                                 beta_CAD = mvmr_beta, se_CAD = mvmr_se, or_CAD = mvmr_or, p_CAD = mvmr_p, Q_A_p_CAD = Q_A_p)],
  by = c("Arm", "Cluster", "Subset", "Covariate_Model")
)
res3c_cmp[, `:=`(Z_diff = (beta_AAA - beta_CAD) / sqrt(se_AAA^2 + se_CAD^2))]
res3c_cmp[, P_diff := 2 * pnorm(-abs(Z_diff))]
fwrite(res3c_cmp, file.path(out_dir, "Res3_Clean_MVMR_AAA_vs_CAD.tsv"), sep = "\t")

sink(file.path(out_dir, "Res3_Clean_Summary.txt"))
print(res3c_cmp[Cluster %in% c("Beta cell +PI", "Beta cell -PI", "Metabolic syndrome", "Obesity", "Lipodystrophy", "All_T2D_Pooled"),
                .(Arm, Cluster, Subset, Cov = Covariate_Model, n = n_ivs, n_cl, F_cl, F_cov,
                  OR_AAA = round(or_AAA, 3), P_AAA = signif(p_AAA, 3),
                  OR_CAD = round(or_CAD, 3), P_CAD = signif(p_CAD, 3), P_diff = signif(P_diff, 3))])
sink()
message("Clean Res3 MVMR saved -> Res3_Clean_Summary.txt")
cat(readLines(file.path(out_dir, "Res3_Clean_Summary.txt")), sep = "\n")