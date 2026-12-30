library(data.table)
library(GenomicSEM)

# ==================== 0. 绝对路径配置 ====================
proj_dir  <- "~/CAD"
ld_dir    <- file.path(proj_dir, "eur_w_ld_chr")
munge_est <- file.path(proj_dir, "munged_estbb")
munge_out <- file.path(proj_dir, "munged_outcomes")
res1_dir  <- file.path(proj_dir, "results_phase1")
res2_dir  <- file.path(proj_dir, "results_phase2")
log_dir   <- file.path(res2_dir, "ldsc_logs")

dir.create(res2_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir,  showWarnings = FALSE, recursive = TRUE)

close_ldsc_logs <- function() {
  con_tab <- showConnections(all = FALSE)
  if (nrow(con_tab) > 0) {
    ids <- as.integer(rownames(con_tab)[grepl("_ldsc\\.log$", con_tab[, "description"])])
    for (cid in ids) try(close(getConnection(cid)), silent = TRUE)
  }
}

# ==================== 1. 模块 1：多队列 Genomic SEM 双因子 CFA ====================
message("=== Module 1: Multi-Cohort 2-Factor CFA (AAA vs CAD + TAA Negative Control) ===")
out_ldsc <- readRDS(file.path(res1_dir, "Outcome_7x7_LDSC.rds"))
all_names <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
               "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
dimnames(out_ldsc$S)       <- list(all_names, all_names)
dimnames(out_ldsc$S_Stand) <- list(all_names, all_names)

# 辅助函数：从 7x7 LDSC 对象精准切出任意子集 (S, V, I, N, m) 供 usermodel() 拟合
subset_ldsc <- function(obj, keep_names) {
  full_names <- colnames(obj$S)
  idx <- match(keep_names, full_names)
  stopifnot(!any(is.na(idx)))
  p <- length(full_names)
  mat_id <- matrix(0L, p, p)
  mat_id[lower.tri(mat_id, diag = TRUE)] <- seq_len(p * (p + 1L) / 2L)
  mat_id[upper.tri(mat_id)] <- t(mat_id)[upper.tri(mat_id)]
  sub_mat <- mat_id[idx, idx, drop = FALSE]
  v_idx   <- sub_mat[lower.tri(sub_mat, diag = TRUE)]
  list(
    V = obj$V[v_idx, v_idx, drop = FALSE],
    S = obj$S[idx, idx, drop = FALSE],
    I = obj$I[idx, idx, drop = FALSE],
    N = if (length(obj$N) == nrow(obj$V)) obj$N[v_idx] else obj$N,
    m = obj$m
  )
}

# 1A. 零 UKB 重叠 4 队列无约束双因子 CFA (AAA_MVP + AAA_FinnGen vs CAD_MVP + CAD_FinnGen)
sub4 <- subset_ldsc(out_ldsc, c("AAA_MVP", "AAA_FinnGen", "CAD_MVP", "CAD_FinnGen"))
model_cfa4 <- "
  AAA_F =~ NA*AAA_MVP + AAA_FinnGen
  CAD_F =~ NA*CAD_MVP + CAD_FinnGen
  AAA_F ~~ 1*AAA_F
  CAD_F ~~ 1*CAD_F
  AAA_F ~~ CAD_F
"
fit_cfa4 <- usermodel(sub4, estimation = "DWLS", model = model_cfa4, std.lv = TRUE)
print(fit_cfa4$modelfit)
fwrite(as.data.table(fit_cfa4$results), file.path(res2_dir, "CFA_ZeroOverlap_4Cohort_results.tsv"), sep = "\t")
fwrite(as.data.table(fit_cfa4$modelfit), file.path(res2_dir, "CFA_ZeroOverlap_4Cohort_fit.tsv"), sep = "\t")

# 1B. 含 TAA 阴性对照的 5 队列模型（检验 TAA 对 AAA_F vs CAD_F 的差异载荷）
sub5 <- subset_ldsc(out_ldsc, c("AAA_MVP", "AAA_FinnGen", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen"))
model_cfa5 <- "
  AAA_F =~ NA*AAA_MVP + AAA_FinnGen
  CAD_F =~ NA*CAD_MVP + CAD_FinnGen
  TAA_F =~ NA*TAA_FinnGen
  TAA_FinnGen ~~ 0*TAA_FinnGen
  AAA_F ~~ 1*AAA_F
  CAD_F ~~ 1*CAD_F
  TAA_F ~~ 1*TAA_F
  AAA_F ~~ CAD_F
  TAA_F ~~ AAA_F
  TAA_F ~~ CAD_F
"
fit_cfa5 <- usermodel(sub5, estimation = "DWLS", model = model_cfa5, std.lv = TRUE)
fwrite(as.data.table(fit_cfa5$results), file.path(res2_dir, "CFA_ZeroOverlap_with_TAA_results.tsv"), sep = "\t")

# 1C. 全部 6 队列汇总双因子 CFA（带非负残差方差约束防 AAAgen-MVP rg=1.034 触发 Heywood case）
sub6 <- subset_ldsc(out_ldsc, c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
                                "CAD_Aragam", "CAD_MVP", "CAD_FinnGen"))
model_cfa6 <- "
  AAA_F =~ NA*AAA_AAAgen + AAA_MVP + AAA_FinnGen
  CAD_F =~ NA*CAD_Aragam + CAD_MVP + CAD_FinnGen
  AAA_F ~~ 1*AAA_F
  CAD_F ~~ 1*CAD_F
  AAA_F ~~ CAD_F
  AAA_AAAgen ~~ v1*AAA_AAAgen; v1 > 0.0001
  AAA_MVP    ~~ v2*AAA_MVP;    v2 > 0.0001
  AAA_FinnGen ~~ v3*AAA_FinnGen; v3 > 0.0001
  CAD_Aragam ~~ v4*CAD_Aragam; v4 > 0.0001
  CAD_MVP    ~~ v5*CAD_MVP;    v5 > 0.0001
  CAD_FinnGen ~~ v6*CAD_FinnGen; v6 > 0.0001
"
fit_cfa6 <- usermodel(sub6, estimation = "DWLS", model = model_cfa6, std.lv = TRUE)
fwrite(as.data.table(fit_cfa6$results), file.path(res2_dir, "CFA_All6Cohorts_results.tsv"), sep = "\t")
fwrite(as.data.table(fit_cfa6$modelfit), file.path(res2_dir, "CFA_All6Cohorts_fit.tsv"), sep = "\t")

# ==================== 2. 精确 4 潜因子解析梯度函数 (已数值验证误差 < 4e-10) ====================
latent_4factor_from_SV <- function(S, V) {
  s11 <- S[1, 1]; s21 <- S[2, 1]; s31 <- S[3, 1]
  s22 <- S[2, 2]; s32 <- S[3, 2]; s33 <- S[3, 3]

  r12 <- s21 / sqrt(s11 * s22)
  r13 <- s31 / sqrt(s11 * s33)
  r23 <- s32 / sqrt(s22 * s33)

  # 4 个潜因子与代谢物 M 的精确遗传相关
  d_sh  <- sqrt(2 * (1 + r12))
  d_dv  <- sqrt(2 * (1 - r12))
  den   <- sqrt(1 - r12^2)

  rg_sh   <- (r13 + r23) / d_sh
  rg_div  <- (r13 - r23) / d_dv
  rg_aaau <- (r13 - r12 * r23) / den
  rg_cadu <- (r23 - r12 * r13) / den

  # vech(S) = (s11, s21, s31, s22, s32, s33) 梯度
  dr12 <- c(-0.5 * r12 / s11, 1 / sqrt(s11 * s22), 0, -0.5 * r12 / s22, 0, 0)
  dr13 <- c(-0.5 * r13 / s11, 0, 1 / sqrt(s11 * s33), 0, 0, -0.5 * r13 / s33)
  dr23 <- c(0, 0, 0, -0.5 * r23 / s22, 1 / sqrt(s22 * s33), -0.5 * r23 / s33)

  g_sh   <- (dr13 + dr23) / d_sh - 0.5 * ((r13 + r23) / (d_sh * (1 + r12))) * dr12
  g_div  <- (dr13 - dr23) / d_dv + 0.5 * ((r13 - r23) / (d_dv * (1 - r12))) * dr12
  g_aaau <- (dr13 - r12 * dr23) / den + ((r12 * r13 - r23) / (den^3)) * dr12
  g_cadu <- (dr23 - r12 * dr13) / den + ((r12 * r23 - r13) / (den^3)) * dr12

  se_fn <- function(g) sqrt(max(0, as.numeric(t(g) %*% V %*% g)))
  se_sh   <- se_fn(g_sh)
  se_div  <- se_fn(g_div)
  se_aaau <- se_fn(g_aaau)
  se_cadu <- se_fn(g_cadu)

  list(
    r12_AAA_CAD = r12, rg_AAA = r13, rg_CAD = r23,
    rg_Shared   = rg_sh,   SE_Shared   = se_sh,   Z_Shared   = rg_sh / se_sh,     P_Shared   = 2 * pnorm(-abs(rg_sh / se_sh)),
    rg_Div      = rg_div,  SE_Div      = se_div,  Z_Div      = rg_div / se_div,   P_Div      = 2 * pnorm(-abs(rg_div / se_div)),
    rg_AAA_uniq = rg_aaau, SE_AAA_uniq = se_aaau, Z_AAA_uniq = rg_aaau / se_aaau, P_AAA_uniq = 2 * pnorm(-abs(rg_aaau / se_aaau)),
    rg_CAD_uniq = rg_cadu, SE_CAD_uniq = se_cadu, Z_CAD_uniq = rg_cadu / se_cadu, P_CAD_uniq = 2 * pnorm(-abs(rg_cadu / se_cadu))
  )
}

# ==================== 3. 批量运行 3 性状 LDSC 并缓存 S/V + 4 潜因子投影 ====================
run_phase2_projection <- function(aaa_name, cad_name, trait_ids, out_tsv, sv_rds) {
  sv_cache <- if (file.exists(sv_rds)) readRDS(sv_rds) else list()
  done_dt  <- if (file.exists(out_tsv)) fread(out_tsv) else data.table()
  done_ids <- if (nrow(done_dt) > 0) done_dt$biomarker_id else character()
  todo_ids <- setdiff(trait_ids, done_ids)

  message(sprintf("\n[Phase 2 Genomic SEM] %s vs %s: %d to run (%d cached)...",
                  aaa_name, cad_name, length(todo_ids), length(done_ids)))

  f_aaa <- file.path(munge_out, paste0(aaa_name, ".sumstats.gz"))
  f_cad <- file.path(munge_out, paste0(cad_name, ".sumstats.gz"))
  rows  <- list()

  for (k in seq_along(todo_ids)) {
    bid <- todo_ids[k]
    f_m <- file.path(munge_est, paste0(bid, ".sumstats.gz"))
    res <- tryCatch({
      if (bid %in% names(sv_cache)) {
        obj <- sv_cache[[bid]]
      } else {
        invisible(capture.output(
          obj <- ldsc(
            traits          = c(f_aaa, f_cad, f_m),
            sample.prev     = c(0.5, 0.5, NA),
            population.prev = c(0.015, 0.060, NA),
            ld              = ld_dir,
            wld             = ld_dir,
            trait.names     = c("AAA", "CAD", "M"),
            stand           = FALSE
          )
        ))
        close_ldsc_logs()
        sv_cache[[bid]] <- list(V = obj$V, S = obj$S, I = obj$I, N = obj$N, m = obj$m)
      }
      as.data.table(c(list(biomarker_id = bid, AAA_cohort = aaa_name, CAD_cohort = cad_name),
                      latent_4factor_from_SV(obj$S, obj$V)))
    }, error = function(e) {
      close_ldsc_logs()
      data.table(biomarker_id = bid, AAA_cohort = aaa_name, CAD_cohort = cad_name,
                 rg_Shared = NA_real_, P_Shared = NA_real_, rg_Div = NA_real_, P_Div = NA_real_,
                 rg_AAA_uniq = NA_real_, P_AAA_uniq = NA_real_, rg_CAD_uniq = NA_real_, P_CAD_uniq = NA_real_)
    })
    rows[[length(rows) + 1L]] <- res

    if (k %% 25 == 0 || k == length(todo_ids)) {
      done_dt <- rbindlist(c(list(done_dt), rows), fill = TRUE)
      fwrite(done_dt, out_tsv, sep = "\t")
      saveRDS(sv_cache, sv_rds)
      rows <- list()
      gc(FALSE)
      message(sprintf("  Progress [%s vs %s]: %d / %d saved.", aaa_name, cad_name, k, length(todo_ids)))
    }
  }

  final_dt <- fread(out_tsv)
  final_dt[, `:=`(
    FDR_Shared   = p.adjust(P_Shared,   method = "BH"),
    FDR_Div      = p.adjust(P_Div,      method = "BH"),
    FDR_AAA_uniq = p.adjust(P_AAA_uniq, method = "BH"),
    FDR_CAD_uniq = p.adjust(P_CAD_uniq, method = "BH")
  )]
  # 自动做机制象限分类
  final_dt[, mechanism_class := fcase(
    FDR_Shared < 0.05 & FDR_Div >= 0.05 & rg_AAA * rg_CAD > 0,            "Shared_Concordant",
    FDR_Div < 0.05 & abs(rg_CAD) > abs(rg_AAA) & FDR_Shared < 0.05,       "Shared_but_CAD_Enriched",
    FDR_Div < 0.05 & abs(rg_CAD) > abs(rg_AAA) & FDR_Shared >= 0.05,      "CAD_Specific_Divergent",
    FDR_Div < 0.05 & abs(rg_AAA) > abs(rg_CAD),                           "AAA_Specific_Divergent",
    FDR_AAA_uniq < 0.05 & FDR_CAD_uniq >= 0.05,                           "AAA_Unique_Remodeling",
    FDR_CAD_uniq < 0.05 & FDR_AAA_uniq >= 0.05,                           "CAD_Unique_Pathway",
    default = "Weak_or_Null"
  )]
  fwrite(final_dt[order(P_Div)], out_tsv, sep = "\t")
  list(table = final_dt, sv = sv_cache)
}

setwd(log_dir)
on.exit(setwd(proj_dir), add = TRUE)

annot_all <- fread(file.path(proj_dir, "Tambets_EstBB_249_manifest.tsv"))
core_45   <- fread(file.path(res1_dir, "EstBB_core_dimensions_selected.tsv"))

# 3.1 主发现集：全部 249 项 EstBB 代谢物 4 潜因子投影
disc_out <- run_phase2_projection(
  "AAA_AAAgen", "CAD_Aragam", annot_all$biomarker_id,
  file.path(res2_dir, "Phase2_GenomicSEM_AAAgen_Aragam_EstBB249.tsv"),
  file.path(res2_dir, "SV_cache_AAAgen_Aragam_EstBB249.rds")
)
disc_annot <- merge(disc_out$table,
                    annot_all[, .(biomarker_id, `Biomarker name`, Group, Subgroup, is_core_81)],
                    by = "biomarker_id", all.x = TRUE)
disc_annot[, is_core_45 := biomarker_id %in% core_45$biomarker_id]
fwrite(disc_annot[order(P_Div)],
       file.path(res2_dir, "Phase2_GenomicSEM_AAAgen_Aragam_EstBB249_annotated.tsv"), sep = "\t")

# 3.2 交叉验证：用 GenomicSEM::usermodel() Cholesky DWLS 直接核验 5 个代表指标
message("\n=== Module 2B: Verifying Analytic Cholesky vs GenomicSEM::usermodel() DWLS ===")
verify_ids <- c("GlycA", "Gly", "ApoB", "S_HDL_FC_pct", "M_LDL_C_pct")
chol_model_aaa <- "
  Shared_CAD =~ NA*CAD + start(0.3)*AAA
  AAA_uniq   =~ NA*AAA
  M_fac      =~ NA*M
  CAD ~~ 0*CAD; AAA ~~ 0*AAA; M ~~ 0*M
  Shared_CAD ~~ 1*Shared_CAD; AAA_uniq ~~ 1*AAA_uniq; M_fac ~~ 1*M_fac
  Shared_CAD ~~ 0*AAA_uniq
  M_fac ~~ Shared_CAD + AAA_uniq
"
ver_rows <- lapply(verify_ids, function(bid) {
  sv_obj <- disc_out$sv[[bid]]
  dimnames(sv_obj$S) <- list(c("AAA", "CAD", "M"), c("AAA", "CAD", "M"))
  fit <- usermodel(sv_obj, estimation = "DWLS", model = chol_model_aaa, std.lv = TRUE)
  r_um <- fit$results[fit$results$lhs == "M_fac" & fit$results$op == "~~" & fit$results$rhs == "AAA_uniq", ]
  r_an <- disc_annot[biomarker_id == bid]
  data.table(
    biomarker_id = bid,
    rg_AAA_uniq_analytic  = r_an$rg_AAA_uniq,
    SE_AAA_uniq_analytic  = r_an$SE_AAA_uniq,
    rg_AAA_uniq_usermodel = as.numeric(r_um$STD_All),
    SE_AAA_uniq_usermodel = as.numeric(r_um$STD_All_SE)
  )
})
ver_dt <- rbindlist(ver_rows)
print(ver_dt)
fwrite(ver_dt, file.path(res2_dir, "Phase2_Cholesky_usermodel_verification.tsv"), sep = "\t")

# 3.3 零 UKB 重叠独立复现（MVP 与 FinnGen × 45 核心维度）
mvp_out <- run_phase2_projection(
  "AAA_MVP", "CAD_MVP", core_45$biomarker_id,
  file.path(res2_dir, "Phase2_GenomicSEM_MVP_ZeroOverlap_Core45.tsv"),
  file.path(res2_dir, "SV_cache_MVP_Core45.rds")
)
fg_out <- run_phase2_projection(
  "AAA_FinnGen", "CAD_FinnGen", core_45$biomarker_id,
  file.path(res2_dir, "Phase2_GenomicSEM_FinnGen_ZeroOverlap_Core45.tsv"),
  file.path(res2_dir, "SV_cache_FinnGen_Core45.rds")
)

setwd(proj_dir)
message("\n=== Phase 2A Genomic SEM Analysis Complete! ===")

#核对warning
library(data.table)
library(GenomicSEM)

proj_dir <- "~/CAD"
res1_dir <- file.path(proj_dir, "results_phase1")
res2_dir <- file.path(proj_dir, "results_phase2")

out_ldsc  <- readRDS(file.path(res1_dir, "Outcome_7x7_LDSC.rds"))
all_names <- c("AAA_AAAgen", "AAA_MVP", "AAA_FinnGen",
               "CAD_Aragam", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen")
dimnames(out_ldsc$S) <- list(all_names, all_names)

subset_ldsc <- function(obj, keep_names) {
  idx <- match(keep_names, colnames(obj$S))
  p <- ncol(obj$S)
  mat_id <- matrix(0L, p, p)
  mat_id[lower.tri(mat_id, diag = TRUE)] <- seq_len(p * (p + 1L) / 2L)
  mat_id[upper.tri(mat_id)] <- t(mat_id)[upper.tri(mat_id)]
  v_idx <- mat_id[idx, idx][lower.tri(mat_id[idx, idx], diag = TRUE)]
  list(V = obj$V[v_idx, v_idx, drop = FALSE],
       S = obj$S[idx, idx, drop = FALSE],
       I = obj$I[idx, idx, drop = FALSE],
       N = if (length(obj$N) == nrow(obj$V)) obj$N[v_idx] else obj$N,
       m = obj$m)
}

# 1. 修复版零重叠 4 队列 CFA（非负残差方差约束，彻底消除 Heywood case）
sub4 <- subset_ldsc(out_ldsc, c("AAA_MVP", "AAA_FinnGen", "CAD_MVP", "CAD_FinnGen"))
model_cfa4_clean <- "
  AAA_F =~ NA*AAA_MVP + AAA_FinnGen
  CAD_F =~ NA*CAD_MVP + CAD_FinnGen
  AAA_F ~~ 1*AAA_F
  CAD_F ~~ 1*CAD_F
  AAA_F ~~ CAD_F
  AAA_MVP     ~~ v1*AAA_MVP;     v1 > 0.0001
  AAA_FinnGen ~~ v2*AAA_FinnGen; v2 > 0.0001
  CAD_MVP     ~~ v3*CAD_MVP;     v3 > 0.0001
  CAD_FinnGen ~~ v4*CAD_FinnGen; v4 > 0.0001
"
fit_cfa4_clean <- usermodel(sub4, estimation = "DWLS", model = model_cfa4_clean, std.lv = TRUE)
print(fit_cfa4_clean$modelfit)
print(fit_cfa4_clean$results[, c("lhs", "op", "rhs", "STD_All", "STD_Genotype_SE", "p_value")])
fwrite(as.data.table(fit_cfa4_clean$results), file.path(res2_dir, "CFA_ZeroOverlap_4Cohort_clean.tsv"), sep = "\t")
fwrite(as.data.table(fit_cfa4_clean$modelfit), file.path(res2_dir, "CFA_ZeroOverlap_4Cohort_clean_fit.tsv"), sep = "\t")

# 2. 修复版零重叠 + TAA 阴性对照 5 队列 CFA
sub5 <- subset_ldsc(out_ldsc, c("AAA_MVP", "AAA_FinnGen", "CAD_MVP", "CAD_FinnGen", "TAA_FinnGen"))
model_cfa5_clean <- "
  AAA_F =~ NA*AAA_MVP + AAA_FinnGen
  CAD_F =~ NA*CAD_MVP + CAD_FinnGen
  TAA_F =~ NA*TAA_FinnGen
  TAA_FinnGen ~~ 0*TAA_FinnGen
  AAA_F ~~ 1*AAA_F; CAD_F ~~ 1*CAD_F; TAA_F ~~ 1*TAA_F
  AAA_F ~~ CAD_F; TAA_F ~~ AAA_F; TAA_F ~~ CAD_F
  AAA_MVP     ~~ v1*AAA_MVP;     v1 > 0.0001
  AAA_FinnGen ~~ v2*AAA_FinnGen; v2 > 0.0001
  CAD_MVP     ~~ v3*CAD_MVP;     v3 > 0.0001
  CAD_FinnGen ~~ v4*CAD_FinnGen; v4 > 0.0001
"
fit_cfa5_clean <- usermodel(sub5, estimation = "DWLS", model = model_cfa5_clean, std.lv = TRUE)
print(fit_cfa5_clean$results[fit_cfa5_clean$results$op == "~~" & fit_cfa5_clean$results$lhs != fit_cfa5_clean$results$rhs,
                             c("lhs", "op", "rhs", "STD_All", "STD_Genotype_SE", "p_value")])
fwrite(as.data.table(fit_cfa5_clean$results), file.path(res2_dir, "CFA_ZeroOverlap_with_TAA_clean.tsv"), sep = "\t")

# 3. 修复版 Cholesky 解析梯度 vs GenomicSEM::usermodel() 逐项核验（利用已有 SV 缓存）
sv_cache   <- readRDS(file.path(res2_dir, "SV_cache_AAAgen_Aragam_EstBB249.rds"))
disc_annot <- fread(file.path(res2_dir, "Phase2_GenomicSEM_AAAgen_Aragam_EstBB249_annotated.tsv"))
verify_ids <- c("GlycA", "Gly", "ApoB", "S_HDL_FC_pct", "M_LDL_C_pct")

chol_model_aaa <- "
  Shared_CAD =~ NA*CAD + start(0.3)*AAA
  AAA_uniq   =~ NA*AAA
  M_fac      =~ NA*M
  CAD ~~ 0*CAD; AAA ~~ 0*AAA; M ~~ 0*M
  Shared_CAD ~~ 1*Shared_CAD; AAA_uniq ~~ 1*AAA_uniq; M_fac ~~ 1*M_fac
  Shared_CAD ~~ 0*AAA_uniq
  M_fac ~~ Shared_CAD + AAA_uniq
"

ver_dt <- rbindlist(lapply(verify_ids, function(bid) {
  raw <- sv_cache[[bid]]
  sv_obj <- list(V = raw$V, S = raw$S, I = raw$I, N = raw$N, m = raw$m)
  dimnames(sv_obj$S) <- list(c("AAA", "CAD", "M"), c("AAA", "CAD", "M"))
  invisible(capture.output(
    fit <- usermodel(sv_obj, estimation = "DWLS", model = chol_model_aaa, std.lv = TRUE)
  ))
  res <- fit$results
  # 双向匹配 (AAA_uniq ~~ M_fac 或 M_fac ~~ AAA_uniq)
  r_um <- res[res$op == "~~" & ((res$lhs == "M_fac" & res$rhs == "AAA_uniq") |
                                  (res$lhs == "AAA_uniq" & res$rhs == "M_fac")), ]
  r_an <- disc_annot[biomarker_id == bid]
  data.table(
    biomarker_id          = bid,
    rg_AAA_uniq_analytic  = round(r_an$rg_AAA_uniq, 5),
    rg_AAA_uniq_usermodel = round(as.numeric(r_um$STD_All[1]), 5),
    SE_AAA_uniq_analytic  = round(r_an$SE_AAA_uniq, 5),
    SE_AAA_uniq_usermodel = round(as.numeric(r_um$STD_Genotype_SE[1]), 5)
  )
}))
print(ver_dt)
fwrite(ver_dt, file.path(res2_dir, "Phase2_Cholesky_usermodel_verification.tsv"), sep = "\t")
