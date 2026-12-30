#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(susieR)
})

# ==============================================================================
# 1. 配置区（直接复用上一轮产物，无需重读原始 GWAS）
# ==============================================================================
RAW_DIR    <- "coloc_susie_results_RAW"
RDS_DIR    <- file.path(RAW_DIR, "rds")
OUT_DIR    <- file.path(RAW_DIR, "patch_IL6R_MMP12")
WINDOW_DIR <- "window"
PYTHON_BIN <- "/Library/Frameworks/Python.framework/Versions/3.15/bin/python3"
PY_SLICER  <- file.path(RAW_DIR, "slice_npz_ld.py")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# 若切片脚本不在原位则自动补建
if (!file.exists(PY_SLICER)) {
  writeLines(c(
    "import sys, numpy as np, scipy.sparse as sp",
    "npz_path, idx_path, out_bin = sys.argv[1], sys.argv[2], sys.argv[3]",
    "idx = np.loadtxt(idx_path, dtype=np.int64, ndmin=1)",
    "M = sp.load_npz(npz_path).tocsr()",
    "sub = M[idx, :][:, idx].toarray().astype(np.float64)",
    "if np.allclose(np.tril(sub, -1), 0.0):",
    "    sub = sub + sub.T - np.diag(np.diag(sub))",
    "else:",
    "    sub = 0.5 * (sub + sub.T)",
    "np.fill_diagonal(sub, 1.0)",
    "sub = np.clip(sub, -1.0, 1.0)",
    "np.asfortranarray(sub).tofile(out_bin)"
  ), PY_SLICER)
}

TARGETS <- data.table(
  gwas    = c("AAA_raw", "CAD_raw", "CAD_raw"),
  protein = c("IL6R",    "IL6R",    "MMP12"),
  s_def   = c(39221 / (39221 + 1086107),
              181522 / (181522 + 984168),
              181522 / (181522 + 984168))
)

# ==============================================================================
# 2. 辅助函数
# ==============================================================================
slice_ld_matrix <- function(npz_path, idx0, snp_names) {
  tmp_idx <- tempfile(fileext = ".txt")
  tmp_bin <- tempfile(fileext = ".bin")
  on.exit(unlink(c(tmp_idx, tmp_bin)), add = TRUE)

  writeLines(as.character(idx0), tmp_idx)
  status <- system2(PYTHON_BIN, args = c(PY_SLICER, shQuote(npz_path), shQuote(tmp_idx), shQuote(tmp_bin)))
  if (status != 0) stop("Python 切片 .npz 失败: ", npz_path)

  k <- length(idx0)
  mat <- matrix(readBin(tmp_bin, what = "numeric", n = k * k, size = 8L), nrow = k, ncol = k)
  rownames(mat) <- colnames(mat) <- snp_names
  mat
}

# 提取 SuSiE 对象中所有 CS 的纯度、大小与 Top PIP 摘要
extract_cs_table <- function(S, m, tag, gwas_name, prot, setting_name) {
  if (is.null(S)) {
    return(data.table(
      gwas = gwas_name, protein = prot, setting = setting_name, trait = tag,
      converged = NA, niter = NA_integer_, n_cs = 0L, cs_name = NA_character_,
      cs_index = NA_integer_, cs_size = NA_integer_,
      min_abs_corr = NA_real_, mean_abs_corr = NA_real_, median_abs_corr = NA_real_,
      sum_pip_in_cs = NA_real_, top_snp = NA_character_, top_pip = NA_real_,
      top_z = NA_real_, top_p = NA_real_, note = "S is NULL"
    ))
  }

  conv  <- isTRUE(S$converged)
  niter <- if (!is.null(S$niter)) as.integer(S$niter) else NA_integer_
  cs_l  <- S$sets$cs
  if (is.null(cs_l) || length(cs_l) == 0L) {
    max_i <- which.max(S$pip)
    z_vec <- if (tag == "GWAS") m$g_beta_aln / m$g_se else m$p_beta_aln / m$SE
    return(data.table(
      gwas = gwas_name, protein = prot, setting = setting_name, trait = tag,
      converged = conv, niter = niter, n_cs = 0L, cs_name = NA_character_,
      cs_index = NA_integer_, cs_size = NA_integer_,
      min_abs_corr = NA_real_, mean_abs_corr = NA_real_, median_abs_corr = NA_real_,
      sum_pip_in_cs = NA_real_,
      top_snp = m$snp[max_i], top_pip = round(S$pip[max_i], 5),
      top_z = round(z_vec[max_i], 3), top_p = 2 * pnorm(-abs(z_vec[max_i])),
      note = "No CS passed purity threshold"
    ))
  }

  pur   <- S$sets$purity
  z_vec <- if (tag == "GWAS") m$g_beta_aln / m$g_se else m$p_beta_aln / m$SE
  rows  <- lapply(seq_along(cs_l), function(j) {
    idx_vec <- cs_l[[j]]
    best_i  <- idx_vec[which.max(S$pip[idx_vec])]
    data.table(
      gwas            = gwas_name,
      protein         = prot,
      setting         = setting_name,
      trait           = tag,
      converged       = conv,
      niter           = niter,
      n_cs            = length(cs_l),
      cs_name         = names(cs_l)[j],
      cs_index        = as.integer(S$sets$cs_index[j]),
      cs_size         = length(idx_vec),
      min_abs_corr    = round(pur$min.abs.corr[j], 4),
      mean_abs_corr   = round(pur$mean.abs.corr[j], 4),
      median_abs_corr = round(pur$median.abs.corr[j], 4),
      sum_pip_in_cs   = round(sum(S$pip[idx_vec]), 4),
      top_snp         = m$snp[best_i],
      top_pip         = round(S$pip[best_i], 5),
      top_z           = round(z_vec[best_i], 3),
      top_p           = 2 * pnorm(-abs(z_vec[best_i])),
      note            = "OK"
    )
  })
  rbindlist(rows)
}

run_susie_verbose <- function(D, L, min_abs_corr, max_iter = 500L, refine = FALSE) {
  tryCatch({
    runsusie(
      D,
      L = L,
      max_iter = max_iter,
      coverage = 0.95,
      min_abs_corr = min_abs_corr,
      refine = refine,
      repeat_until_convergence = TRUE
    )
  }, error = function(e) {
    message("    [ERROR] runsusie(L=", L, ", corr=", min_abs_corr, ", refine=", refine, "): ", conditionMessage(e))
    NULL
  })
}

# ==============================================================================
# 3. 逐个执行诊断 + 专项补丁 + coloc.susie
# ==============================================================================
all_cs_diag  <- list()
all_top_pips <- list()
all_pairs    <- list()

for (k in seq_len(nrow(TARGETS))) {
  gwas_name <- TARGETS$gwas[k]
  prot      <- TARGETS$protein[k]
  rds_path  <- file.path(RDS_DIR, sprintf("%s_%s_coloc_susie.rds", gwas_name, prot))
  if (!file.exists(rds_path)) {
    message("[SKIP] 未找到 RDS: ", rds_path)
    next
  }

  message("\n============================================================")
  message(sprintf("专项补丁: %s | %s", gwas_name, prot))
  message("============================================================")

  rds    <- readRDS(rds_path)
  m      <- rds$merged
  S1_old <- rds$S1
  S2_old <- rds$S2
  ld_npz <- file.path(WINDOW_DIR, paste0(rds$meta$ld_prefix, ".npz"))

  # 1) 重新切片当前窗口精确 LD 矩阵
  R_sub <- slice_ld_matrix(ld_npz, m$ld_idx, m$snp)

  # 2) 重建 D1 (与主运行完全一致)
  N_gwas  <- round(median(m$g_n, na.rm = TRUE))
  s_use   <- TARGETS$s_def[k]
  if ("g_cases" %in% names(m) && !all(is.na(m$g_cases)) && !all(is.na(m$g_n))) {
    s_loc <- median(m$g_cases / m$g_n, na.rm = TRUE)
    if (is.finite(s_loc) && s_loc > 0.001 && s_loc < 0.999) s_use <- s_loc
  }
  maf_vec <- ifelse(!is.na(m$MAF) & m$MAF > 0 & m$MAF < 0.5, m$MAF, 0.05)

  D1 <- list(
    beta     = m$g_beta_aln,
    varbeta  = m$g_se^2,
    snp      = m$snp,
    position = m$position,
    type     = "cc",
    s        = s_use,
    N        = N_gwas,
    MAF      = maf_vec,
    LD       = R_sub
  )

  # 3) 回溯诊断原始 S1（为什么原跑法 n_cs_gwas == 0？）
  message(sprintf("  [原 S1 诊断] is.null=%s | converged=%s | max(PIP)=%.4f | max|Z|=%.2f",
                  is.null(S1_old),
                  if (is.null(S1_old)) "NA" else as.character(S1_old$converged),
                  if (is.null(S1_old)) NA_real_ else max(S1_old$pip, na.rm = TRUE),
                  max(abs(m$g_beta_aln / m$g_se), na.rm = TRUE)))
  all_cs_diag[[length(all_cs_diag) + 1L]] <- extract_cs_table(S1_old, m, "GWAS", gwas_name, prot, "0_orig_L10_corr0.50")
  all_cs_diag[[length(all_cs_diag) + 1L]] <- extract_cs_table(S2_old, m, "pQTL", gwas_name, prot, "0_orig_L10_corr0.50")

  # 若原 S1 非空，直接把纯度门槛放宽到 0 检查原对象里是否藏着低纯度 CS
  if (!is.null(S1_old)) {
    raw_cs <- tryCatch(susieR::susie_get_cs(S1_old, Xcorr = R_sub, coverage = 0.95, min_abs_corr = 0.0), error = function(e) NULL)
    if (!is.null(raw_cs) && length(raw_cs$cs) > 0L) {
      message("  [原 S1 放宽纯度至 0 检出 CS 详情]:")
      print(cbind(cs_size = lengths(raw_cs$cs), round(raw_cs$purity, 4)))
    }
  }

  # 4) 跑核心补丁: L = 5, min_abs_corr = 0.25
  message("  -> 运行 Patch 1: L = 5, min_abs_corr = 0.25, refine = FALSE ...")
  S1_p1 <- run_susie_verbose(D1, L = 5L, min_abs_corr = 0.25, max_iter = 500L, refine = FALSE)
  dt_p1 <- extract_cs_table(S1_p1, m, "GWAS", gwas_name, prot, "1_patch_L5_corr0.25")
  all_cs_diag[[length(all_cs_diag) + 1L]] <- dt_p1
  n_cs_p1 <- dt_p1$n_cs[1]

  # 若 Patch 1 仍为 0 CS，自动追加 refine = TRUE 与 L = 1 敏感性检查
  S1_use       <- S1_p1
  setting_used <- "1_patch_L5_corr0.25"

  if (n_cs_p1 == 0L) {
    message("  -> Patch 1 未出 CS，自动运行 Patch 2: L = 5, min_abs_corr = 0.25, refine = TRUE ...")
    S1_p2 <- run_susie_verbose(D1, L = 5L, min_abs_corr = 0.25, max_iter = 500L, refine = TRUE)
    dt_p2 <- extract_cs_table(S1_p2, m, "GWAS", gwas_name, prot, "2_patch_L5_corr0.25_refine")
    all_cs_diag[[length(all_cs_diag) + 1L]] <- dt_p2
    if (dt_p2$n_cs[1] > 0L) {
      S1_use       <- S1_p2
      setting_used <- "2_patch_L5_corr0.25_refine"
    } else {
      message("  -> Patch 2 仍未出 CS，自动运行 Patch 3 (单信号核验): L = 1, min_abs_corr = 0.25 ...")
      S1_p3 <- run_susie_verbose(D1, L = 1L, min_abs_corr = 0.25, max_iter = 500L, refine = FALSE)
      dt_p3 <- extract_cs_table(S1_p3, m, "GWAS", gwas_name, prot, "3_patch_L1_corr0.25")
      all_cs_diag[[length(all_cs_diag) + 1L]] <- dt_p3
      if (dt_p3$n_cs[1] > 0L) {
        S1_use       <- S1_p3
        setting_used <- "3_patch_L1_corr0.25"
      }
    }
  }

  # 5) 导出 Top 10 PIP SNP 详情（含与 GWAS 最高 |Z| SNP 的 LD r^2 与所属 CS）
  if (!is.null(S1_use)) {
    z_g     <- m$g_beta_aln / m$g_se
    lead_i  <- which.max(abs(z_g))
    cs_map  <- rep(NA_character_, nrow(m))
    if (!is.null(S1_use$sets$cs) && length(S1_use$sets$cs) > 0L) {
      for (nm in names(S1_use$sets$cs)) cs_map[S1_use$sets$cs[[nm]]] <- nm
    }
    ord_pip <- order(S1_use$pip, decreasing = TRUE)[seq_len(min(10L, nrow(m)))]
    top_dt  <- data.table(
      gwas            = gwas_name,
      protein         = prot,
      setting         = setting_used,
      rank_pip        = seq_along(ord_pip),
      snp             = m$snp[ord_pip],
      pos_hg19        = m$position[ord_pip],
      cs_id           = cs_map[ord_pip],
      pip_gwas        = round(S1_use$pip[ord_pip], 5),
      pip_pqtl        = if (!is.null(S2_old)) round(S2_old$pip[ord_pip], 5) else NA_real_,
      r2_with_lead    = round(R_sub[ord_pip, lead_i]^2, 4),
      beta_gwas_aln   = round(m$g_beta_aln[ord_pip], 5),
      z_gwas_aln      = round(z_g[ord_pip], 3),
      p_gwas          = 2 * pnorm(-abs(z_g[ord_pip])),
      beta_pqtl_aln   = round(m$p_beta_aln[ord_pip], 5),
      z_pqtl_aln      = round(m$p_beta_aln[ord_pip] / m$SE[ord_pip], 3)
    )
    all_top_pips[[length(all_top_pips) + 1L]] <- top_dt
  }

  # 6) 若成功检出 GWAS CS，执行 coloc.susie(S1_use, S2_old)
  n_cs_final <- if (!is.null(S1_use) && !is.null(S1_use$sets$cs)) length(S1_use$sets$cs) else 0L
  n_cs_pqtl  <- if (!is.null(S2_old) && !is.null(S2_old$sets$cs)) length(S2_old$sets$cs) else 0L

  if (n_cs_final > 0L && n_cs_pqtl > 0L) {
    res_cs <- tryCatch(
      coloc.susie(S1_use, S2_old, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
      error = function(e) { message("  [WARN] coloc.susie 报错: ", conditionMessage(e)); NULL }
    )
    if (!is.null(res_cs) && !is.null(res_cs$summary) && nrow(res_cs$summary) > 0L) {
      st <- copy(as.data.table(res_cs$summary))
      idx_h1 <- match(st$hit1, m$snp)
      idx_h2 <- match(st$hit2, m$snp)
      # 按 cs_index 精确映射每个 CS 的纯度与大小
      pos_cs1 <- match(st$idx1, S1_use$sets$cs_index)
      pos_cs2 <- match(st$idx2, S2_old$sets$cs_index)

      st[, `:=`(
        gwas              = gwas_name,
        protein           = prot,
        setting           = setting_used,
        cs1_size          = lengths(S1_use$sets$cs)[pos_cs1],
        cs1_min_abs_corr  = round(S1_use$sets$purity$min.abs.corr[pos_cs1], 4),
        cs2_size          = lengths(S2_old$sets$cs)[pos_cs2],
        cs2_min_abs_corr  = round(S2_old$sets$purity$min.abs.corr[pos_cs2], 4),
        pip_gwas_at_hit1  = round(S1_use$pip[idx_h1], 5),
        pip_pqtl_at_hit2  = round(S2_old$pip[idx_h2], 5),
        beta_gwas_at_hit1 = round(m$g_beta_aln[idx_h1], 5),
        p_gwas_at_hit1    = 2 * pnorm(-abs(m$g_beta_aln[idx_h1] / m$g_se[idx_h1])),
        beta_pqtl_at_hit1 = round(m$p_beta_aln[idx_h1], 5),
        direction_at_hit1 = ifelse(sign(m$g_beta_aln[idx_h1]) == sign(m$p_beta_aln[idx_h1]),
                                   "Concordant (+/+ or -/-)", "Antagonistic (+/-)")
      )]
      all_pairs[[length(all_pairs) + 1L]] <- st
      best <- st[which.max(PP.H4.abf)]
      message(sprintf("  [成功闭环] %s | CS1(%d, min|r|=%.3f) x CS2(%d, min|r|=%.3f) | %s vs %s | PP.H3=%.4f | PP.H4=%.4f | %s",
                      setting_used, best$idx1, best$cs1_min_abs_corr, best$idx2, best$cs2_min_abs_corr,
                      best$hit1, best$hit2, best$PP.H3.abf, best$PP.H4.abf, best$direction_at_hit1))
    }
    saveRDS(
      list(S1_patch = S1_use, S2_orig = S2_old, setting = setting_used, res_susie = res_cs),
      file.path(OUT_DIR, sprintf("%s_%s_patch.rds", gwas_name, prot))
    )
  } else {
    message(sprintf("  [未形成 GWAS CS] 最终 setting=%s | n_cs_gwas=%d | n_cs_pqtl=%d",
                    setting_used, n_cs_final, n_cs_pqtl))
  }
}

# ==============================================================================
# 4. 导出与控制台汇总
# ==============================================================================
diag_dt <- rbindlist(all_cs_diag, fill = TRUE)
fwrite(diag_dt, file.path(OUT_DIR, "patch_cs_purity_diagnostics.tsv"), sep = "\t")
message("\n=== 1. CS 纯度与收敛诊断汇总 ===")
print(diag_dt[trait == "GWAS", .(gwas, protein, setting, converged, n_cs, cs_name, cs_size, min_abs_corr, mean_abs_corr, top_snp, top_pip, top_z)])

if (length(all_top_pips) > 0L) {
  pip_dt <- rbindlist(all_top_pips, fill = TRUE)
  fwrite(pip_dt, file.path(OUT_DIR, "patch_top_pip_snps.tsv"), sep = "\t")
}

if (length(all_pairs) > 0L) {
  pairs_dt <- rbindlist(all_pairs, fill = TRUE)
  fwrite(pairs_dt, file.path(OUT_DIR, "patch_coloc_susie_pairs.tsv"), sep = "\t")
  message("\n=== 2. 补丁 coloc.susie 共定位配对结果 ===")
  print(pairs_dt[, .(gwas, protein, setting, idx1, idx2, hit1, hit2, cs1_min_abs_corr, PP.H3.abf, PP.H4.abf, beta_gwas_at_hit1, beta_pqtl_at_hit1, direction_at_hit1)])
} else {
  message("\n=== 2. 无新增 coloc.susie 配对（请查看 patch_cs_purity_diagnostics.tsv 与 patch_top_pip_snps.tsv） ===")
}
message("\n补丁完成！结果保存在: ", OUT_DIR)