library(data.table)
library(cause)

proj_dir <- "~/CAD"
p0_dir   <- file.path(proj_dir, "results_P0_fixes")
out_dir  <- file.path(p0_dir,   "P0_7_Final_Audit_Upgrade")
loc_file <- file.path(proj_dir, "lava_ref", "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")

loci_all   <- fread(loc_file)
setkey(loci_all, CHR, START, STOP)
cause_prep <- readRDS(file.path(out_dir, "M4B_CAUSE_PreAligned_HM3_Inputs.rds"))

select_quasi_indep <- function(df, p_thresh = 1e-3) {
  dt <- as.data.table(df)[p1 < p_thresh & is.finite(beta_hat_1) & is.finite(seb1) &
                          is.finite(beta_hat_2) & is.finite(seb2) &
                          !(chr == 6L & bp >= 25000000L & bp <= 34000000L)]
  pos <- dt[, .(snp, CHR = chr, BP1 = bp, BP2 = bp)]
  setkey(pos, CHR, BP1, BP2)
  ov  <- foverlaps(pos, loci_all, by.x = c("CHR", "BP1", "BP2"), by.y = c("CHR", "START", "STOP"), nomatch = NA)
  dt[, locus := ov$LOC[match(snp, ov$snp)]]
  # 每个独立 LD 区块取暴露 p1 最小变异，再保障 >= 500 kb 间距
  top_b <- dt[!is.na(locus), .SD[which.min(p1)], by = locus]
  setorder(top_b, p1)
  kept <- integer()
  for (k in seq_len(nrow(top_b))) {
    if (length(kept) == 0L) { kept <- k; next }
    sc <- (top_b$chr[kept] == top_b$chr[k])
    if (!any(sc) || min(abs(top_b$bp[kept[sc]] - top_b$bp[k])) >= 500000L) kept <- c(kept, k)
  }
  top_b$snp[kept]
}

elpd_list <- list(); ek <- 0L
post_list <- list(); pk <- 0L

for (pair_nm in names(cause_prep)) {
  Xb <- as.data.frame(cause_prep[[pair_nm]])
  # 对齐两方向输入
  dirs <- list(
    list(dir = "AAA_to_CAD", df = Xb[, c("snp","chr","bp","A1","A2","beta_hat_1","seb1","p1","beta_hat_2","seb2","p2")]),
    list(dir = "CAD_to_AAA", df = data.frame(
      snp = Xb$snp, chr = Xb$chr, bp = Xb$bp, A1 = Xb$A1, A2 = Xb$A2,
      beta_hat_1 = Xb$beta_hat_2, seb1 = Xb$seb2, p1 = Xb$p2,
      beta_hat_2 = Xb$beta_hat_1, seb2 = Xb$seb1, p2 = Xb$p1,
      stringsAsFactors = FALSE
    ))
  )

  for (dc in dirs) {
    message(sprintf("\n=== Running CAUSE: %s | %s ===", pair_nm, dc$dir))
    X_d <- new_cause_data(dc$df)
    set.seed(20261218)
    v_nuis <- sample(X_d$snp, size = min(500000L, nrow(X_d)), replace = FALSE)
    params <- est_cause_params(X_d, v_nuis)
    top_v  <- select_quasi_indep(dc$df, p_thresh = 1e-3)
    message(sprintf("  Quasi-independent variants (p1 < 1e-3, block-clumped, no MHC): %d", length(top_v)))

    res_c  <- cause(X = X_d, variants = top_v, param_ests = params)

    el <- as.data.table(res_c$elpd)
    el[, `:=`(
      pair = pair_nm, direction = dc$dir, n_variants = length(top_v),
      p_one_sided = pnorm(z) # z < 0 表示 model2 显著优于 model1
    )]
    ek <- ek + 1L; elpd_list[[ek]] <- el

    sm <- tryCatch(summary(res_c), error = function(e) NULL)
    if (!is.null(sm) && !is.null(sm$tab)) {
      pt <- as.data.table(sm$tab)
      pt[, `:=`(pair = pair_nm, direction = dc$dir, n_variants = length(top_v))]
      pk <- pk + 1L; post_list[[pk]] <- pt
    }
    print(el)
  }
}

elpd_dt <- rbindlist(elpd_list, fill = TRUE)
post_dt <- rbindlist(post_list, fill = TRUE)
fwrite(elpd_dt, file.path(out_dir, "M4B_CAUSE_Bidirectional_ELPD_Results.tsv"), sep = "\t")
if (nrow(post_dt) > 0) fwrite(post_dt, file.path(out_dir, "M4B_CAUSE_Posterior_Params.tsv"), sep = "\t")

message("\n=== Script 16A (CAUSE) Complete! Key Sharing vs Causal Comparison: ===")
print(elpd_dt[model1 == "sharing" & model2 == "causal",
              .(pair, direction, n_variants, delta_elpd = round(delta_elpd, 3),
                se = round(se_delta_elpd, 3), z = round(z, 3), p_causal_better = signif(p_one_sided, 3))])