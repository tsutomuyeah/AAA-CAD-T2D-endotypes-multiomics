library(data.table)

sum_dir <- path.expand("~/slsdsc_work/sumstats")
p0_dir  <- path.expand("~/slsdsc_work/p0_results")
eur_ld  <- "~/CAD/eur_w_ld_chr/"

# 1. 提取 rs7412 (APOE e2) 在 AAAgen / MVP / FinnGen 中的精确效应
for (fp in c(
  "~/CAD/results_phase3A_LAVA/lava_sumstats/AAA_AAAgen.lava.txt.gz",
  "~/CAD/results_phase3A_LAVA/lava_sumstats/AAA_MVP.lava.txt.gz",
  "~/CAD/results_phase3A_LAVA/lava_sumstats/AAA_FinnGen.lava.txt.gz"
)) {
  if (file.exists(fp)) {
    d <- fread(fp)
    hit <- d[SNP == "rs7412"]
    cat("\n===", basename(fp), "===\n"); print(hit)
  }
}

# 2. 全基因组 HapMap3 非 Q_SNP CAD/AAA GWS 对照 vs 101 Q_SNP (直接读全基因组 sumstats.gz)
ld_all <- rbindlist(lapply(1:22, function(c) fread(file.path(eur_ld, sprintf("%d.l2.ldscore.gz", c)), select = c("CHR","SNP","BP"))))
ov_dt  <- fread(file.path(p0_dir, "P0_QSNP101_Smoking_SBP_T2D_Overlap.tsv"))
q101   <- unique(ov_dt[, .(SNP, CHR = as.integer(CHR), BP = as.integer(BP), qsnp_class)])

rd <- function(nm) merge(fread(file.path(sum_dir, paste0(nm, ".sumstats.gz")), select = c("SNP","A1","A2","Z")), ld_all, by = "SNP")
aaa_d <- rd("AAA_AAAgen"); cad_d <- rd("CAD_Aragam")
aaa_f <- rd("AAA_FinnGen"); cad_f <- rd("CAD_FinnGen")
sbp_d <- rd("SBP"); t2d_d <- rd("T2D_EUR")

prune_ctrl <- function(dt) {
  d <- dt[abs(Z) > 5.45131][order(-abs(Z))]
  near <- rep(FALSE, nrow(d))
  for (i in seq_len(nrow(q101))) near <- near | (d$CHR == q101$CHR[i] & abs(d$BP - q101$BP[i]) < 1e6)
  d <- d[!near]; keep <- rep(FALSE, nrow(d))
  for (i in seq_len(nrow(d))) {
    if (i == 1L || !any(d$CHR[keep] == d$CHR[i] & abs(d$BP[keep] - d$BP[i]) < 1e6)) keep[i] <- TRUE
  }
  d[keep, .(SNP, CHR, BP)]
}
ctrl_union <- prune_ctrl(rbind(cad_d[, .(SNP,CHR,BP,Z)], aaa_d[, .(SNP,CHR,BP,Z)])[, .(Z = Z[which.max(abs(Z))]), by = .(SNP,CHR,BP)])

# Exact & +-500kb SBP overlap on full HapMap3
sbp_gws <- sbp_d[abs(Z) > 5.45131, .(CHR, START = pmax(1L, BP - 5e5L), STOP = BP + 5e5L)]
setkey(sbp_gws, CHR, START, STOP)
eval_sbp <- function(loc) {
  m <- merge(loc, sbp_d[, .(SNP, A1_SBP = A1, A2_SBP = A2, Z_SBP = Z)], by = "SNP", all.x = TRUE)
  m[, is_ex := !is.na(Z_SBP) & abs(Z_SBP) > 5.45131]
  m[, `:=`(START = BP, STOP = BP)]; setkey(m, CHR, START, STOP)
  m[, is_wn := !is.na(foverlaps(m, sbp_gws, nomatch = NA, mult = "first", which = TRUE))]
  m
}
eq <- eval_sbp(q101); ec <- eval_sbp(ctrl_union)
cat(sprintf("\nFull-HM3 SBP Exact: Q101=%d/%d (%.1f%%) vs Ctrl=%d/%d (%.1f%%) | Fisher P=%.4g\n",
    sum(eq$is_ex), sum(!is.na(eq$Z_SBP)), 100*mean(eq$is_ex[!is.na(eq$Z_SBP)]),
    sum(ec$is_ex), sum(!is.na(ec$Z_SBP)), 100*mean(ec$is_ex[!is.na(ec$Z_SBP)]),
    fisher.test(matrix(c(sum(eq$is_ex), sum(!is.na(eq$Z_SBP))-sum(eq$is_ex),
                         sum(ec$is_ex), sum(!is.na(ec$Z_SBP))-sum(ec$is_ex)), 2))$p.value))
cat(sprintf("Full-HM3 SBP +-500kb: Q101=%d/%d (%.1f%%) vs Ctrl=%d/%d (%.1f%%) | Fisher P=%.4g\n",
    sum(eq$is_wn), nrow(eq), 100*mean(eq$is_wn),
    sum(ec$is_wn), nrow(ec), 100*mean(ec$is_wn),
    fisher.test(matrix(c(sum(eq$is_wn), nrow(eq)-sum(eq$is_wn),
                         sum(ec$is_wn), nrow(ec)-sum(ec$is_wn)), 2))$p.value))

# Full-HM3 FinnGen directional check at SBP-raising allele
fg_dir <- function(ev, nm) {
  sub <- ev[is_ex == TRUE]
  sub <- merge(sub, aaa_f[, .(SNP, A1_AF = A1, A2_AF = A2, Z_AF = Z)], by = "SNP")
  sub <- merge(sub, cad_f[, .(SNP, A1_CF = A1, A2_CF = A2, Z_CF = Z)], by = "SNP")
  sa <- fifelse(sub$A1_SBP == sub$A1_AF, 1, fifelse(sub$A1_SBP == sub$A2_AF, -1, NA_real_))
  sc <- fifelse(sub$A1_SBP == sub$A1_CF, 1, fifelse(sub$A1_SBP == sub$A2_CF, -1, NA_real_))
  za <- sub$Z_AF * sa * sign(sub$Z_SBP); zc <- sub$Z_CF * sc * sign(sub$Z_SBP)
  ok <- !is.na(za) & !is.na(zc)
  cat(sprintf("[%s Full-HM3 FG] n=%d | CADup_AAAdown=%d | Both_up=%d | AAA_FG<0=%d | CAD_FG>0=%d\n",
      nm, sum(ok), sum(zc[ok]>0 & za[ok]<0), sum(zc[ok]>0 & za[ok]>0), sum(za[ok]<0), sum(zc[ok]>0)))
  c(sum(zc[ok]>0 & za[ok]<0), sum(ok) - sum(zc[ok]>0 & za[ok]<0))
}
vq <- fg_dir(eq, "Q101"); vc <- fg_dir(ec, "Ctrl_Union")
cat(sprintf("Full-HM3 FinnGen CADup_AAAdown Fisher P = %.4g\n", fisher.test(matrix(c(vq, vc), 2))$p.value))

library(data.table)
sum_dir <- path.expand("~/slsdsc_work/sumstats")
p0_dir  <- path.expand("~/slsdsc_work/p0_results")
ov_dt   <- fread(file.path(p0_dir, "P0_QSNP101_Smoking_SBP_T2D_Overlap.tsv"))
q_sbp   <- ov_dt[trait == "SBP", .(SNP, qsnp_class, is_sbp_gws = (P_trait < 5e-8))]

aaa_f <- fread(file.path(sum_dir, "AAA_FinnGen.sumstats.gz"), select = c("SNP","A1","A2","Z"))
cad_f <- fread(file.path(sum_dir, "CAD_FinnGen.sumstats.gz"), select = c("SNP","A1","A2","Z"))
m <- merge(q_sbp, aaa_f, by = "SNP")
m <- merge(m, cad_f, by = "SNP", suffixes = c("_A", "_C"))
sgn <- fifelse(m$A1_A == m$A1_C, 1, fifelse(m$A1_A == m$A2_C, -1, NA_real_))
m[, opp_fg := (Z_A * (Z_C * sgn)) < 0]
tab <- table(SBP_GWS = m$is_sbp_gws, OppSign_FinnGen = m$opp_fg)
print(tab); print(fisher.test(tab))