library(data.table)

sbp_full_gz <- path.expand("~/slsdsc_work/raw/GCST90310294.h.tsv.gz") # 若路径不同请修改
p0_dir      <- path.expand("~/slsdsc_work/p0_results")
sum_dir     <- path.expand("~/slsdsc_work/sumstats")
eur_ld      <- "~/CAD/eur_w_ld_chr/"

stopifnot(file.exists(sbp_full_gz))
ov_dt <- fread(file.path(p0_dir, "P0_QSNP101_Smoking_SBP_T2D_Overlap.tsv"))
q101  <- unique(ov_dt[, .(SNP, CHR = as.integer(CHR), BP = as.integer(BP), qsnp_class)])

# 读取 151 个 HapMap3 非 Q_SNP CAD/AAA GWS 对照
ld_all <- rbindlist(lapply(1:22, function(c) fread(file.path(eur_ld, sprintf("%d.l2.ldscore.gz", c)), select = c("CHR","SNP","BP"))))
rd <- function(nm) merge(fread(file.path(sum_dir, paste0(nm, ".sumstats.gz")), select = c("SNP","A1","A2","Z")), ld_all, by = "SNP")
aaa_d <- rd("AAA_AAAgen"); cad_d <- rd("CAD_Aragam")
aaa_f <- rd("AAA_FinnGen"); cad_f <- rd("CAD_FinnGen")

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

# 读取完整 Keaton SBP (自动适配列名 rsid/hm_rsid 与 p_value)
hdr <- names(fread(sbp_full_gz, nrows = 0))
snp_col <- intersect(c("rsid", "hm_rsid", "SNP"), hdr)[1]
chr_col <- intersect(c("chromosome", "hm_chrom", "CHR"), hdr)[1]
bp_col  <- intersect(c("base_pair_location", "hm_pos", "BP"), hdr)[1]
p_col   <- intersect(c("p_value", "P", "pval"), hdr)[1]
cat("Reading full SBP cols:", snp_col, chr_col, bp_col, p_col, "\n")

sbp_full <- fread(sbp_full_gz, select = c(snp_col, chr_col, bp_col, p_col))
setnames(sbp_full, c("SNP", "CHR_S", "BP_S", "P_SBP"))
sbp_full[, `:=`(CHR_S = as.integer(CHR_S), BP_S = as.integer(BP_S), P_SBP = as.numeric(P_SBP))]

# 全部 GWS 位置 (+-500 kb 窗口用 rsID 映射至 GRCh37，避免 GRCh38 坐标偏移：先核对 BP 是否为 hg19/hg38)
q_chk <- merge(q101[, .(SNP, BP_37 = BP)], sbp_full[, .(SNP, BP_S)], by = "SNP")
cat("Median |BP_SBP - BP_GRCh37|:", median(abs(q_chk$BP_S - q_chk$BP_37), na.rm = TRUE), "\n")
# 用 SBP 中 P < 5e-8 的全部 SNP，与 101 Q_SNP 和 151 对照在同坐标系下计算精确命中与 +-500 kb 窗口命中
gws_sbp <- sbp_full[!is.na(P_SBP) & P_SBP < 5e-8 & !is.na(CHR_S) & !is.na(BP_S),
                    .(CHR = CHR_S, START = pmax(1L, BP_S - 500000L), STOP = BP_S + 500000L)]
setkey(gws_sbp, CHR, START, STOP)

eval_full <- function(loc) {
  m <- merge(loc[, .(SNP)], sbp_full[, .(SNP, CHR = CHR_S, BP = BP_S, P_SBP)], by = "SNP", all.x = TRUE)
  m[, is_ex := !is.na(P_SBP) & P_SBP < 5e-8]
  m[, is_wn := FALSE]
  ok <- !is.na(m$CHR) & !is.na(m$BP)
  if (any(ok)) {
    sub <- m[ok, .(CHR, START = BP, STOP = BP)]
    setkey(sub, CHR, START, STOP)
    m[ok, is_wn := !is.na(foverlaps(sub, gws_sbp, nomatch = NA, mult = "first", which = TRUE))]
  }
  m
}
eq <- eval_full(q101); ec <- eval_full(ctrl_union)

cat(sprintf("\nFull-Keaton SBP Exact : Q101=%d/%d (%.1f%%) vs Ctrl=%d/%d (%.1f%%) | Fisher P=%.4g\n",
    sum(eq$is_ex), sum(!is.na(eq$P_SBP)), 100*mean(eq$is_ex[!is.na(eq$P_SBP)]),
    sum(ec$is_ex), sum(!is.na(ec$P_SBP)), 100*mean(ec$is_ex[!is.na(ec$P_SBP)]),
    fisher.test(matrix(c(sum(eq$is_ex), sum(!is.na(eq$P_SBP))-sum(eq$is_ex),
                         sum(ec$is_ex), sum(!is.na(ec$P_SBP))-sum(ec$is_ex)), 2))$p.value))
cat(sprintf("Full-Keaton SBP +-500k: Q101=%d/%d (%.1f%%) vs Ctrl=%d/%d (%.1f%%) | Fisher P=%.4g\n",
    sum(eq$is_wn), sum(!is.na(eq$BP)), 100*mean(eq$is_wn[!is.na(eq$BP)]),
    sum(ec$is_wn), sum(!is.na(ec$BP)), 100*mean(ec$is_wn[!is.na(ec$BP)]),
    fisher.test(matrix(c(sum(eq$is_wn), sum(!is.na(eq$BP))-sum(eq$is_wn),
                         sum(ec$is_wn), sum(!is.na(ec$BP))-sum(ec$is_wn)), 2))$p.value))

# 同时在全部 FinnGen 可对齐的 Q_SNP (100/101) 上重算 SBP 命中 vs 未命中的 FinnGen 异号比例
# (从原始 Table_S5 方向或全密度 FinnGen 文件皆可；这里直接输出 HapMap3 对齐数供核对)
m_fg <- merge(eq[, .(SNP, is_ex)], aaa_f[, .(SNP, A1_A = A1, A2_A = A2, Z_A = Z)], by = "SNP")
m_fg <- merge(m_fg, cad_f[, .(SNP, A1_C = A1, A2_C = A2, Z_C = Z)], by = "SNP")
sgn <- fifelse(m_fg$A1_A == m_fg$A1_C, 1, fifelse(m_fg$A1_A == m_fg$A2_C, -1, NA_real_))
m_fg[, opp_fg := (Z_A * (Z_C * sgn)) < 0]
tab_fg <- table(SBP_Full_GWS = m_fg$is_ex, OppSign_FG = m_fg$opp_fg)
print(tab_fg); print(fisher.test(tab_fg))