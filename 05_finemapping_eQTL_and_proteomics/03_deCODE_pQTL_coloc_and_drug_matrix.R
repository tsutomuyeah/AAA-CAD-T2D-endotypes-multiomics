library(data.table)
library(coloc)
library(hyprcoloc)

# ==================== 0. 路径配置 ====================
proj_dir   <- "~/CAD"
dec_dir    <- file.path(proj_dir, "deCODE_pQTL")
fg_dir     <- file.path(proj_dir, "Finngen")
ref_dir    <- file.path(proj_dir, "lava_ref")
loc_file   <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
ref_prefix <- file.path(ref_dir,  "1000G_EUR")
p0_dir     <- file.path(proj_dir, "results_P0_fixes")
p1p_dir    <- file.path(proj_dir, "results_P1_deCODE_pQTL")
dir.create(p1p_dir, showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

# ==================== 1. 扫描 deCODE_pQTL/ 目录并自动映射对应旗舰 LAVA 区块 ====================
dec_files <- sort(list.files(dec_dir, pattern = "\\.txt\\.gz$", full.names = TRUE))
stopifnot("No .txt.gz files found in deCODE_pQTL/" = length(dec_files) > 0)

# 基因 -> LAVA 区块与位点标签（涵盖全部已拷 + 推荐补拷同簇蛋白）
gene_locus_map <- data.table(
  gene = c(
    "PCSK9", "SORT1", "IL6R", "APOB", "EDN1", "CDKN2B", "MTAP",
    "MMP1", "MMP3", "MMP7", "MMP8", "MMP10", "MMP12", "MMP13", "MMP20",
    "PDGFD", "APOA5", "APOA1", "APOA4", "APOC3",
    "LRP1", "STAT6", "SMAD3", "CSK", "ULK3", "PSMA4",
    "LDLR", "APOE", "PLTP", "MMP9", "LIF", "OSM"
  ),
  locus = c(
    47L, 96L, 112L, 225L, 936L, 1398L, 1398L,
    1711L, 1711L, 1711L, 1711L, 1711L, 1711L, 1711L, 1711L,
    1712L, 1722L, 1722L, 1722L, 1722L,
    1794L, 1794L, 2071L, 2076L, 2076L, 2079L,
    2318L, 2351L, 2408L, 2408L, 2474L, 2474L
  ),
  locus_label = c(
    "1p32_PCSK9", "1p13_SORT1", "1q21_IL6R", "2p24_APOB", "6p24_PHACTR1_EDN1", "9p21_CDKN2B_AS1", "9p21_CDKN2B_AS1",
    rep("11q22.2_MMP_cluster", 8),
    "11q22.3_PDGFD", rep("11q23_APOA5_cluster", 4),
    "12q13_LRP1", "12q13_LRP1", "15q22.33_SMAD3", "15q24_CYP1A1_CSK", "15q24_CYP1A1_CSK", "15q25_CHRNA5_ADAMTS7",
    "19p13_LDLR", "19q13_APOE", "20q13_PLTP_MMP9", "20q13_PLTP_MMP9", "22q12_HORMAD2_LIF", "22q12_HORMAD2_LIF"
  )
)

parse_dec_meta <- function(fp) {
  bn <- sub("\\.txt\\.gz$", "", basename(fp))
  sp <- strsplit(bn, "_", fixed = TRUE)[[1]]
  data.table(
    filepath = fp,
    file_id  = bn,
    seqid    = paste(sp[1], sp[2], sep = "_"),
    gene     = toupper(sp[3]),
    aptamer  = paste(sp[4:length(sp)], collapse = "_")
  )
}
dec_meta <- rbindlist(lapply(dec_files, parse_dec_meta))
dec_meta <- merge(dec_meta, gene_locus_map, by = "gene", all.x = TRUE)
if (anyNA(dec_meta$locus)) {
  warning("Unmapped deCODE files skipped: ", paste(dec_meta[is.na(locus), file_id], collapse = ", "))
  dec_meta <- dec_meta[!is.na(locus)]
}
setorder(dec_meta, locus, gene, seqid)
message(sprintf("Detected %d mapped deCODE SomaScan files across %d loci:", nrow(dec_meta), uniqueN(dec_meta$locus)))
print(dec_meta[, .(locus, locus_label, gene, seqid, aptamer)])

# ==================== 2. 构建对应区块的非回文参考 SNP 表与 6 结局（Discovery / MVP / FinnGen） ====================
loci_all <- fread(loc_file)
need_loci <- sort(unique(dec_meta$locus))
loci_sub  <- loci_all[LOC %in% need_loci]

bim <- fread(paste0(ref_prefix, ".bim"), header = FALSE,
             col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
bim[, `:=`(A1_ref = toupper(A1_ref), A2_ref = toupper(A2_ref))]
bim_bi <- bim[CHR %in% 1:22 & nchar(A1_ref) == 1L & nchar(A2_ref) == 1L & !duplicated(SNP)]
bim_bi <- bim_bi[!((A1_ref == "A" & A2_ref == "T") | (A1_ref == "T" & A2_ref == "A") |
                   (A1_ref == "C" & A2_ref == "G") | (A1_ref == "G" & A2_ref == "C"))]

loc_bim <- lapply(seq_len(nrow(loci_sub)), function(i) {
  # 针对 11q22.2 MMP 簇（locus 1711），向上游扩展 300 kb 覆盖全部 MMP1/7/8/10/20 基因体
  st <- if (loci_sub$LOC[i] == 1711L) loci_sub$START[i] - 300000L else loci_sub$START[i]
  bim_bi[CHR == loci_sub$CHR[i] & BP >= st & BP <= loci_sub$STOP[i]]
})
names(loc_bim) <- as.character(loci_sub$LOC)
ref_sub  <- unique(rbindlist(loc_bim), by = "SNP")
sub_snps <- ref_sub$SNP
message(sprintf("Locked %s non-palindromic reference SNPs across %d cis-pQTL loci.",
                format(length(sub_snps), big.mark = ","), length(need_loci)))

align_to_ref <- function(dt, ref_dt) {
  if (!"MAF" %in% names(dt)) dt[, MAF := NA_real_]
  m <- merge(dt[, .(SNP, A1 = toupper(A1), A2 = toupper(A2), BETA, SE, P, N, MAF)],
             ref_dt[, .(SNP, CHR, BP, A1_ref, A2_ref)], by = "SNP")
  c1 <- chartr("ACGT", "TGCA", m$A1); c2 <- chartr("ACGT", "TGCA", m$A2)
  m[, `:=`(
    same = (A1 == A1_ref & A2 == A2_ref) | (c1 == A1_ref & c2 == A2_ref),
    flip = (A1 == A2_ref & A2 == A1_ref) | (c1 == A2_ref & c2 == A1_ref)
  )]
  m[flip == TRUE, BETA := -BETA]
  m <- m[(same | flip) & is.finite(BETA) & is.finite(SE) & SE > 0 & !duplicated(SNP)]
  m[, .(SNP, CHR, BP, A1 = A1_ref, A2 = A2_ref, BETA, SE, Z = BETA / SE, P, N, MAF)]
}

# 2.1 读取 4 结局缓存，并补抽 locus 1711 扩展段及 2071 (SMAD3) 缺失 SNP
ss6 <- readRDS(file.path(p0_dir, "P0_All100Loci_4Outcomes_Aligned.rds"))
miss_snps <- setdiff(sub_snps, ss6[["AAA_AAAgen"]]$SNP)
if (length(miss_snps) > 0) {
  message(sprintf("Extracting %d supplemental SNPs (MMP upstream / SMAD3) from 4 outcomes...", length(miss_snps)))
  ref_m <- ref_sub[SNP %chin% miss_snps]

  da <- fread(file.path(proj_dir, "meta-AAAgen-final-sumstat.txt.gz"),
              select = c("chr","pos","ref","alt","N","Effectsize","Effectsize_SD","pvalue"), showProgress = FALSE)
  setnames(da, c("CHR","BP","A2","A1","N","BETA","SE","P"))
  da <- merge(da, ref_m[, .(CHR, BP, SNP)], by = c("CHR","BP"))
  ss6[["AAA_AAAgen"]] <- unique(rbind(ss6[["AAA_AAAgen"]][, .(SNP,CHR,BP,A1,A2,BETA,SE,Z,P,N)],
                                      align_to_ref(da, ref_m)[, .(SNP,CHR,BP,A1,A2,BETA,SE,Z,P,N)]), by = "SNP")
  rm(da)

  f_ara <- file.path(proj_dir, "GCST90132314.h.tsv.gz")
  hdr <- names(fread(f_ara, nrows = 0)); pick <- function(v) intersect(v, hdr)[1]
  sel <- c(pick(c("hm_rsid","rsid","SNP")), pick(c("hm_effect_allele","effect_allele","A1")),
           pick(c("hm_other_allele","other_allele","A2")), pick(c("hm_beta","beta","BETA")),
           pick(c("standard_error","SE")), pick(c("p_value","P")))
  dc <- fread(f_ara, select = sel, na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
  setnames(dc, c("SNP","A1","A2","BETA","SE","P"))
  dc <- dc[SNP %chin% miss_snps]; dc[, N := 1165690L]
  ss6[["CAD_Aragam"]] <- unique(rbind(ss6[["CAD_Aragam"]][, .(SNP,CHR,BP,A1,A2,BETA,SE,Z,P,N)],
                                      align_to_ref(dc, ref_m)[, .(SNP,CHR,BP,A1,A2,BETA,SE,Z,P,N)]), by = "SNP")
  rm(dc)

  for (cfg in list(c("AAA_MVP", "GCST90475994.tsv.gz"), c("CAD_MVP", "GCST90475936.tsv.gz"))) {
    dm <- fread(file.path(proj_dir, cfg[2]),
                select = c("rsid","effect_allele","other_allele","odds_ratio","ci_lower","ci_upper","p_value","n"),
                na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
    dm <- dm[rsid %chin% miss_snps & is.finite(odds_ratio) & odds_ratio > 0]
    dm[, BETA := log(odds_ratio)]
    z975 <- qnorm(0.975)
    dm[, SE_ci := fifelse(is.finite(ci_upper)&is.finite(ci_lower)&ci_upper>ci_lower&ci_lower>0,
                          (log(ci_upper)-log(ci_lower))/(2*z975), NA_real_)]
    dm[, Z_p := fifelse(is.finite(p_value)&p_value>1e-300&p_value<1, abs(qnorm(p_value/2)), NA_real_)]
    dm[, SE := fifelse(is.finite(Z_p)&Z_p>0&abs(BETA)>1e-8, abs(BETA)/Z_p, SE_ci)]
    dm <- dm[is.finite(SE)&SE>0, .(SNP=rsid, A1=effect_allele, A2=other_allele, BETA, SE, P=p_value, N=as.integer(n))]
    ss6[[cfg[1]]] <- unique(rbind(ss6[[cfg[1]]][, .(SNP,CHR,BP,A1,A2,BETA,SE,Z,P,N)],
                                  align_to_ref(dm, ref_m)[, .(SNP,CHR,BP,A1,A2,BETA,SE,Z,P,N)]), by = "SNP")
    rm(dm)
  }
  gc(FALSE)
}

# 2.2 提取独立 FinnGen R13 (AAA, CAD)
load_fg_sub <- function(fname, n_tot) {
  message("Extracting FinnGen R13: ", fname)
  d <- fread(file.path(fg_dir, fname),
             select = c("ref","alt","rsids","pval","beta","sebeta","af_alt"),
             na.strings = c("NA","","NaN"), showProgress = FALSE)
  setnames(d, c("A2","A1","SNP","P","BETA","SE","EAF"))
  has_c <- grepl(",", d$SNP, fixed = TRUE)
  d_ok  <- d[!has_c & SNP %chin% sub_snps]
  if (any(has_c)) {
    dc <- d[has_c]; sp <- strsplit(dc$SNP, ",", fixed = TRUE)
    dc_e <- dc[rep(seq_len(nrow(dc)), lengths(sp))]; dc_e[, SNP := unlist(sp)]
    d_ok <- rbind(d_ok, dc_e[SNP %chin% sub_snps])
  }
  d_ok[, `:=`(N = as.integer(n_tot), MAF = pmin(EAF, 1 - EAF))]
  align_to_ref(d_ok, ref_sub)
}
ss6[["AAA_FinnGen"]] <- load_fg_sub("finngen_R13_I9_ABAORTANEUR.gz", 465124L)
ss6[["CAD_FinnGen"]] <- load_fg_sub("finngen_R13_I9_CORATHER.gz",    463134L)

# ==================== 3. 逐个 deCODE 蛋白执行 cis-pQTL 共定位 + 双臂三方 HyPrColoc + cis-MR 抑制模拟 ====================
coloc_list <- list(); ck <- 0L
hc3_list   <- list(); hk <- 0L
mr_list    <- list(); mk <- 0L

for (i in seq_len(nrow(dec_meta))) {
  r_m    <- dec_meta[i]
  loc_id <- r_m$locus
  l_snps <- loc_bim[[as.character(loc_id)]]$SNP
  ref_l  <- loc_bim[[as.character(loc_id)]]
  message(sprintf("\n[%02d/%02d] %s (%s | %s) at Locus %d (%s)",
                  i, nrow(dec_meta), r_m$gene, r_m$seqid, r_m$aptamer, loc_id, r_m$locus_label))

  # 仅读取目标区块对应染色体（加快速度、低内存），按 rsids 精准匹配
  chr_str <- paste0("chr", loci_sub[LOC == loc_id, CHR])
  dp <- fread(r_m$filepath,
              select = c("Chrom", "rsids", "effectAllele", "otherAllele", "Beta", "SE", "Pval", "N", "ImpMAF"),
              na.strings = c("NA", "", "NaN"), showProgress = FALSE)
  dp <- dp[Chrom == chr_str & !is.na(rsids) & is.finite(Beta) & is.finite(SE) & SE > 0]
  setnames(dp, c("Chrom","SNP","A1","A2","BETA","SE","P","N","MAF"))

  has_c <- grepl(",", dp$SNP, fixed = TRUE)
  dp_ok <- dp[!has_c & SNP %chin% l_snps]
  if (any(has_c)) {
    dc <- dp[has_c]; sp <- strsplit(dc$SNP, ",", fixed = TRUE)
    dc_e <- dc[rep(seq_len(nrow(dc)), lengths(sp))]; dc_e[, SNP := unlist(sp)]
    dp_ok <- rbind(dp_ok, dc_e[SNP %chin% l_snps])
  }
  rm(dp); gc(FALSE)
  dp_al <- align_to_ref(dp_ok, ref_l)

  if (nrow(dp_al) < 30L) {
    message("  Skipped: <30 matched SNPs.")
    next
  }
  min_p_pqtl <- min(dp_al$P, na.rm = TRUE)
  lead_pqtl_row <- dp_al[which.min(P)]
  message(sprintf("  Matched SNPs=%d | Lead cis-pQTL: %s (Beta=%.3f, P=%.2e, F=%.1f)",
                  nrow(dp_al), lead_pqtl_row$SNP, lead_pqtl_row$BETA, lead_pqtl_row$P, (lead_pqtl_row$Z)^2))

  # 3A. 三队列 Pairwise coloc.abf (Discovery, MVP_0Ov, FinnGen_0Ov)
  arm_defs <- list(
    list(arm = "Discovery",   aaa = "AAA_AAAgen",  cad = "CAD_Aragam",  s_a = 0.035, n_a = 1125328, s_c = 0.156, n_c = 1165690),
    list(arm = "MVP_0Ov",     aaa = "AAA_MVP",     cad = "CAD_MVP",     s_a = 0.037, n_a = 443400,  s_c = 0.293, n_c = 424341),
    list(arm = "FinnGen_0Ov", aaa = "AAA_FinnGen", cad = "CAD_FinnGen", s_a = 0.010, n_a = 465124,  s_c = 0.145, n_c = 463134)
  )

  for (ac in arm_defs) {
    da <- ss6[[ac$aaa]][SNP %chin% l_snps]
    dc <- ss6[[ac$cad]][SNP %chin% l_snps]
    sh <- sort(Reduce(intersect, list(dp_al$SNP, da$SNP, dc$SNP)))
    if (length(sh) < 30L) next

    ps <- dp_al[match(sh, SNP)]; as <- da[match(sh, SNP)]; cs <- dc[match(sh, SNP)]
    d_p <- list(beta = ps$BETA, varbeta = ps$SE^2, snp = sh, type = "quant",
                N = median(ps$N, na.rm = TRUE), MAF = pmin(pmax(ps$MAF, 0.005), 0.5), sdY = 1)
    d_a <- list(beta = as$BETA, varbeta = as$SE^2, snp = sh, type = "cc", s = ac$s_a, N = ac$n_a)
    d_c <- list(beta = cs$BETA, varbeta = cs$SE^2, snp = sh, type = "cc", s = ac$s_c, N = ac$n_c)

    ca <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(d_a, d_p))), error = function(e) NULL)
    cc <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(d_c, d_p))), error = function(e) NULL)
    if (is.null(ca) || is.null(cc)) next

    h4_a <- as.numeric(ca$summary["PP.H4.abf"]); h3_a <- as.numeric(ca$summary["PP.H3.abf"])
    h4_c <- as.numeric(cc$summary["PP.H4.abf"]); h3_c <- as.numeric(cc$summary["PP.H3.abf"])
    snp_a <- ca$results$snp[which.max(ca$results$SNP.PP.H4)]
    snp_c <- cc$results$snp[which.max(cc$results$SNP.PP.H4)]
    top_s <- if (h4_a >= h4_c) snp_a else snp_c
    ix    <- match(top_s, sh)

    # 模拟“药物抑制蛋白（降低 1 SD 血浆蛋白水平）”时的疾病效应方向与 Wald Ratio
    b_p <- ps$BETA[ix]; se_p <- ps$SE[ix]
    b_a <- as$BETA[ix]; se_a <- as$SE[ix]
    b_c <- cs$BETA[ix]; se_c <- cs$SE[ix]

    # 降低 1 SD 蛋白 -> OR_inhib = exp(-b_dis / b_p)
    w_a  <- -b_a / b_p; se_wa <- abs(se_a / b_p)
    w_c  <- -b_c / b_p; se_wc <- abs(se_c / b_p)

    ck <- ck + 1L
    coloc_list[[ck]] <- data.table(
      arm = ac$arm, locus = loc_id, locus_label = r_m$locus_label,
      gene = r_m$gene, seqid = r_m$seqid, aptamer = r_m$aptamer,
      n_snps = length(sh), min_p_pQTL = min_p_pqtl,
      PPH3_AAA = round(h3_a, 4), PPH4_AAA = round(h4_a, 4),
      PPH3_CAD = round(h3_c, 4), PPH4_CAD = round(h4_c, 4),
      top_snp = top_s,
      beta_pQTL = round(b_p, 4), p_pQTL = ps$P[ix], F_stat_pQTL = round((b_p / se_p)^2, 1),
      beta_AAA  = round(b_a, 4), p_AAA  = as$P[ix],
      beta_CAD  = round(b_c, 4), p_CAD  = cs$P[ix],
      Inhib_logOR_AAA = round(w_a, 4), Inhib_SE_AAA = round(se_wa, 4),
      Inhib_logOR_CAD = round(w_c, 4), Inhib_SE_CAD = round(se_wc, 4),
      Drug_Inhib_Profile = ifelse(w_a * w_c > 0,
                                  ifelse(w_a < 0, "Concordant_Benefit (Inhib lowers both)", "Concordant_Harm (Inhib raises both)"),
                                  ifelse(w_a < 0, "TradeOff_LowersAAA_RaisesCAD", "TradeOff_RaisesAAA_LowersCAD"))
    )

    # 3B. 双臂三方 HyPrColoc (Discovery & MVP_0Ov) + 双档先验敏感性
    if (ac$arm %in% c("Discovery", "MVP_0Ov") && min_p_pqtl < 1e-4) {
      B3 <- cbind(as$BETA, cs$BETA, ps$BETA); S3 <- cbind(as$SE, cs$SE, ps$SE)
      rownames(B3) <- rownames(S3) <- sh
      colnames(B3) <- colnames(S3) <- c(ac$aaa, ac$cad, paste0(r_m$gene, "_", r_m$seqid))

      for (pg in list(c(1e-4, 0.02, "Main"), c(1e-5, 0.005, "Strict"))) {
        hc <- tryCatch(hyprcoloc(B3, S3, trait.names = colnames(B3), snp.id = sh,
                                 binary.outcomes = c(1L, 1L, 0L), bb.alg = TRUE,
                                 prior.1 = as.numeric(pg[1]), prior.c = as.numeric(pg[2])),
                       error = function(e) NULL)
        if (!is.null(hc) && !is.null(hc$results) && nrow(hc$results) > 0) {
          rd <- as.data.table(hc$results)
          rd[, `:=`(arm = ac$arm, prior_tier = pg[3], locus = loc_id, locus_label = r_m$locus_label,
                    gene = r_m$gene, seqid = r_m$seqid, aptamer = r_m$aptamer,
                    beta_pQTL = ps[match(candidate_snp, SNP), BETA],
                    beta_AAA  = as[match(candidate_snp, SNP), BETA],
                    beta_CAD  = cs[match(candidate_snp, SNP), BETA])]
          hk <- hk + 1L; hc3_list[[hk]] <- rd
        }
      }
    }

    # 3C. 严格基于 cis-pQTL 先导变异 (P < 5e-8) 的单工具 cis-MR（独立于疾病端挑 SNP，防赢家诅咒）
    if (lead_pqtl_row$P < 5e-8 && lead_pqtl_row$SNP %chin% sh) {
      ix0 <- match(lead_pqtl_row$SNP, sh)
      bp0 <- ps$BETA[ix0]; sep0 <- ps$SE[ix0]
      ba0 <- as$BETA[ix0]; sea0 <- as$SE[ix0]
      bc0 <- cs$BETA[ix0]; sec0 <- cs$SE[ix0]
      wa0 <- -ba0 / bp0; se_wa0 <- abs(sea0 / bp0); p_wa0 <- 2 * pnorm(-abs(wa0 / se_wa0))
      wc0 <- -bc0 / bp0; se_wc0 <- abs(sec0 / bp0); p_wc0 <- 2 * pnorm(-abs(wc0 / se_wc0))
      mk <- mk + 1L
      mr_list[[mk]] <- data.table(
        arm = ac$arm, locus = loc_id, locus_label = r_m$locus_label,
        gene = r_m$gene, seqid = r_m$seqid, aptamer = r_m$aptamer,
        iv_snp = lead_pqtl_row$SNP, p_pQTL = ps$P[ix0], F_stat = round((bp0 / sep0)^2, 1),
        Inhib_OR_AAA = round(exp(wa0), 3), CI_lo_AAA = round(exp(wa0 - 1.96*se_wa0), 3),
        CI_hi_AAA = round(exp(wa0 + 1.96*se_wa0), 3), P_MR_AAA = p_wa0,
        Inhib_OR_CAD = round(exp(wc0), 3), CI_lo_CAD = round(exp(wc0 - 1.96*se_wc0), 3),
        CI_hi_CAD = round(exp(wc0 + 1.96*se_wc0), 3), P_MR_CAD = p_wc0,
        Direction_Class = ifelse(wa0 * wc0 > 0,
                                 ifelse(wa0 < 0, "Concordant_Benefit", "Concordant_Harm"),
                                 ifelse(wa0 < 0, "TradeOff_LowersAAA_RaisesCAD", "TradeOff_RaisesAAA_LowersCAD"))
      )
    }
  }
}

coloc_dt <- rbindlist(coloc_list, fill = TRUE)
hc3_dt   <- rbindlist(hc3_list,   fill = TRUE)
mr_dt    <- rbindlist(mr_list,    fill = TRUE)

setorder(coloc_dt, locus, gene, seqid, arm)
fwrite(coloc_dt, file.path(p1p_dir, "P1_deCODE_pQTL_Pairwise_ColocABF.tsv"), sep = "\t")
fwrite(hc3_dt,   file.path(p1p_dir, "P1_deCODE_pQTL_3Way_HyPrColoc.tsv"),    sep = "\t")
fwrite(mr_dt,    file.path(p1p_dir, "P1_deCODE_pQTL_cisMR_DrugInhibMatrix.tsv"), sep = "\t")

message("\n=== Script 14 (P1 deCODE pQTL) Complete! ===")
message("--- Top Colocalized Plasma Proteins (Discovery, PPH4_AAA>=0.50 or PPH4_CAD>=0.50) ---")
print(coloc_dt[arm == "Discovery" & (PPH4_AAA >= 0.50 | PPH4_CAD >= 0.50),
               .(locus, gene, seqid, PPH4_AAA, PPH4_CAD, top_snp, F_stat_pQTL,
                 Inhib_logOR_AAA, Inhib_logOR_CAD, Drug_Inhib_Profile)])

message("\n--- High-Confidence 3-Way HyPrColoc (Main Prior, PP >= 0.50) ---")
print(hc3_dt[prior_tier == "Main" & posterior_prob >= 0.50,
             .(arm, locus, gene, seqid, traits, PP = round(posterior_prob, 4),
               candidate_snp, beta_pQTL = round(beta_pQTL, 3),
               beta_AAA = round(beta_AAA, 3), beta_CAD = round(beta_CAD, 3))])