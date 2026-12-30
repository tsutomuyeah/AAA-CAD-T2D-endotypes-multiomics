library(data.table)
library(coloc)
library(hyprcoloc)

# ==================== 0. 路径与 26 个核心区块定义 ====================
proj_dir   <- "~/CAD"
gtex_dir   <- file.path(proj_dir, "GTEx")
ref_dir    <- file.path(proj_dir, "lava_ref")
loc_file   <- file.path(ref_dir,  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
ref_prefix <- file.path(ref_dir,  "1000G_EUR")
p0_dir     <- file.path(proj_dir, "results_P0_fixes")
p1_dir     <- file.path(proj_dir, "results_P1_GTEx_eQTL")
ext_dir    <- file.path(p1_dir,   "extracted_gtex_26loci")
dir.create(ext_dir, showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(8L, parallel::detectCores() - 1L))

loci_all   <- fread(loc_file)
phactr_loc <- loci_all[CHR == 6 & START <= 12903957 & STOP >= 12903957, LOC][1]

# 26 个核心区块（24 旗舰 + 4q31 ZNF827 + 15q22.33 SMAD3）
target26 <- data.table(
  locus = c(112, 96, 47, 2351, 2137, 1722, 1264, 2318, 1351, 1468, 225,
            1398, 1084, 2474, 1581, 1852,
            1711, 1712, 1519, 2076, 1949,
            2079, 1794, phactr_loc, 731, 2071),
  gene_label = c(
    "1q21_IL6R", "1p13_SORT1", "1p32_PCSK9", "19q13_APOE", "16q13_CETP",
    "11q23_APOA5", "8p21_LPL", "19p13_LDLR", "8q24_TRIB1", "9q33_DAB2IP", "2p24_APOB",
    "9p21_CDKN2B_AS1", "6q25_LPA", "22q12_HORMAD2_LIF", "10q24_CNNM2", "12q24_SCARB1",
    "11q22.2_MMP1_3_12", "11q22.3_PDGFD", "10p11_JCAD", "15q24_CYP1A1_CSK", "13q34_COL4A2_dn",
    "15q25_CHRNA5_ADAMTS7", "12q13_LRP1", "6p24_PHACTR1_EDN1", "4q31_ZNF827", "15q22.33_SMAD3"
  )
)
target26 <- merge(target26, loci_all[, .(locus = LOC, chr = CHR, start = START, stop = STOP)],
                  by = "locus", sort = FALSE)

# ==================== 1. 准备 26 区块的非回文参考 SNP 与 4 结局对齐数据 ====================
bim <- fread(paste0(ref_prefix, ".bim"), header = FALSE,
             col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
bim[, `:=`(A1_ref = toupper(A1_ref), A2_ref = toupper(A2_ref))]
bim_bi <- bim[CHR %in% 1:22 & nchar(A1_ref) == 1L & nchar(A2_ref) == 1L & !duplicated(SNP)]
bim_bi <- bim_bi[!((A1_ref == "A" & A2_ref == "T") | (A1_ref == "T" & A2_ref == "A") |
                   (A1_ref == "C" & A2_ref == "G") | (A1_ref == "G" & A2_ref == "C"))]

loc_bim <- lapply(seq_len(nrow(target26)), function(i) {
  bim_bi[CHR == target26$chr[i] & BP >= target26$start[i] & BP <= target26$stop[i]]
})
names(loc_bim) <- as.character(target26$locus)
ref26 <- unique(rbindlist(loc_bim), by = "SNP")
snps26 <- ref26$SNP
snp_list_f <- file.path(ext_dir, "target26_rsids.txt")
writeLines(snps26, snp_list_f)
message(sprintf("Locked %s non-palindromic SNPs across 26 target loci.", format(length(snps26), big.mark = ",")))

# 加载已缓存 100 区块结局（并补齐 locus 2071 SMAD3）
ss4 <- readRDS(file.path(p0_dir, "P0_All100Loci_4Outcomes_Aligned.rds"))
sm_snps <- setdiff(loc_bim[["2071"]]$SNP, ss4[["AAA_AAAgen"]]$SNP)
align_to_ref <- function(dt, ref_dt) {
  m <- merge(dt[, .(SNP, A1 = toupper(A1), A2 = toupper(A2), BETA, SE, P, N)],
             ref_dt[, .(SNP, CHR, BP, A1_ref, A2_ref)], by = "SNP")
  c1 <- chartr("ACGT", "TGCA", m$A1); c2 <- chartr("ACGT", "TGCA", m$A2)
  m[, `:=`(
    same = (A1 == A1_ref & A2 == A2_ref) | (c1 == A1_ref & c2 == A2_ref),
    flip = (A1 == A2_ref & A2 == A1_ref) | (c1 == A2_ref & c2 == A1_ref)
  )]
  m[flip == TRUE, BETA := -BETA]
  m <- m[(same | flip) & is.finite(BETA) & is.finite(SE) & SE > 0 & !duplicated(SNP)]
  m[, .(SNP, CHR, BP, A1 = A1_ref, A2 = A2_ref, BETA, SE, Z = BETA / SE, P, N)]
}
if (length(sm_snps) > 0) {
  message("Appending locus 2071 (SMAD3) to 4 outcome tables...")
  ref_sm <- loc_bim[["2071"]]
  da <- fread(file.path(proj_dir, "meta-AAAgen-final-sumstat.txt.gz"),
              select = c("chr","pos","ref","alt","N","Effectsize","Effectsize_SD","pvalue"), showProgress = FALSE)
  setnames(da, c("CHR","BP","A2","A1","N","BETA","SE","P"))
  da <- merge(da, ref_sm[, .(CHR, BP, SNP)], by = c("CHR","BP"))
  ss4[["AAA_AAAgen"]] <- unique(rbind(ss4[["AAA_AAAgen"]], align_to_ref(da, ref_sm)), by = "SNP"); rm(da)

  f_ara <- file.path(proj_dir, "GCST90132314.h.tsv.gz")
  hdr <- names(fread(f_ara, nrows = 0)); pick <- function(v) intersect(v, hdr)[1]
  sel <- c(pick(c("hm_rsid","rsid","SNP")), pick(c("hm_effect_allele","effect_allele","A1")),
           pick(c("hm_other_allele","other_allele","A2")), pick(c("hm_beta","beta","BETA")),
           pick(c("standard_error","SE")), pick(c("p_value","P")))
  dc <- fread(f_ara, select = sel, na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
  setnames(dc, c("SNP","A1","A2","BETA","SE","P"))
  dc <- dc[SNP %chin% ref_sm$SNP]; dc[, N := 1165690L]
  ss4[["CAD_Aragam"]] <- unique(rbind(ss4[["CAD_Aragam"]], align_to_ref(dc, ref_sm)), by = "SNP"); rm(dc)

  for (cfg in list(c("AAA_MVP", "GCST90475994.tsv.gz"), c("CAD_MVP", "GCST90475936.tsv.gz"))) {
    dm <- fread(file.path(proj_dir, cfg[2]),
                select = c("rsid","effect_allele","other_allele","odds_ratio","ci_lower","ci_upper","p_value","n"),
                na.strings = c("NA","#NA","","NaN"), showProgress = FALSE)
    dm <- dm[rsid %chin% ref_sm$SNP & is.finite(odds_ratio) & odds_ratio > 0]
    dm[, BETA := log(odds_ratio)]
    z975 <- qnorm(0.975)
    dm[, SE_ci := fifelse(is.finite(ci_upper)&is.finite(ci_lower)&ci_upper>ci_lower&ci_lower>0,
                          (log(ci_upper)-log(ci_lower))/(2*z975), NA_real_)]
    dm[, Z_p := fifelse(is.finite(p_value)&p_value>1e-300&p_value<1, abs(qnorm(p_value/2)), NA_real_)]
    dm[, SE := fifelse(is.finite(Z_p)&Z_p>0&abs(BETA)>1e-8, abs(BETA)/Z_p, SE_ci)]
    dm <- dm[is.finite(SE)&SE>0, .(SNP=rsid, A1=effect_allele, A2=other_allele, BETA, SE, P=p_value, N=as.integer(n))]
    ss4[[cfg[1]]] <- unique(rbind(ss4[[cfg[1]]], align_to_ref(dm, ref_sm)), by = "SNP"); rm(dm)
  }
  gc(FALSE)
}

# ==================== 2. 流式抽提 5 个 GTEx 组织在 26 区块的全部 cis-eQTL（极低内存） ====================
tissues <- c("Artery_Aorta", "Artery_Coronary", "Artery_Tibial", "Liver", "Whole_Blood")
for (tis in tissues) {
  in_gz  <- file.path(gtex_dir, paste0(tis, ".tsv.gz"))
  out_tz <- file.path(ext_dir,  paste0(tis, "_26loci.tsv.gz"))
  if (!file.exists(out_tz)) {
    message(sprintf("Streaming filter GTEx/%s.tsv.gz -> 26 loci (~30s)...", tis))
    cmd <- sprintf(
      "gzcat %s | LC_ALL=C awk -F'\\t' 'NR==FNR{a[$1]=1;next} FNR==1{for(i=1;i<=NF;i++) if($i==\"rsid\") c=i; print; next} ($c in a)' %s - | gzip > %s",
      shQuote(in_gz), shQuote(snp_list_f), shQuote(out_tz)
    )
    ret <- system(cmd)
    stopifnot("awk stream extraction failed" = ret == 0L)
  }
}

# ==================== 3. 5 组织 × 26 区块 Pairwise coloc.abf + 双臂三方 HyPrColoc ====================
coloc_rows <- list(); ck <- 0L
hc3_rows   <- list(); hk <- 0L
ct_store   <- list() # 保存每个组织对齐后的全量 eQTL 供跨组织异质性矩阵使用

for (tis in tissues) {
  message(sprintf("\n=== Running cis-eQTL Colocalization: %s ===", tis))
  gt <- fread(file.path(ext_dir, paste0(tis, "_26loci.tsv.gz")),
              select = c("rsid", "gene_id", "ref", "alt", "beta", "se", "pvalue", "maf", "an", "type"),
              na.strings = c("NA", "", "NaN"), showProgress = FALSE)
  gt <- gt[type == "SNP" & is.finite(beta) & is.finite(se) & se > 0 & is.finite(pvalue)]
  gt[, `:=`(A1 = toupper(alt), A2 = toupper(ref), N = as.integer(round(an / 2)))]
  # 统一对齐至 1000G A1_ref
  gt <- merge(gt[, .(SNP = rsid, gene_id, A1, A2, BETA = beta, SE = se, P = pvalue, MAF = maf, N)],
              ref26[, .(SNP, CHR, BP, A1_ref, A2_ref)], by = "SNP")
  c1 <- chartr("ACGT", "TGCA", gt$A1); c2 <- chartr("ACGT", "TGCA", gt$A2)
  gt[, `:=`(
    same = (A1 == A1_ref & A2 == A2_ref) | (c1 == A1_ref & c2 == A2_ref),
    flip = (A1 == A2_ref & A2 == A1_ref) | (c1 == A2_ref & c2 == A1_ref)
  )]
  gt[flip == TRUE, BETA := -BETA]
  gt <- gt[same | flip]
  gt <- gt[!duplicated(paste(gene_id, SNP, sep = "|"))]
  ct_store[[tis]] <- gt[, .(SNP, gene_id, BETA, SE, P, N)]

  for (i in seq_len(nrow(target26))) {
    loc_id <- target26$locus[i]
    g_lab  <- target26$gene_label[i]
    l_snps <- loc_bim[[as.character(loc_id)]]$SNP
    gt_loc <- gt[SNP %chin% l_snps]
    if (nrow(gt_loc) == 0) next

    # 仅对区块内存在显著 cis-eQTL (min P < 1e-4) 的基因执行共定位
    sig_genes <- gt_loc[, .(min_p = min(P), n_snp = .N), by = gene_id][min_p < 1e-4 & n_snp >= 30L, gene_id]
    if (length(sig_genes) == 0) next

    da_d <- ss4[["AAA_AAAgen"]][SNP %chin% l_snps]
    dc_d <- ss4[["CAD_Aragam"]][SNP %chin% l_snps]
    da_m <- ss4[["AAA_MVP"]][SNP %chin% l_snps]
    dc_m <- ss4[["CAD_MVP"]][SNP %chin% l_snps]

    for (gid in sig_genes) {
      ge <- gt_loc[gene_id == gid]
      sh_d <- sort(Reduce(intersect, list(ge$SNP, da_d$SNP, dc_d$SNP)))
      if (length(sh_d) < 30L) next

      e_sub <- ge[match(sh_d, SNP)]
      a_sub <- da_d[match(sh_d, SNP)]
      c_sub <- dc_d[match(sh_d, SNP)]

      d_eqtl <- list(beta = e_sub$BETA, varbeta = e_sub$SE^2, snp = sh_d, type = "quant",
                     N = median(e_sub$N, na.rm = TRUE), MAF = pmin(pmax(e_sub$MAF, 0.005), 0.5), sdY = 1)
      d_aaa  <- list(beta = a_sub$BETA, varbeta = a_sub$SE^2, snp = sh_d, type = "cc", s = 0.035, N = 1125328)
      d_cad  <- list(beta = c_sub$BETA, varbeta = c_sub$SE^2, snp = sh_d, type = "cc", s = 0.156, N = 1165690)

      ca <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(d_aaa, d_eqtl))), error = function(e) NULL)
      cc <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(d_cad, d_eqtl))), error = function(e) NULL)
      if (is.null(ca) || is.null(cc)) next

      pp4_a <- as.numeric(ca$summary["PP.H4.abf"]); pp3_a <- as.numeric(ca$summary["PP.H3.abf"])
      pp4_c <- as.numeric(cc$summary["PP.H4.abf"]); pp3_c <- as.numeric(cc$summary["PP.H3.abf"])

      # 提取各自 H4 最高后验变异及三方效应符号
      top_a <- ca$results$snp[which.max(ca$results$SNP.PP.H4)]
      top_c <- cc$results$snp[which.max(cc$results$SNP.PP.H4)]
      lead_s <- if (pp4_a >= pp4_c) top_a else top_c
      idx_l  <- match(lead_s, sh_d)

      ck <- ck + 1L
      coloc_rows[[ck]] <- data.table(
        tissue = tis, locus = loc_id, gene_label = g_lab, gene_id = gid,
        n_snps = length(sh_d), min_p_eQTL = min(e_sub$P),
        PPH3_AAA = round(pp3_a, 4), PPH4_AAA = round(pp4_a, 4),
        PPH3_CAD = round(pp3_c, 4), PPH4_CAD = round(pp4_c, 4),
        top_snp = lead_s,
        beta_eQTL = round(e_sub$BETA[idx_l], 4), p_eQTL = e_sub$P[idx_l],
        beta_AAA  = round(a_sub$BETA[idx_l], 4), p_AAA  = a_sub$P[idx_l],
        beta_CAD  = round(c_sub$BETA[idx_l], 4), p_CAD  = c_sub$P[idx_l],
        eQTL_AAA_dir = ifelse(e_sub$BETA[idx_l] * a_sub$BETA[idx_l] > 0, "HigherExpr_HigherAAA", "HigherExpr_LowerAAA"),
        eQTL_CAD_dir = ifelse(e_sub$BETA[idx_l] * c_sub$BETA[idx_l] > 0, "HigherExpr_HigherCAD", "HigherExpr_LowerCAD"),
        AAA_CAD_dir  = ifelse(a_sub$BETA[idx_l] * c_sub$BETA[idx_l] > 0, "Concordant", "Antagonistic")
      )

      # 对任一病达到 PPH4 >= 0.50 的基因，在 Discovery 和零重叠 MVP 上运行三方 HyPrColoc (AAA + CAD + eQTL)
      if (pp4_a >= 0.50 || pp4_c >= 0.50) {
        for (arm_cfg in list(list(arm = "Discovery", da = da_d, dc = dc_d, nm = c("AAA_Disc","CAD_Disc",tis)),
                             list(arm = "MVP_0Ov",   da = da_m, dc = dc_m, nm = c("AAA_MVP", "CAD_MVP", tis)))) {
          sh3 <- sort(Reduce(intersect, list(ge$SNP, arm_cfg$da$SNP, arm_cfg$dc$SNP)))
          if (length(sh3) < 30L) next
          B3 <- cbind(arm_cfg$da[match(sh3, SNP), BETA], arm_cfg$dc[match(sh3, SNP), BETA], ge[match(sh3, SNP), BETA])
          S3 <- cbind(arm_cfg$da[match(sh3, SNP), SE],   arm_cfg$dc[match(sh3, SNP), SE],   ge[match(sh3, SNP), SE])
          rownames(B3) <- rownames(S3) <- sh3; colnames(B3) <- colnames(S3) <- arm_cfg$nm
          hc <- tryCatch(hyprcoloc(B3, S3, trait.names = arm_cfg$nm, snp.id = sh3,
                                   binary.outcomes = c(1L, 1L, 0L), bb.alg = TRUE,
                                   prior.1 = 1e-4, prior.c = 0.02), error = function(e) NULL)
          if (!is.null(hc) && !is.null(hc$results) && nrow(hc$results) > 0) {
            rd <- as.data.table(hc$results)
            rd[, `:=`(tissue = tis, locus = loc_id, gene_label = g_lab, gene_id = gid, arm = arm_cfg$arm,
                      beta_eQTL = ge[match(candidate_snp, SNP), BETA],
                      beta_AAA  = arm_cfg$da[match(candidate_snp, SNP), BETA],
                      beta_CAD  = arm_cfg$dc[match(candidate_snp, SNP), BETA])]
            hk <- hk + 1L; hc3_rows[[hk]] <- rd
          }
        }
      }
    }
  }
}

coloc_dt <- rbindlist(coloc_rows, fill = TRUE)
hc3_dt   <- rbindlist(hc3_rows,   fill = TRUE)
setorder(coloc_dt, locus, -PPH4_AAA, -PPH4_CAD)
fwrite(coloc_dt, file.path(p1_dir, "P1_GTEx5_Pairwise_ColocABF_26Loci.tsv"), sep = "\t")
fwrite(hc3_dt,   file.path(p1_dir, "P1_GTEx5_3Way_HyPrColoc_26Loci.tsv"),   sep = "\t")

# ==================== 4. 跨组织效应异质性检验（Cochran Q + 两两 Aorta vs Coronary 检验 + 可选 mashr） ====================
message("\n=== Module 4: Formal Cross-Tissue eQTL Heterogeneity Analysis (5 Tissues) ===")
sig_pairs <- unique(coloc_dt[PPH4_AAA >= 0.50 | PPH4_CAD >= 0.50, .(locus, gene_label, gene_id, SNP = top_snp)])
if (nrow(sig_pairs) > 0) {
  het_rows <- list(); rk <- 0L
  b_mat_list <- list(); s_mat_list <- list(); pair_keys <- character()

  for (k in seq_len(nrow(sig_pairs))) {
    gid <- sig_pairs$gene_id[k]; snp <- sig_pairs$SNP[k]
    b_vec <- setNames(rep(NA_real_, length(tissues)), tissues)
    s_vec <- setNames(rep(NA_real_, length(tissues)), tissues)
    p_vec <- setNames(rep(NA_real_, length(tissues)), tissues)
    for (tis in tissues) {
      hit <- ct_store[[tis]][gene_id == gid & SNP == snp]
      if (nrow(hit) > 0) { b_vec[tis] <- hit$BETA[1]; s_vec[tis] <- hit$SE[1]; p_vec[tis] <- hit$P[1] }
    }
    # 动脉三组织内部异质性 Cochran's Q (Aorta / Coronary / Tibial)
    art_t <- c("Artery_Aorta", "Artery_Coronary", "Artery_Tibial")
    ok_a  <- is.finite(b_vec[art_t]) & is.finite(s_vec[art_t]) & s_vec[art_t] > 0
    q_art <- NA_real_; p_q_art <- NA_real_
    if (sum(ok_a) >= 2L) {
      w <- 1 / (s_vec[art_t][ok_a]^2); b <- b_vec[art_t][ok_a]
      b_fe <- sum(w * b) / sum(w)
      q_art <- sum(w * (b - b_fe)^2)
      p_q_art <- pchisq(q_art, df = sum(ok_a) - 1L, lower.tail = FALSE)
    }
    # 显式检验 Aorta vs Coronary 两两效应差（避免“Aorta 显著 vs Coronary 阴性”假推断）
    z_ac <- if (all(is.finite(c(b_vec["Artery_Aorta"], b_vec["Artery_Coronary"])))) {
      (b_vec["Artery_Aorta"] - b_vec["Artery_Coronary"]) / sqrt(s_vec["Artery_Aorta"]^2 + s_vec["Artery_Coronary"]^2)
    } else NA_real_

    # 全 5 组织异质性 Cochran's Q
    ok_5 <- is.finite(b_vec) & is.finite(s_vec) & s_vec > 0
    q_5 <- NA_real_; p_q_5 <- NA_real_
    if (sum(ok_5) >= 2L) {
      w5 <- 1 / (s_vec[ok_5]^2); b5 <- b_vec[ok_5]
      b_fe5 <- sum(w5 * b5) / sum(w5)
      q_5 <- sum(w5 * (b5 - b_fe5)^2)
      p_q_5 <- pchisq(q_5, df = sum(ok_5) - 1L, lower.tail = FALSE)
    }

    rk <- rk + 1L
    het_rows[[rk]] <- data.table(
      locus = sig_pairs$locus[k], gene_label = sig_pairs$gene_label[k], gene_id = gid, SNP = snp,
      beta_Aorta = round(b_vec["Artery_Aorta"], 4),       se_Aorta = round(s_vec["Artery_Aorta"], 4),       p_Aorta = p_vec["Artery_Aorta"],
      beta_Coronary = round(b_vec["Artery_Coronary"], 4), se_Coronary = round(s_vec["Artery_Coronary"], 4), p_Coronary = p_vec["Artery_Coronary"],
      beta_Tibial = round(b_vec["Artery_Tibial"], 4),     se_Tibial = round(s_vec["Artery_Tibial"], 4),     p_Tibial = p_vec["Artery_Tibial"],
      beta_Liver = round(b_vec["Liver"], 4),              se_Liver = round(s_vec["Liver"], 4),              p_Liver = p_vec["Liver"],
      beta_Blood = round(b_vec["Whole_Blood"], 4),        se_Blood = round(s_vec["Whole_Blood"], 4),        p_Blood = p_vec["Whole_Blood"],
      P_diff_Aorta_vs_Coronary = if (is.finite(z_ac)) 2 * pnorm(-abs(z_ac)) else NA_real_,
      Q_3Arteries = round(q_art, 2), P_het_3Arteries = p_q_art,
      Q_5Tissues  = round(q_5, 2),   P_het_5Tissues  = p_q_5
    )
    if (all(ok_5)) {
      b_mat_list[[length(b_mat_list) + 1L]] <- b_vec
      s_mat_list[[length(s_mat_list) + 1L]] <- s_vec
      pair_keys <- c(pair_keys, paste(sig_pairs$gene_label[k], gid, snp, sep = "|"))
    }
  }
  het_dt <- rbindlist(het_rows, fill = TRUE)

  # 若本机已安装 mashr，自动在 5 组织完整矩阵上运行 mashr (canonical + data-driven) 输出后验均值与 lfsr
  if (requireNamespace("mashr", quietly = TRUE) && length(b_mat_list) >= 10L) {
    message("mashr detected — running 5-tissue empirical Bayes mashr sharing analysis...")
    B_m <- do.call(rbind, b_mat_list); S_m <- do.call(rbind, s_mat_list)
    rownames(B_m) <- rownames(S_m) <- pair_keys
    md  <- mashr::mash_set_data(B_m, S_m)
    U_c <- mashr::cov_canonical(md)
    m_fit <- mashr::mash(md, U_c)
    pm <- as.data.table(mashr::get_pm(m_fit), keep.rownames = "pair_key")
    lf <- as.data.table(mashr::get_lfsr(m_fit), keep.rownames = "pair_key")
    setnames(pm, tissues, paste0("mash_pm_", tissues))
    setnames(lf, tissues, paste0("mash_lfsr_", tissues))
    fwrite(merge(pm, lf, by = "pair_key"), file.path(p1_dir, "P1_GTEx5_mashr_Posterior_5Tissues.tsv"), sep = "\t")
  } else {
    message("Note: mashr not installed (or <10 complete 5-tissue pairs); Cochran Q & pairwise Wald tests saved cleanly.")
  }

  fwrite(het_dt, file.path(p1_dir, "P1_GTEx5_CrossTissue_Heterogeneity.tsv"), sep = "\t")
}

message("\n=== Script 12 (P1 GTEx 5-Tissue eQTL Coloc) Complete! ===")
message("Top colocalized cis-eQTLs (PPH4_AAA >= 0.80 or PPH4_CAD >= 0.80):")
print(coloc_dt[PPH4_AAA >= 0.80 | PPH4_CAD >= 0.80,
               .(tissue, locus, gene_label, gene_id, PPH4_AAA, PPH4_CAD, top_snp,
                 beta_eQTL, beta_AAA, beta_CAD, AAA_CAD_dir)][1:min(30, .N)])
# 直接提取 m_fit$result 后验均值、后验标准误与 lfsr（不依赖命名空间前缀）
pm <- as.data.table(m_fit$result$PosteriorMean, keep.rownames = "pair_key")
ps <- as.data.table(m_fit$result$PosteriorSD,   keep.rownames = "pair_key")
lf <- as.data.table(m_fit$result$lfsr,          keep.rownames = "pair_key")

setnames(pm, tissues, paste0("mash_pm_",   tissues))
setnames(ps, tissues, paste0("mash_psd_",  tissues))
setnames(lf, tissues, paste0("mash_lfsr_", tissues))

mash_out <- Reduce(function(x, y) merge(x, y, by = "pair_key"), list(pm, ps, lf))
fwrite(mash_out, file.path(p1_dir, "P1_GTEx5_mashr_Posterior_5Tissues.tsv"), sep = "\t")
fwrite(het_dt,   file.path(p1_dir, "P1_GTEx5_CrossTissue_Heterogeneity.tsv"), sep = "\t")

message("=== Saved mashr & Cross-Tissue Heterogeneity tables! ===")
print(coloc_dt[PPH4_AAA >= 0.80 | PPH4_CAD >= 0.80,
               .(tissue, locus, gene_label, gene_id, PPH4_AAA, PPH4_CAD, top_snp,
                 beta_eQTL, beta_AAA, beta_CAD, AAA_CAD_dir)][1:min(30, .N)])