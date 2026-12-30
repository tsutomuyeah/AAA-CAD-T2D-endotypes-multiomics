library(data.table)
library(GenomicSEM)

# ==================== 0. 路径设置（按需修改） ====================
proj_dir   <- "~/CAD"
hm3_dir    <- file.path(proj_dir, "hm3_slim")
munge_dir  <- file.path(proj_dir, "munged_estbb")
out_dir    <- file.path(proj_dir, "results_phase1")
hm3_list   <- file.path(proj_dir, "w_hm3.snplist")
ld_dir     <- file.path(proj_dir, "eur_w_ld_chr")
mf_estbb   <- file.path(proj_dir, "Tambets_EstBB_249_manifest.tsv")
mf_metaeur <- file.path(proj_dir, "Tambets_meta_EUR_249_manifest.tsv")

dir.create(munge_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_dir,   showWarnings = FALSE, recursive = TRUE)
setDTthreads(max(1L, parallel::detectCores() - 1L))

# ==================== 1. 匹配文件与代谢物注释 ====================
mf <- fread(mf_estbb)
files <- list.files(hm3_dir, pattern = "_hm3\\.tsv\\.gz$", full.names = TRUE)
file_dt <- data.table(
  file_path = files,
  study_accession = sub(".*(GCST[0-9]+).*", "\\1", basename(files))
)
file_dt <- merge(file_dt, mf, by = "study_accession", all = FALSE)
message(sprintf("Matched %d / %d EstBB hm3 files with manifest.", nrow(file_dt), nrow(mf)))
stopifnot(nrow(file_dt) > 0)

# ==================== 2. 批量 GenomicSEM::munge() ====================
old_wd <- getwd()
setwd(munge_dir)
on.exit(setwd(old_wd), add = TRUE)

todo <- file_dt[!file.exists(file.path(munge_dir, paste0(biomarker_id, ".sumstats.gz")))]
if (nrow(todo) > 0) {
  message(sprintf("Munging %d traits (skipping %d already done)...", nrow(todo), nrow(file_dt) - nrow(todo)))
  # 分批 munge（每批 25 个）以保持低内存占用
  batches <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / 25))
  for (b in seq_along(batches)) {
    idx <- batches[[b]]
    message(sprintf("  Munge batch %d/%d (%d traits)...", b, length(batches), length(idx)))
    munge(
      files       = todo$file_path[idx],
      hm3         = hm3_list,
      trait.names = todo$biomarker_id[idx],
      N           = todo$sample_size[idx],
      maf.filter  = 0.01,
      log.name    = paste0("munge_batch_", b)
    )
  }
} else {
  message("All traits already munged.")
}
setwd(old_wd)

# ==================== 3. 读取 LD scores（剔除 MHC 区域） ====================
ld_files <- file.path(ld_dir, paste0(1:22, ".l2.ldscore.gz"))
m_files  <- file.path(ld_dir, paste0(1:22, ".l2.M_5_50"))
ld_dt <- rbindlist(lapply(ld_files, fread))
M_tot <- sum(sapply(m_files, function(x) as.numeric(readLines(x, n = 1))))
# 剔除 MHC 区域 (chr6: 25–34 Mb, GRCh37 坐标与 eur_w_ld_chr 一致)
ld_dt <- ld_dt[!(CHR == 6 & BP >= 25e6 & BP <= 34e6)]
ld_dt <- ld_dt[!duplicated(SNP)]
setkey(ld_dt, SNP)
message(sprintf("Loaded %s non-MHC LD score SNPs; M = %s", format(nrow(ld_dt), big.mark = ","), format(M_tot, big.mark = ",")))

# ==================== 4. 载入 249 个 munged Z-score 矩阵 ====================
traits <- file_dt$biomarker_id
n_tr   <- length(traits)
n_snp  <- nrow(ld_dt)

Z_mat <- matrix(NA_real_, nrow = n_snp, ncol = n_tr, dimnames = list(ld_dt$SNP, traits))
N_vec <- numeric(n_tr); names(N_vec) <- traits

message("Loading munged Z-scores into aligned matrix...")
for (j in seq_along(traits)) {
  ss <- fread(file.path(munge_dir, paste0(traits[j], ".sumstats.gz")), select = c("SNP", "N", "Z"))
  ss <- ss[is.finite(Z) & is.finite(N)]
  m_idx <- match(ss$SNP, ld_dt$SNP)
  ok <- !is.na(m_idx)
  Z_mat[m_idx[ok], j] <- ss$Z[ok]
  N_vec[j] <- median(ss$N[ok], na.rm = TRUE)
}

# 仅保留在所有 249 个 EstBB 性状中均无缺失的共有 SNP（通常 > 105 万）
keep_snp <- rowSums(is.na(Z_mat)) == 0L
Z_mat <- Z_mat[keep_snp, , drop = FALSE]
l2    <- ld_dt$L2[keep_snp]
l2_w  <- pmax(l2, 1.0)
message(sprintf("Common non-missing HapMap3 SNPs across all %d traits: %s", n_tr, format(nrow(Z_mat), big.mark = ",")))

# ==================== 5. 向量化 LDSC：单变量 h2 与 249×249 rg ====================
wls_1d <- function(x, y, w) {
  sw <- sum(w); swx <- sum(w * x); swxx <- sum(w * x * x)
  swy <- sum(w * y); swxy <- sum(w * x * y)
  den <- sw * swxx - swx^2
  c(slope = (sw * swxy - swx * swy) / den, intercept = (swxx * swy - swx * swxy) / den)
}

h2_vec  <- numeric(n_tr); names(h2_vec)  <- traits
int_vec <- numeric(n_tr); names(int_vec) <- traits
chi_cap <- max(80, 0.001 * median(N_vec))  # 对 N=185352 约为 185.35，排除 APOE 等极端单点

for (j in seq_len(n_tr)) {
  z2 <- Z_mat[, j]^2
  ok <- z2 < chi_cap
  xj <- l2[ok]; w0 <- l2_w[ok]; yj <- z2[ok]; Nj <- N_vec[j]
  # 2-step LDSC 迭代权重估计 h2
  h2_est <- max(0.01, (mean(yj) - 1) * M_tot / (Nj * mean(xj)))
  for (it in 1:4) {
    wj <- 1 / (w0 * (1 + Nj * h2_est * xj / M_tot)^2)
    fit <- wls_1d(xj, yj, wj)
    h2_est <- max(1e-5, fit["slope"] * M_tot / Nj)
  }
  h2_vec[j]  <- h2_est
  int_vec[j] <- fit["intercept"]
}

# 构建极端值截尾后的 Z 矩阵（确保分子与分母在同一多基因尺度上，防单点大主效把 rg 顶超 1）
z_lim <- sqrt(chi_cap)
Z_cap <- pmax(pmin(Z_mat, z_lim), -z_lim)

# 构造可分离权重矩阵 A (n_snp x n_tr): w_{i,jk} = A_{ij} * A_{ik}
A_mat <- matrix(0, nrow = nrow(Z_cap), ncol = n_tr)
for (j in seq_len(n_tr)) {
  A_mat[, j] <- 1 / (sqrt(l2_w) * (1 + N_vec[j] * h2_vec[j] * l2 / M_tot))
}

message("Computing full 249 x 249 LDSC genetic correlation matrix via BLAS crossprod...")
Al  <- A_mat * l2
AZ  <- A_mat * Z_cap
AZl <- AZ * l2

Sw   <- crossprod(A_mat)
Swx  <- crossprod(A_mat, Al)
Swxx <- crossprod(Al)
Swy  <- crossprod(AZ)
Swxy <- crossprod(AZ, AZl)

slope_mat <- (Sw * Swxy - Swx * Swy) / (Sw * Swxx - Swx^2)
N_pair    <- sqrt(outer(N_vec, N_vec))
covg_mat  <- slope_mat * M_tot / N_pair
rg_mat    <- covg_mat / sqrt(outer(h2_vec, h2_vec))
diag(rg_mat) <- 1.0
rownames(rg_mat) <- colnames(rg_mat) <- traits

# 5 对随机抽检，与官方 GenomicSEM::ldsc() 对照一致性
set.seed(2026)
valid_tr <- traits[h2_vec >= 0.01]
chk_tr   <- sample(valid_tr, min(5L, length(valid_tr)))
chk_ldsc <- ldsc(
  traits      = file.path(munge_dir, paste0(chk_tr, ".sumstats.gz")),
  sample.prev = rep(NA, length(chk_tr)),
  population.prev = rep(NA, length(chk_tr)),
  ld          = ld_dir,
  wld         = ld_dir,
  trait.names = chk_tr,
  stand       = TRUE
)
diff_max <- max(abs(rg_mat[chk_tr, chk_tr] - chk_ldsc$S_Stand))
message(sprintf("Sanity check vs GenomicSEM::ldsc() on 5 random traits: max |delta rg| = %.4f", diff_max))

# ==================== 6. 客观无监督降维：贪心表型 Clumping (|rg| >= 0.80) ====================
h2_dt <- merge(
  data.table(biomarker_id = traits, h2_snp = h2_vec, ldsc_intercept = int_vec, N = N_vec),
  file_dt[, .(biomarker_id, `Biomarker name`, Group, Subgroup, Unit, is_core_81, study_accession)],
  by = "biomarker_id"
)
h2_dt[, h2_pass := h2_snp >= 0.005]  # 剔除遗传力接近 0 的极弱噪声指标（避免 rg 不稳）
fwrite(h2_dt[order(-h2_snp)], file.path(out_dir, "EstBB_249_h2_summary.tsv"), sep = "\t")

# 排序规则：1) 优先 is_core_81 == TRUE；2) 同级按 h2_snp 降序（完全无主观挑选，不碰结局！）
cand <- h2_dt[h2_pass == TRUE][order(-is_core_81, -h2_snp)]
rg_thresh <- 0.80

selected_ids <- character()
cluster_assign <- data.table(biomarker_id = cand$biomarker_id, rep_biomarker = NA_character_, abs_rg_to_rep = NA_real_)
remaining <- cand$biomarker_id

while (length(remaining) > 0) {
  rep_id <- remaining[1]
  selected_ids <- c(selected_ids, rep_id)
  abs_rgs <- abs(rg_mat[rep_id, remaining])
  in_clump <- remaining[abs_rgs >= rg_thresh]
  cluster_assign[biomarker_id %in% in_clump, `:=`(
    rep_biomarker = rep_id,
    abs_rg_to_rep = abs(rg_mat[rep_id, biomarker_id])
  )]
  remaining <- setdiff(remaining, in_clump)
}

clump_summary <- merge(cluster_assign, h2_dt, by = "biomarker_id")
clump_counts  <- clump_summary[, .(cluster_size = .N), by = rep_biomarker]
core_selected <- merge(
  h2_dt[biomarker_id %in% selected_ids],
  clump_counts, by.x = "biomarker_id", by.y = "rep_biomarker"
)[order(-cluster_size, -h2_snp)]

# 校验：所选核心维度之间两两 |rg| 均严格 < 0.80
off_diag_max <- max(abs(rg_mat[selected_ids, selected_ids][upper.tri(rg_mat[selected_ids, selected_ids])]))
message(sprintf("Selected %d non-collinear core metabolic dimensions (max pairwise |rg| = %.3f).",
                nrow(core_selected), off_diag_max))

# 保存全部结果
saveRDS(rg_mat, file.path(out_dir, "EstBB_249x249_rg_matrix.rds"))
fwrite(as.data.table(rg_mat, keep.rownames = "biomarker_id"), file.path(out_dir, "EstBB_249x249_rg_matrix.tsv"), sep = "\t")
fwrite(clump_summary, file.path(out_dir, "EstBB_249_cluster_membership.tsv"), sep = "\t")
fwrite(core_selected, file.path(out_dir, "EstBB_core_dimensions_selected.tsv"), sep = "\t")

# 自动导出 Tambets_meta_EUR 定向下载清单（只需下载这 ~30-35 个核心维度的大文件！）
if (file.exists(mf_metaeur)) {
  mf_m <- fread(mf_metaeur)
  dl_meta <- mf_m[biomarker_id %in% selected_ids, .(biomarker_id, study_accession, https_url)]
  fwrite(dl_meta, file.path(out_dir, "download_Tambets_meta_EUR_core.tsv"), sep = "\t", col.names = FALSE)
  message(sprintf("Exported targeted Tambets_meta_EUR download list (%d traits) to results_phase1/download_Tambets_meta_EUR_core.tsv", nrow(dl_meta)))
}