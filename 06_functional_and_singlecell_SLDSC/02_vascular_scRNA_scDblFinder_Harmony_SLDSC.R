library(Seurat)
library(Matrix)
library(data.table)
library(harmony)
library(scDblFinder)
library(SingleCellExperiment)

sc_dir    <- path.expand("~/slsdsc_work/scRNA")
ref_dir   <- path.expand("~/slsdsc_work/ref")
plink_dir <- file.path(ref_dir, "1000G_EUR_Phase3_plink")
annot_dir <- file.path(sc_dir, "annot_out_v2")

unlink(annot_dir, recursive = TRUE)
dir.create(annot_dir, showWarnings = FALSE, recursive = TRUE)

gene_loc <- fread(file.path(ref_dir, "NCBI37.3.gene.loc"), header = FALSE,
                  col.names = c("ENTREZ", "CHR", "START", "STOP", "STRAND", "SYMBOL"))
gene_loc[, CHR := as.character(CHR)]
gene_loc <- gene_loc[CHR %in% as.character(1:22)]
gene_loc[, `:=`(CHR = as.integer(CHR), WSTART = pmax(1L, as.integer(START) - 100000L), WSTOP = as.integer(STOP) + 100000L)]
gene_loc <- gene_loc[!duplicated(SYMBOL)]

# 逐样本 QC + scDblFinder 去双细胞函数
run_scdblfinder_obj <- function(obj, sample_col = "sample") {
  set.seed(20261225)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  n_pre <- ncol(obj)
  obj <- subset(obj, subset = nFeature_RNA >= 200 & nFeature_RNA <= 6000 & percent.mt < 15)
  n_qc <- ncol(obj)
  if ("RNA" %in% Assays(obj)) obj <- tryCatch(JoinLayers(obj), error = function(e) obj)
  cnt <- GetAssayData(obj, layer = "counts")
  sce <- SingleCellExperiment(assays = list(counts = cnt))
  samp_vec <- if (sample_col %in% colnames(obj@meta.data)) obj@meta.data[[sample_col]] else rep("S1", ncol(obj))
  sce <- scDblFinder(sce, samples = samp_vec, verbose = FALSE)
  obj$scDblFinder.class <- as.character(sce$scDblFinder.class)
  n_dbl <- sum(obj$scDblFinder.class == "doublet", na.rm = TRUE)
  obj <- subset(obj, subset = scDblFinder.class == "singlet")
  message(sprintf("  QC & scDblFinder: raw=%d -> post-QC=%d -> singlets=%d (removed %d doublets, %.1f%%)",
                  n_pre, n_qc, ncol(obj), n_dbl, 100 * n_dbl / max(1, n_qc)))
  obj
}

load_10x_dir <- function(dir_path, study_tag) {
  mtx_files <- sort(list.files(dir_path, pattern = "matrix\\.mtx\\.gz$", full.names = TRUE))
  objs <- lapply(mtx_files, function(mf) {
    bn  <- basename(mf)
    sep <- if (grepl("\\.matrix\\.mtx\\.gz$", bn)) "." else "_"
    pfx <- sub(paste0(if (sep == ".") "\\." else "_", "matrix\\.mtx\\.gz$"), "", mf)
    bc_f <- paste0(pfx, sep, "barcodes.tsv.gz")
    ft_f <- paste0(pfx, sep, "features.tsv.gz")
    if (!file.exists(ft_f)) ft_f <- paste0(pfx, sep, "genes.tsv.gz")
    smp  <- sub("_.*", "", basename(pfx))
    mat  <- ReadMtx(mtx = mf, cells = bc_f, features = ft_f, feature.column = 2)
    obj  <- CreateSeuratObject(counts = mat, project = paste0(study_tag, "_", smp),
                               min.cells = 3, min.features = 200)
    obj$study  <- study_tag
    obj$sample <- paste0(study_tag, "_", basename(pfx))
    obj
  })
  if (length(objs) == 1L) objs[[1]] else merge(objs[[1]], y = objs[-1], add.cell.ids = seq_along(objs))
}

canonical_markers <- list(
  VSMC        = c("MYH11", "ACTA2", "TAGLN", "CNN1", "LMOD1", "MYL9", "TPM2"),
  Fibroblast  = c("DCN", "LUM", "PDGFRA", "COL1A1", "COL3A1", "CFD", "FBLN1", "C7"),
  Endothelial = c("PECAM1", "CDH5", "VWF", "CLDN5", "PLVAP", "ACKR1", "ENG"),
  Macrophage  = c("CD68", "C1QA", "C1QB", "LYZ", "CD14", "TYROBP", "AIF1", "SPP1", "CD163"),
  T_NK_Cell   = c("CD3D", "CD3E", "TRAC", "IL7R", "NKG7", "GNLY", "CCL5", "CD2"),
  B_Plasma    = c("MS4A1", "CD79A", "CD79B", "MZB1", "JCHAIN", "IGHG1", "IGKC"),
  Mast_Cell   = c("TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2", "HPGDS"),
  Pericyte    = c("RGS5", "NOTCH3", "KCNJ8", "ABCC9", "HIGD1B", "MCAM")
)

annotate_and_extract_v2 <- function(obj, bed_name, use_harmony = FALSE, harmony_vars = c("study", "sample"), res = 0.5) {
  message(sprintf("\n================ Processing Vascular Bed (v2): %s ================", bed_name))
  obj <- run_scdblfinder_obj(obj, sample_col = "sample")
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, verbose = FALSE)

  red_use <- "pca"
  if (use_harmony) {
    h_vars <- intersect(harmony_vars, colnames(obj@meta.data))
    h_vars <- h_vars[vapply(h_vars, function(v) length(unique(obj@meta.data[[v]])) > 1L, logical(1))]
    if (length(h_vars) > 0L) {
      message("  Running Harmony integration across: ", paste(h_vars, collapse = ", "))
      obj <- RunHarmony(obj, group.by.vars = h_vars, reduction.use = "pca", dims.use = 1:20, verbose = FALSE)
      red_use <- "harmony"
    }
  }
  obj <- FindNeighbors(obj, reduction = red_use, dims = 1:20, verbose = FALSE)
  obj <- FindClusters(obj, resolution = res, verbose = FALSE)

  expr_mat <- GetAssayData(obj, layer = "data")
  cl_vec   <- as.character(Idents(obj))
  cl_ids   <- sort(unique(cl_vec))

  score_mat <- sapply(names(canonical_markers), function(ct) {
    g_use <- intersect(canonical_markers[[ct]], rownames(expr_mat))
    if (length(g_use) == 0L) return(rep(-Inf, length(cl_ids)))
    vapply(cl_ids, function(cl) mean(Matrix::rowMeans(expr_mat[g_use, which(cl_vec == cl), drop = FALSE])), numeric(1))
  })
  score_z <- apply(score_mat, 2, function(col) {
    s <- sd(col, na.rm = TRUE)
    if (!is.finite(s) || s == 0) rep(0, length(col)) else (col - mean(col, na.rm = TRUE)) / s
  })
  rownames(score_z) <- cl_ids

  cl_map <- setNames(colnames(score_z)[max.col(score_z, ties.method = "first")], cl_ids)
  mod_genes <- intersect(c("TNFRSF11B", "FN1", "VCAN", "COL8A1", "LUM"), rownames(expr_mat))
  vsmc_cls  <- names(cl_map)[cl_map == "VSMC"]
  if (length(vsmc_cls) >= 2L && length(mod_genes) >= 3L) {
    mod_sc <- vapply(vsmc_cls, function(cl) mean(Matrix::rowMeans(expr_mat[mod_genes, which(cl_vec == cl), drop = FALSE])), numeric(1))
    con_genes <- intersect(c("MYH11", "CNN1", "LMOD1"), rownames(expr_mat))
    con_sc <- vapply(vsmc_cls, function(cl) mean(Matrix::rowMeans(expr_mat[con_genes, which(cl_vec == cl), drop = FALSE])), numeric(1))
    for (cl in vsmc_cls) {
      if (mod_sc[cl] > median(mod_sc) && con_sc[cl] < max(con_sc) * 0.85) cl_map[cl] <- "Modulated_VSMC"
    }
  }

  obj$cell_type <- unname(cl_map[cl_vec])
  ct_tab <- sort(table(obj$cell_type), decreasing = TRUE)
  print(ct_tab)

  valid_cts   <- names(ct_tab)[ct_tab >= 100L]
  valid_genes <- intersect(rownames(expr_mat), gene_loc$SYMBOL)
  sub_mat     <- expr_mat[valid_genes, , drop = FALSE]
  bg_genes    <- valid_genes[Matrix::rowMeans(sub_mat > 0) >= 0.01]
  sub_mat     <- sub_mat[bg_genes, , drop = FALSE]
  n_top       <- max(100L, round(0.10 * length(bg_genes)))

  gene_sets <- list()
  gene_sets[[paste0(bed_name, "__All_Expressed_Control")]] <- bg_genes
  ct_vec <- obj$cell_type
  for (ct in valid_cts) {
    idx1 <- which(ct_vec == ct); idx0 <- which(ct_vec != ct)
    n1 <- length(idx1); n0 <- length(idx0)
    m1 <- sub_mat[, idx1, drop = FALSE]; m0 <- sub_mat[, idx0, drop = FALSE]
    mu1 <- as.numeric(Matrix::rowMeans(m1)); mu0 <- as.numeric(Matrix::rowMeans(m0))
    v1 <- pmax(0, (as.numeric(Matrix::rowMeans(m1^2)) - mu1^2) * n1 / (n1 - 1))
    v0 <- pmax(0, (as.numeric(Matrix::rowMeans(m0^2)) - mu0^2) * n0 / (n0 - 1))
    se <- sqrt(v1 / n1 + v0 / n0)
    tval <- ifelse(se > 1e-12, (mu1 - mu0) / se, 0)
    gene_sets[[paste0(bed_name, "__", ct)]] <- bg_genes[order(tval, decreasing = TRUE)[seq_len(n_top)]]
  }
  list(gene_sets = gene_sets,
       audit = data.table(Bed = bed_name, CellType = names(ct_tab), N_Cells = as.integer(ct_tab),
                          Included_SLDSC = names(ct_tab) %in% valid_cts))
}

# 1. 主动脉 (GSE166676 + GSE237230): scDblFinder + Harmony 批次整合
obj_166 <- load_10x_dir(file.path(sc_dir, "GSE166676"), "GSE166676")
obj_237 <- load_10x_dir(file.path(sc_dir, "GSE237230"), "GSE237230")
obj_aorta <- merge(obj_166, y = obj_237, add.cell.ids = c("G166", "G237"))
rm(obj_166, obj_237); gc()
library(BiocParallel)
library(SummarizedExperiment)

run_scdblfinder_obj <- function(obj, sample_col = "sample") {
  set.seed(20261225)
  message("  [1/4] Computing percent.mt and QC subsetting...")
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  n_pre <- ncol(obj)
  obj <- subset(obj, subset = nFeature_RNA >= 200 & nFeature_RNA <= 6000 & percent.mt < 15)
  n_qc <- ncol(obj)
  
  message("  [2/4] Joining RNA layers and extracting plain dgCMatrix...")
  if ("RNA" %in% Assays(obj)) {
    obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
  }
  cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
  if (!inherits(cnt, "dgCMatrix")) {
    cnt <- as(cnt, "CsparseMatrix")
  }
  
  message("  [3/4] Running scDblFinder per sample (SerialParam)...")
  samp_vec <- if (sample_col %in% colnames(obj@meta.data)) {
    as.character(obj@meta.data[[sample_col]])
  } else {
    rep("S1", ncol(obj))
  }
  dbl_class <- rep("singlet", ncol(obj))
  names(dbl_class) <- colnames(obj)
  
  for (sp in unique(samp_vec)) {
    idx <- which(samp_vec == sp)
    if (length(idx) < 50L) next
    sce_i <- scDblFinder(
      cnt[, idx, drop = FALSE],
      BPPARAM = SerialParam(),
      verbose = FALSE
    )
    dbl_class[idx] <- as.character(colData(sce_i)[["scDblFinder.class"]])
  }
  
  message("  [4/4] Filtering doublets...")
  obj$scDblFinder.class <- unname(dbl_class[colnames(obj)])
  n_dbl <- sum(obj$scDblFinder.class == "doublet", na.rm = TRUE)
  obj <- subset(obj, subset = scDblFinder.class == "singlet")
  message(sprintf("  QC & scDblFinder done: raw=%d -> post-QC=%d -> singlets=%d (removed %d doublets, %.1f%%)",
                  n_pre, n_qc, ncol(obj), n_dbl, 100 * n_dbl / max(1, n_qc)))
  obj
}




library(Seurat)
library(Matrix)
library(data.table)
library(harmony)
library(scDblFinder)
library(BiocParallel)
library(SummarizedExperiment)

sc_dir    <- path.expand("~/slsdsc_work/scRNA")
ref_dir   <- path.expand("~/slsdsc_work/ref")
plink_dir <- file.path(ref_dir, "1000G_EUR_Phase3_plink")
annot_dir <- file.path(sc_dir, "annot_out_v2")

unlink(annot_dir, recursive = TRUE)
dir.create(annot_dir, showWarnings = FALSE, recursive = TRUE)

# 1. 读取 GRCh37 常染色体蛋白编码基因坐标
gene_loc <- fread(file.path(ref_dir, "NCBI37.3.gene.loc"), header = FALSE,
                  col.names = c("ENTREZ", "CHR", "START", "STOP", "STRAND", "SYMBOL"))
gene_loc[, CHR := as.character(CHR)]
gene_loc <- gene_loc[CHR %in% as.character(1:22)]
gene_loc[, `:=`(CHR = as.integer(CHR),
                WSTART = pmax(1L, as.integer(START) - 100000L),
                WSTOP  = as.integer(STOP) + 100000L)]
gene_loc <- gene_loc[!duplicated(SYMBOL)]

# 2. 纯矩阵版：单样本 QC + scDblFinder 去双细胞（完全不经 Assay5）
qc_and_dedoublet_mat <- function(mat, sample_label) {
  if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "CsparseMatrix")
  n_raw <- ncol(mat)
  n_feat <- Matrix::colSums(mat > 0)
  mt_idx <- grep("^MT-", rownames(mat))
  tot_cnt <- Matrix::colSums(mat)
  pct_mt <- if (length(mt_idx) > 0L) {
    100 * Matrix::colSums(mat[mt_idx, , drop = FALSE]) / pmax(1, tot_cnt)
  } else {
    rep(0, n_raw)
  }
  keep_qc <- (n_feat >= 200L) & (n_feat <= 6000L) & (pct_mt < 15)
  mat_qc  <- mat[, keep_qc, drop = FALSE]
  n_qc    <- ncol(mat_qc)
  if (n_qc < 50L) {
    message(sprintf("  [%s] raw=%d -> post-QC=%d (too few cells for scDblFinder, kept as-is)",
                    sample_label, n_raw, n_qc))
    return(mat_qc)
  }
  set.seed(20261225)
  sce <- scDblFinder(mat_qc, BPPARAM = SerialParam(), verbose = FALSE)
  cls <- as.character(colData(sce)[["scDblFinder.class"]])
  n_dbl <- sum(cls == "doublet", na.rm = TRUE)
  mat_s <- mat_qc[, cls == "singlet", drop = FALSE]
  message(sprintf("  [%s] raw=%d -> post-QC=%d -> singlets=%d (removed %d doublets, %.1f%%)",
                  sample_label, n_raw, n_qc, ncol(mat_s), n_dbl, 100 * n_dbl / n_qc))
  mat_s
}

# 3. 稀疏矩阵按基因并集拼接（生成单一 dgCMatrix，彻底省去 JoinLayers）
cbind_sparse_union <- function(mat_list) {
  all_genes <- unique(unlist(lapply(mat_list, rownames), use.names = FALSE))
  aligned <- lapply(mat_list, function(m) {
    miss <- setdiff(all_genes, rownames(m))
    if (length(miss) > 0L) {
      z <- Matrix(0, nrow = length(miss), ncol = ncol(m), sparse = TRUE,
                  dimnames = list(miss, colnames(m)))
      m <- rbind(m, z)
    }
    m[all_genes, , drop = FALSE]
  })
  do.call(cbind, aligned)
}

load_10x_clean_mats <- function(dir_path, study_tag) {
  mtx_files <- sort(list.files(dir_path, pattern = "matrix\\.mtx\\.gz$", full.names = TRUE))
  out_mats <- list(); out_meta <- list()
  for (i in seq_along(mtx_files)) {
    mf  <- mtx_files[i]
    bn  <- basename(mf)
    sep <- if (grepl("\\.matrix\\.mtx\\.gz$", bn)) "." else "_"
    pfx <- sub(paste0(if (sep == ".") "\\." else "_", "matrix\\.mtx\\.gz$"), "", mf)
    bc_f <- paste0(pfx, sep, "barcodes.tsv.gz")
    ft_f <- paste0(pfx, sep, "features.tsv.gz")
    if (!file.exists(ft_f)) ft_f <- paste0(pfx, sep, "genes.tsv.gz")
    smp  <- paste0(study_tag, "_", basename(pfx))
    mat  <- ReadMtx(mtx = mf, cells = bc_f, features = ft_f, feature.column = 2)
    mat_s <- qc_and_dedoublet_mat(mat, smp)
    colnames(mat_s) <- paste0(study_tag, "_S", i, "_", colnames(mat_s))
    out_mats[[i]] <- mat_s
    out_meta[[i]] <- data.frame(study = rep(study_tag, ncol(mat_s)),
                                sample = rep(smp, ncol(mat_s)),
                                row.names = colnames(mat_s), stringsAsFactors = FALSE)
  }
  list(mats = out_mats, meta = do.call(rbind, out_meta))
}

canonical_markers <- list(
  VSMC        = c("MYH11", "ACTA2", "TAGLN", "CNN1", "LMOD1", "MYL9", "TPM2"),
  Fibroblast  = c("DCN", "LUM", "PDGFRA", "COL1A1", "COL3A1", "CFD", "FBLN1", "C7"),
  Endothelial = c("PECAM1", "CDH5", "VWF", "CLDN5", "PLVAP", "ACKR1", "ENG"),
  Macrophage  = c("CD68", "C1QA", "C1QB", "LYZ", "CD14", "TYROBP", "AIF1", "SPP1", "CD163"),
  T_NK_Cell   = c("CD3D", "CD3E", "TRAC", "IL7R", "NKG7", "GNLY", "CCL5", "CD2"),
  B_Plasma    = c("MS4A1", "CD79A", "CD79B", "MZB1", "JCHAIN", "IGHG1", "IGKC"),
  Mast_Cell   = c("TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2", "HPGDS"),
  Pericyte    = c("RGS5", "NOTCH3", "KCNJ8", "ABCC9", "HIGD1B", "MCAM")
)

cluster_and_extract_v2 <- function(counts_mat, meta_df, bed_name, use_harmony = FALSE,
                                   harmony_vars = c("study", "sample"), res = 0.5) {
  message(sprintf("\n================ Clustering Vascular Bed (v2): %s (%d singlets) ================",
                  bed_name, ncol(counts_mat)))
  obj <- CreateSeuratObject(counts = counts_mat, meta.data = meta_df,
                            project = bed_name, min.cells = 3, min.features = 200)
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 30, verbose = FALSE)
  
  red_use <- "pca"
  if (use_harmony) {
    h_vars <- intersect(harmony_vars, colnames(obj@meta.data))
    h_vars <- h_vars[vapply(h_vars, function(v) length(unique(obj@meta.data[[v]])) > 1L, logical(1))]
    if (length(h_vars) > 0L) {
      message("  Running Harmony integration across: ", paste(h_vars, collapse = ", "))
      obj <- RunHarmony(obj, group.by.vars = h_vars, reduction.use = "pca", dims.use = 1:20, verbose = FALSE)
      red_use <- "harmony"
    }
  }
  obj <- FindNeighbors(obj, reduction = red_use, dims = 1:20, verbose = FALSE)
  obj <- FindClusters(obj, resolution = res, verbose = FALSE)
  
  expr_mat <- GetAssayData(obj, assay = "RNA", layer = "data")
  cl_vec   <- as.character(Idents(obj))
  cl_ids   <- sort(unique(cl_vec))
  
  score_mat <- sapply(names(canonical_markers), function(ct) {
    g_use <- intersect(canonical_markers[[ct]], rownames(expr_mat))
    if (length(g_use) == 0L) return(rep(-Inf, length(cl_ids)))
    vapply(cl_ids, function(cl) mean(Matrix::rowMeans(expr_mat[g_use, which(cl_vec == cl), drop = FALSE])), numeric(1))
  })
  score_z <- apply(score_mat, 2, function(col) {
    s <- sd(col, na.rm = TRUE)
    if (!is.finite(s) || s == 0) rep(0, length(col)) else (col - mean(col, na.rm = TRUE)) / s
  })
  rownames(score_z) <- cl_ids
  
  cl_map <- setNames(colnames(score_z)[max.col(score_z, ties.method = "first")], cl_ids)
  mod_genes <- intersect(c("TNFRSF11B", "FN1", "VCAN", "COL8A1", "LUM"), rownames(expr_mat))
  vsmc_cls  <- names(cl_map)[cl_map == "VSMC"]
  if (length(vsmc_cls) >= 2L && length(mod_genes) >= 3L) {
    mod_sc <- vapply(vsmc_cls, function(cl) mean(Matrix::rowMeans(expr_mat[mod_genes, which(cl_vec == cl), drop = FALSE])), numeric(1))
    con_genes <- intersect(c("MYH11", "CNN1", "LMOD1"), rownames(expr_mat))
    con_sc <- vapply(vsmc_cls, function(cl) mean(Matrix::rowMeans(expr_mat[con_genes, which(cl_vec == cl), drop = FALSE])), numeric(1))
    for (cl in vsmc_cls) {
      if (mod_sc[cl] > median(mod_sc) && con_sc[cl] < max(con_sc) * 0.85) cl_map[cl] <- "Modulated_VSMC"
    }
  }
  
  obj$cell_type <- unname(cl_map[cl_vec])
  ct_tab <- sort(table(obj$cell_type), decreasing = TRUE)
  print(ct_tab)
  
  valid_cts   <- names(ct_tab)[ct_tab >= 100L]
  valid_genes <- intersect(rownames(expr_mat), gene_loc$SYMBOL)
  sub_mat     <- expr_mat[valid_genes, , drop = FALSE]
  bg_genes    <- valid_genes[Matrix::rowMeans(sub_mat > 0) >= 0.01]
  sub_mat     <- sub_mat[bg_genes, , drop = FALSE]
  n_top       <- max(100L, round(0.10 * length(bg_genes)))
  
  gene_sets <- list()
  gene_sets[[paste0(bed_name, "__All_Expressed_Control")]] <- bg_genes
  ct_vec <- obj$cell_type
  for (ct in valid_cts) {
    idx1 <- which(ct_vec == ct); idx0 <- which(ct_vec != ct)
    n1 <- length(idx1); n0 <- length(idx0)
    m1 <- sub_mat[, idx1, drop = FALSE]; m0 <- sub_mat[, idx0, drop = FALSE]
    mu1 <- as.numeric(Matrix::rowMeans(m1)); mu0 <- as.numeric(Matrix::rowMeans(m0))
    v1 <- pmax(0, (as.numeric(Matrix::rowMeans(m1^2)) - mu1^2) * n1 / (n1 - 1))
    v0 <- pmax(0, (as.numeric(Matrix::rowMeans(m0^2)) - mu0^2) * n0 / (n0 - 1))
    se <- sqrt(v1 / n1 + v0 / n0)
    tval <- ifelse(se > 1e-12, (mu1 - mu0) / se, 0)
    gene_sets[[paste0(bed_name, "__", ct)]] <- bg_genes[order(tval, decreasing = TRUE)[seq_len(n_top)]]
  }
  list(gene_sets = gene_sets,
       audit = data.table(Bed = bed_name, CellType = names(ct_tab), N_Cells = as.integer(ct_tab),
                          Included_SLDSC = names(ct_tab) %in% valid_cts))
}

# 4A. 主动脉 (GSE166676 + GSE237230): 逐样本 scDblFinder + Harmony 整合
message("=== Loading & De-doubleting Aortic Samples ===")
a166 <- load_10x_clean_mats(file.path(sc_dir, "GSE166676"), "GSE166676")
a237 <- load_10x_clean_mats(file.path(sc_dir, "GSE237230"), "GSE237230")
aorta_mat  <- cbind_sparse_union(c(a166$mats, a237$mats))
aorta_meta <- rbind(a166$meta, a237$meta)
rm(a166, a237); gc()
res_aorta <- cluster_and_extract_v2(aorta_mat, aorta_meta, "Aorta_AAA",
                                    use_harmony = TRUE, harmony_vars = c("study", "sample"), res = 0.5)
rm(aorta_mat, aorta_meta); gc()

# 4B. 冠脉斑块 (GSE131778): 按样本前缀/后缀逐样本 scDblFinder (+ Harmony 若有多样本)
message("\n=== Loading & De-doubleting Coronary Samples (GSE131778) ===")
cor_dt    <- fread(file.path(sc_dir, "GSE131778_human_coronary_scRNAseq_wirka_et_al_GEO.txt.gz"))
cor_genes <- as.character(cor_dt[[1]]); cor_dt[, (1) := NULL]
cor_mat   <- Matrix(as.matrix(cor_dt), sparse = TRUE); rownames(cor_mat) <- make.unique(cor_genes)
rm(cor_dt); gc()

cn <- colnames(cor_mat)
s_tag <- ifelse(grepl("[_-][0-9]+$", cn), sub("^.*[_-]([0-9]+)$", "Cor_\\1", cn), "Cor_All")
u_tags <- unique(s_tag)
message("GSE131778 detected sample groups: ", length(u_tags))
cor_clean_list <- lapply(u_tags, function(st) qc_and_dedoublet_mat(cor_mat[, s_tag == st, drop = FALSE], st))
cor_clean <- do.call(cbind, cor_clean_list)
cor_meta  <- data.frame(
  study  = rep("GSE131778", ncol(cor_clean)),
  sample = rep(u_tags, vapply(cor_clean_list, ncol, integer(1))),
  row.names = colnames(cor_clean), stringsAsFactors = FALSE
)
rm(cor_mat, cor_clean_list); gc()
res_cor <- cluster_and_extract_v2(cor_clean, cor_meta, "Coronary_CAD",
                                  use_harmony = (length(u_tags) > 1L), harmony_vars = "sample", res = 0.5)
rm(cor_clean, cor_meta); gc()

# 5. 导出基因集 + 生成 thin-annot + Vascular_scRNA_v2.ldcts
all_sets  <- c(res_aorta$gene_sets, res_cor$gene_sets)
audit_all <- rbindlist(list(res_aorta$audit, res_cor$audit))
fwrite(audit_all, file.path(sc_dir, "P1_Vascular_scRNA_v2_CellType_Audit.tsv"), sep = "\t")
saveRDS(all_sets, file.path(sc_dir, "P1_Vascular_scRNA_v2_Top10_GeneSets.rds"))

set_names <- names(all_sets)
for (sn in set_names) dir.create(file.path(annot_dir, sn), showWarnings = FALSE, recursive = TRUE)
for (chr in 1:22) {
  bim <- fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)), header = FALSE, select = c(1, 4), col.names = c("CHR", "BP"))
  bim[, `:=`(idx = .I, START = BP, STOP = BP)]; setkey(bim, START, STOP)
  gl_chr <- gene_loc[CHR == chr]
  for (sn in set_names) {
    sub_g <- gl_chr[SYMBOL %in% all_sets[[sn]], .(START = WSTART, STOP = WSTOP)]
    vec <- integer(nrow(bim))
    if (nrow(sub_g) > 0L) { setkey(sub_g, START, STOP); vec[unique(foverlaps(bim, sub_g, nomatch = 0L)$idx)] <- 1L }
    fwrite(data.table(ANNOT = vec), file.path(annot_dir, sn, sprintf("%s.%d.annot.gz", sn, chr)), sep = "\t", compress = "gzip")
  }
}

ldcts_dt <- rbindlist(lapply(set_names[!grepl("All_Expressed_Control$", set_names)], function(sn) {
  bed <- sub("__.*$", "", sn); ctrl <- paste0(bed, "__All_Expressed_Control")
  data.table(Name = sn, Path = paste0(file.path(annot_dir, sn, paste0(sn, ".")), ",", file.path(annot_dir, ctrl, paste0(ctrl, "."))))
}))
fwrite(ldcts_dt, file.path(sc_dir, "Vascular_scRNA_v2.ldcts"), sep = "\t", col.names = FALSE)
message("=== v2 Single-Cell Annot Done! ===")
print(audit_all)