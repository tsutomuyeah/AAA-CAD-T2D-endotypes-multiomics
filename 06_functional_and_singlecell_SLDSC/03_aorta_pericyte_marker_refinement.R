library(Seurat); library(Matrix); library(data.table); library(harmony)
library(scDblFinder); library(BiocParallel); library(SummarizedExperiment)

sc_dir    <- path.expand("~/slsdsc_work/scRNA")
ref_dir   <- path.expand("~/slsdsc_work/ref")
plink_dir <- file.path(ref_dir, "1000G_EUR_Phase3_plink")
annot_dir <- file.path(sc_dir, "annot_out_v2")

# 修正周细胞标志基因（移除平滑肌同样高表达的 NOTCH3/MCAM），并微调主动脉分辨率至 0.8
canonical_markers$Pericyte <- c("RGS5", "KCNJ8", "ABCC9", "HIGD1B", "PDGFRB")

a166 <- load_10x_clean_mats(file.path(sc_dir, "GSE166676"), "GSE166676")
a237 <- load_10x_clean_mats(file.path(sc_dir, "GSE237230"), "GSE237230")
aorta_mat  <- cbind_sparse_union(c(a166$mats, a237$mats))
aorta_meta <- rbind(a166$meta, a237$meta)
rm(a166, a237); gc()

res_aorta <- cluster_and_extract_v2(aorta_mat, aorta_meta, "Aorta_AAA",
                                    use_harmony = TRUE, harmony_vars = c("study", "sample"), res = 0.8)
rm(aorta_mat, aorta_meta); gc()

# 合并已保存的 Coronary_CAD v2 基因集与审计表
old_sets  <- readRDS(file.path(sc_dir, "P1_Vascular_scRNA_v2_Top10_GeneSets.rds"))
cor_sets  <- old_sets[grepl("^Coronary_CAD__", names(old_sets))]
old_audit <- fread(file.path(sc_dir, "P1_Vascular_scRNA_v2_CellType_Audit.tsv"))
cor_audit <- old_audit[Bed == "Coronary_CAD"]

all_sets  <- c(res_aorta$gene_sets, cor_sets)
audit_all <- rbindlist(list(res_aorta$audit, cor_audit))
fwrite(audit_all, file.path(sc_dir, "P1_Vascular_scRNA_v2_CellType_Audit.tsv"), sep = "\t")
saveRDS(all_sets, file.path(sc_dir, "P1_Vascular_scRNA_v2_Top10_GeneSets.rds"))
print(audit_all)

# 仅重建 Aorta_AAA 的 annot_out_v2（Coronary_CAD 已在盘上）并刷新 Vascular_scRNA_v2.ldcts
aorta_sn <- names(res_aorta$gene_sets)
unlink(file.path(annot_dir, list.files(annot_dir, pattern = "^Aorta_AAA__")), recursive = TRUE)
for (sn in aorta_sn) dir.create(file.path(annot_dir, sn), showWarnings = FALSE, recursive = TRUE)

for (chr in 1:22) {
  bim <- fread(file.path(plink_dir, sprintf("1000G.EUR.QC.%d.bim", chr)), header = FALSE, select = c(1, 4), col.names = c("CHR", "BP"))
  bim[, `:=`(idx = .I, START = BP, STOP = BP)]; setkey(bim, START, STOP)
  gl_chr <- gene_loc[CHR == chr]
  for (sn in aorta_sn) {
    sub_g <- gl_chr[SYMBOL %in% all_sets[[sn]], .(START = WSTART, STOP = WSTOP)]
    vec <- integer(nrow(bim))
    if (nrow(sub_g) > 0L) { setkey(sub_g, START, STOP); vec[unique(foverlaps(bim, sub_g, nomatch = 0L)$idx)] <- 1L }
    fwrite(data.table(ANNOT = vec), file.path(annot_dir, sn, sprintf("%s.%d.annot.gz", sn, chr)), sep = "\t", compress = "gzip")
  }
}

set_names <- names(all_sets)
ldcts_dt <- rbindlist(lapply(set_names[!grepl("All_Expressed_Control$", set_names)], function(sn) {
  bed <- sub("__.*$", "", sn); ctrl <- paste0(bed, "__All_Expressed_Control")
  data.table(Name = sn, Path = paste0(file.path(annot_dir, sn, paste0(sn, ".")), ",", file.path(annot_dir, ctrl, paste0(ctrl, "."))))
}))
fwrite(ldcts_dt, file.path(sc_dir, "Vascular_scRNA_v2.ldcts"), sep = "\t", col.names = FALSE)
message("Updated Vascular_scRNA_v2.ldcts with ", nrow(ldcts_dt), " lineages!")