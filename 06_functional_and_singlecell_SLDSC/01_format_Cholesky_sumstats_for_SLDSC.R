setwd("~/slsdsc_work")
library(data.table)

out_dir <- path.expand("~/slsdsc_work/sumstats")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

prep_ldsc_sumstats <- function(in_file, out_file, n_eff) {
  dt <- fread(in_file)
  out <- dt[, .(
    SNP = as.character(SNP),
    A1  = toupper(as.character(A1)),
    A2  = toupper(as.character(A2)),
    Z   = as.numeric(Z),
    N   = as.numeric(n_eff)
  )]
  out <- out[!is.na(SNP) & !is.na(Z) & is.finite(Z) & nchar(A1) == 1L & nchar(A2) == 1L]
  out <- out[!duplicated(SNP)]
  fwrite(out, out_file, sep = "\t", compress = "gzip")
  message(sprintf("完成: %s (%d SNPs, N_eff = %.0f)", out_file, nrow(out), n_eff))
}

prep_ldsc_sumstats("AAA_uniq_Cholesky_for_FUMA.txt.gz",
                   file.path(out_dir, "AAA_uniq.sumstats.gz"), 137180)
prep_ldsc_sumstats("CAD_uniq_Cholesky_for_FUMA.txt.gz",
                   file.path(out_dir, "CAD_uniq.sumstats.gz"), 529370)
