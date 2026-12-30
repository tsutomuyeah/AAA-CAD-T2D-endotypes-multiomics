#!/usr/bin/env Rscript
# ==============================================================================
# Publication-Grade Figure Suite v4 (Figures 1-6 + Supplementary Figures S1-S3)
# Key Fixes Over v3:
#   1. Switch from cairo_pdf (cairo 1.17.6 macOS bug causing +-50/1000em TJ
#      kerning shifts & BitstreamVeraSans/Verdana font-fallback mixing) to
#      native macOS Quartz PDF/PNG with Arial (matches crisp Quartz kerning!)
#      with clean fallback on Linux/Windows.
#   2. Fix patchwork operator-precedence bug `(p_left | p_right) + plot_layout(...)`
#      on Fig 6, Fig S1, Fig S2, and Fig S3 (eliminates 230-310 px blank right
#      margins and squished/clipped Fig S3 facet strips & legend).
#   3. Expand tight repel/axis bounds on Fig 4a/4b/4d & Fig 5a/5b/5d/5e to stop
#      9p21, CYP1A1/CSK, ZNF827, and P-value label crowding/clipping.
#   4. Shorten Fig S3 facet strip text slightly & widen Fig 3/S2/S3 margins.
# Input: Supplementary_Tables_S1-S20_Cardiovasc_Diabetol_v7.xlsx
# ==============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(grid)
})

# ==============================================================================
# 0. Paths, Palette, Theme & Plotmath Helpers
# ==============================================================================
cand_xlsx <- c(
  "Supplementary_Tables_S1-S20_Cardiovasc_Diabetol_v7.xlsx",
  "Supplementary_Tables_S1-S20_Cardiovasc_Diabetol_v7_2.xlsx",
  path.expand("~/Downloads/Supplementary_Tables_S1-S20_Cardiovasc_Diabetol_v7.xlsx"),
  path.expand("~/slsdsc_work/p0_results/Supplementary_Tables_S1-S20_Cardiovasc_Diabetol_v7.xlsx")
)
xlsx_file <- cand_xlsx[file.exists(cand_xlsx)][1]
if (is.na(xlsx_file)) stop("Set `xlsx_file` to the path of Supplementary_Tables_S1-S20_Cardiovasc_Diabetol_v7.xlsx")

fig_dir <- "figures_Cardiovasc_Diabetol_v10_quartz"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
message("Reading workbook: ", xlsx_file)
message("Output directory: ", fig_dir)

COL_AAA   <- "#B2182B"
COL_CAD   <- "#2166AC"
COL_TAA   <- "#762A83"
COL_MVP   <- "#D95F02"
COL_FG    <- "#1B7837"
COL_T2D   <- "#E66101"
COL_GRAY  <- "#636363"
COL_LIGHT <- "#D9D9D9"

FONT_FAM <- if (Sys.info()[["sysname"]] == "Darwin") "Arial" else "sans"

theme_pub <- function(base_size = 9.0) {
  theme_classic(base_size = base_size, base_family = FONT_FAM) +
    theme(
      plot.title        = element_text(face = "bold", size = base_size + 1.0, color = "black", margin = margin(b = 3)),
      plot.subtitle     = element_text(size = base_size - 1.0, color = "#333333", margin = margin(b = 5)),
      plot.title.position = "plot",
      axis.title        = element_text(face = "bold", size = base_size, color = "black"),
      axis.text         = element_text(size = base_size - 0.8, color = "black"),
      axis.line         = element_line(color = "black", linewidth = 0.45),
      axis.ticks        = element_line(color = "black", linewidth = 0.4),
      legend.title      = element_text(face = "bold", size = base_size - 0.5),
      legend.text       = element_text(size = base_size - 0.8),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      strip.background  = element_rect(fill = "#F2F4F7", color = "black", linewidth = 0.4),
      strip.text        = element_text(face = "bold", size = base_size - 0.6, color = "black", margin = margin(3, 4, 3, 4)),
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      plot.margin       = margin(10, 12, 10, 10)
    )
}

save_fig <- function(plot_obj, name, w, h) {
  pdf_f <- file.path(fig_dir, paste0(name, ".pdf"))
  png_f <- file.path(fig_dir, paste0(name, ".png"))
  is_mac <- identical(Sys.info()[["sysname"]], "Darwin")

  if (is_mac && capabilities("aqua")) {
    # Native macOS CoreText Quartz PDFContext: clean ArialMT/Arial-BoldMT/Symbol, zero kerning jitter
    grDevices::quartz(type = "pdf", file = pdf_f, width = w, height = h,
                      family = FONT_FAM, bg = "white")
    tryCatch(print(plot_obj), finally = grDevices::dev.off())

    grDevices::quartz(type = "png", file = png_f, width = w, height = h,
                      dpi = 300, family = FONT_FAM, bg = "white")
    tryCatch(print(plot_obj), finally = grDevices::dev.off())
  } else {
    grDevices::pdf(file = pdf_f, width = w, height = h, family = FONT_FAM,
                   useDingbats = FALSE, bg = "white")
    tryCatch(print(plot_obj), finally = grDevices::dev.off())
    if (requireNamespace("ragg", quietly = TRUE)) {
      ggsave(png_f, plot_obj, width = w, height = h, dpi = 300,
             device = ragg::agg_png, bg = "white")
    } else {
      ggsave(png_f, plot_obj, width = w, height = h, dpi = 300, bg = "white")
    }
  }
  message(sprintf("  Saved %s (%.1f x %.1f in) [%s]",
                  name, w, h, if (is_mac && capabilities("aqua")) "Quartz/CoreText" else "Fallback"))
}

read_panel <- function(sheet, panel_prefix = NULL, header_row_exact = NULL) {
  raw <- suppressMessages(as.data.table(read_excel(xlsx_file, sheet = sheet, col_names = FALSE, col_types = "text")))
  if (!is.null(header_row_exact)) {
    h_idx <- header_row_exact
  } else {
    c1 <- as.character(raw[[1]])
    p_idx <- which(startsWith(trimws(c1), panel_prefix))[1]
    if (is.na(p_idx)) stop(sprintf("Panel '%s' not found in sheet '%s'", panel_prefix, sheet))
    h_idx <- p_idx + 1L
  }
  hdr <- as.character(unlist(raw[h_idx]))
  valid_cols <- which(!is.na(hdr) & nzchar(trimws(hdr)))
  hdr <- hdr[valid_cols]
  end_idx <- h_idx + 1L
  n_tot <- nrow(raw)
  while (end_idx <= n_tot) {
    v1 <- as.character(raw[[1]][end_idx])
    if (is.na(v1) || !nzchar(trimws(v1)) ||
        grepl("^Panel [A-Z]\\.|^Note:|^\\*", trimws(v1))) break
    end_idx <- end_idx + 1L
  }
  dt <- raw[(h_idx + 1L):(end_idx - 1L), ..valid_cols]
  setnames(dt, hdr)
  dt
}

num <- function(x) suppressWarnings(as.numeric(as.character(x)))

# Format P-value as plotmath string: italic(P) == 1.4 %*% 10^-27 (ZERO "1e-5")
fmt_p_math <- function(p, prefix = "italic(P)", digits = 1) {
  vapply(p, function(v) {
    if (is.na(v)) return("''")
    if (v == 0 || v < 1e-300) return(sprintf("%s < 10^-300", prefix))
    if (v < 0.001) {
      ex <- floor(log10(v))
      mant <- v / (10^ex)
      mant_s <- formatC(mant, format = "f", digits = digits)
      if (as.numeric(mant_s) >= 10) { mant_s <- formatC(1, format = "f", digits = digits); ex <- ex + 1 }
      sprintf("%s == %s %%*%% 10^%d", prefix, mant_s, ex)
    } else {
      sprintf("%s == '%s'", prefix, formatC(v, format = "f", digits = 3))
    }
  }, character(1))
}

# Format "est (P = a x 10^-b)" as plotmath string
fmt_est_p_math <- function(est, p, est_digits = 3, p_digits = 1) {
  vapply(seq_along(est), function(i) {
    e_s <- formatC(est[i], format = "f", digits = est_digits)
    v <- p[i]
    if (is.na(v)) return(sprintf("'%s'", e_s))
    if (v < 0.001) {
      ex <- floor(log10(v))
      mant <- v / (10^ex)
      mant_s <- formatC(mant, format = "f", digits = p_digits)
      if (as.numeric(mant_s) >= 10) { mant_s <- formatC(1, format = "f", digits = p_digits); ex <- ex + 1 }
      sprintf("paste(bold('%s'), ' (', italic(P) == %s %%*%% 10^%d, ')')", e_s, mant_s, ex)
    } else {
      sprintf("paste(bold('%s'), ' (', italic(P) == '%s', ')')", e_s, formatC(v, format = "f", digits = 3))
    }
  }, character(1))
}

# ==============================================================================
# FIGURE 1: Multi-Arm Study Design & Analytical Workflow
# ==============================================================================
message("\nBuilding Figure 1...")
boxes_top <- data.table(
  xmin = c(0.3, 3.6, 6.9), xmax = c(3.3, 6.6, 9.9),
  ymin = c(6.65, 6.65, 6.65), ymax = c(8.65, 8.65, 8.65),
  fill = c("#FDECEC", "#FFF4E6", "#EAF5EE"),
  col  = c(COL_AAA, COL_MVP, COL_FG),
  title = c("Primary Discovery Arm", "Non-UKB Sensitivity Arm", "Non-Overlapping Replication"),
  body  = c(
    "AAAgen AAA: 39,221 / 1,086,107\n(N = 1,125,328; ~95% EUR)\nCARDIoGRAM CAD: 181,522 / 984,168\n(N = 1,165,690; >95% EUR)",
    "MVP EUR AAA: 16,289 / 427,111\nMVP EUR CAD: 124,302 / 300,039\n(~90% male; 0% UKB overlap;\n0% overlap w/ Mahajan T2D-noUKBB)",
    "FinnGen R13 AAA: 4,634 / 460,490\nFinnGen R13 CAD: 67,091 / 396,043\nAnatomical Comparator TAA:\n5,704 / 460,490 (0% Disc./MVP ov.)"
  )
)

box_mid <- data.table(
  xmin = 0.3, xmax = 9.9, ymin = 4.65, ymax = 6.15,
  fill = "#EEF3F8", col = COL_CAD,
  title = "Cardiometabolic, Glycaemic, Metabolomic & Multi-Omics Reference Resources",
  body  = paste0(
    "T2D & Glycaemic Axes: Suzuki 2024 T2DGGI (8 clusters) | Mahajan 2018 T2D-noUKBB (0% UKB/MVP) | MAGIC 2021 (FG, 2hGlu, FI, HbA1c)\n",
    "Vuckovic 2020 MCH/MCHC (HbA1c RBC filter) | Broadaway 2023 Proinsulin | Pulit 2019 Full-Imputed BMI (N = 807k) & Yengo 2018 BMI\n",
    "Risk Factors & Omics: GSCAN Smoking | Keaton 2024 SBP/DBP/PP | EstBB 249 NMR (N \u2248 190k) | GTEx v8 (5 tissues) | UKB-PPP & deCODE pQTLs | Vascular scRNA-seq"
  )
)

boxes_bot <- data.table(
  xmin = c(0.3, 2.75, 5.2, 7.65), xmax = c(2.55, 5.0, 7.45, 9.9),
  ymin = c(0.60, 0.60, 0.60, 0.60), ymax = c(4.10, 4.10, 4.10, 4.10),
  fill = rep("#FFFFFF", 4), col = rep("#2B4C7E", 4),
  title = c(
    "Phase 1: T2D Endotypes &\nGlycaemic Axes (Fig. 2)",
    "Phase 2: Global Overlap &\nRisk Conditioning (Fig. 3)",
    "Phase 3: Local Pleiotropy &\n96 Q-het Loci (Fig. 4)",
    "Phase 4: Fine-Mapping,\nProteomics & Cells (Figs. 5\u20136)"
  ),
  body = c(
    "1. Suzuki 8-cluster MR (3 arms)\n2. External Mahajan T2D-noUKBB\n   weights (0% MVP overlap)\n3. Union-IV & Cluster-Only MVMR\n   (Pulit BMI, ApoB, DBP, SBP)\n4. Continuous FG, RBC-filtered\n   HbA1c, 2hGlu, FI & Proinsulin\n   (Full & excl. TCF7L2)",
    "1. Three-arm global rg & het.\n2. Zero-UKB 3-factor CFA\n   (AAA, CAD, TAA comparator)\n3. Causal triangulation:\n   CAUSE, LCV & MR-APSS\n   (leave-6-loci attenuation)\n4. 6-trait rg & GenomicSEM\n   multivariable conditioning\n5. EstBB 249 NMR (Fig. S1)",
    "1. LAVA local \u03c1 (97 FDR loci)\n   & 5-factor local conditioning\n2. 96 LD-independent Q-het loci\n   (GenomicSEM cross-validated)\n3. FinnGen R13 replication:\n   71/95 het.; 35/41 opp.-sign\n4. High-power Suzuki 2024 T2D\n   & glycaemic colocalisation\n5. Descriptive FinnGen TAA",
    "1. Unified UKB 3 Mb LD SuSiE\n   & coloc.susie (29 loci \u00d7 2 arms)\n2. Arterial LRP1 & TCF7L2\n   GTEx v8 5-tissue mashr\n3. UKB-PPP 12-protein coloc &\n   UKB-LD drug-target cis-MR\n4. Bulk S-LDSC (205 tissues)\n   & exploratory vascular\n   scRNA-seq S-LDSC (Figs. S2\u2013S3)"
  )
)

arrows_df <- data.table(
  x = c(1.8, 5.1, 8.4, 1.42, 3.87, 6.32, 8.77),
  xend = c(1.8, 5.1, 8.4, 1.42, 3.87, 6.32, 8.77),
  y = c(6.65, 6.65, 6.65, 4.65, 4.65, 4.65, 4.65),
  yend = c(6.20, 6.20, 6.20, 4.15, 4.15, 4.15, 4.15)
)

p_fig1 <- ggplot() +
  geom_rect(data = boxes_top, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.7) +
  geom_text(data = boxes_top, aes(x = (xmin + xmax)/2, y = ymax - 0.30, label = title, color = col), fontface = "bold", size = 3.2, family = FONT_FAM) +
  geom_text(data = boxes_top, aes(x = (xmin + xmax)/2, y = (ymin + ymax)/2 - 0.18, label = body), size = 2.5, lineheight = 1.18, color = "#111111", family = FONT_FAM) +
  geom_rect(data = box_mid, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.7) +
  geom_text(data = box_mid, aes(x = (xmin + xmax)/2, y = ymax - 0.26, label = title, color = col), fontface = "bold", size = 3.15, family = FONT_FAM) +
  geom_text(data = box_mid, aes(x = (xmin + xmax)/2, y = (ymin + ymax)/2 - 0.17, label = body), size = 2.4, lineheight = 1.20, color = "#111111", family = FONT_FAM) +
  geom_rect(data = boxes_bot, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.7) +
  geom_rect(data = boxes_bot, aes(xmin = xmin, xmax = xmax, ymin = ymax - 0.74, ymax = ymax, fill = "#2B4C7E"), color = "#2B4C7E", linewidth = 0.4) +
  geom_text(data = boxes_bot, aes(x = (xmin + xmax)/2, y = ymax - 0.37, label = title), fontface = "bold", size = 2.6, lineheight = 1.10, color = "white", family = FONT_FAM) +
  geom_text(data = boxes_bot, aes(x = xmin + 0.11, y = ymax - 0.90, label = body), hjust = 0, vjust = 1, size = 2.38, lineheight = 1.24, color = "#111111", family = FONT_FAM) +
  geom_segment(data = arrows_df, aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"), linewidth = 0.55, color = "#333333") +
  scale_fill_identity() + scale_color_identity() +
  coord_cartesian(xlim = c(0.05, 10.15), ylim = c(0.35, 9.05), expand = FALSE) +
  labs(title = "Multi-Arm Cardiometabolic and Multi-Omics Dissection of AAA versus CAD") +
  theme_void(base_family = FONT_FAM) +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(t = 8, b = 6)),
        plot.margin = margin(6, 10, 6, 10))

save_fig(p_fig1, "Fig1_Study_Design_Workflow", w = 11.4, h = 7.0)

# ==============================================================================
# FIGURE 2: Partitioned T2D Endotypes & Continuous Glycaemic / Islet Axes
# ==============================================================================
message("\nBuilding Figure 2...")
s7b  <- read_panel("Table_S7_T2D_8Clusters_MR", "Panel B.")
s18b <- read_panel("Table_S18_Mahajan2018_noUKBB_MR", "Panel B.")
s19c <- read_panel("Table_S19_Cluster_MVMR_Clean", "Panel C.")
s17d <- read_panel("Table_S17_Glycemic_Islet_MR", "Panel D.")
s17e <- read_panel("Table_S17_Glycemic_Islet_MR", "Panel E.")

cl_order <- c(
  "Beta cell +PI|Full", "Beta cell +PI|Excl_TCF7L2", "Beta cell -PI|Full",
  "Metabolic syndrome|Full", "Residual glycaemic|Full", "Body fat|Full",
  "Obesity|Full", "Lipodystrophy|Full", "All_T2D_Pooled|Full"
)
cl_expr_labs <- c(
  "Beta cell +PI|Full"        = expression("Beta cell +PI"),
  "Beta cell +PI|Excl_TCF7L2" = expression("Beta cell +PI (excl. "*italic(TCF7L2)*")"),
  "Beta cell -PI|Full"        = expression("Beta cell \u2212PI"),
  "Metabolic syndrome|Full"   = expression("Metabolic syndrome"),
  "Residual glycaemic|Full"   = expression("Residual glycaemic"),
  "Body fat|Full"             = expression("Body fat"),
  "Obesity|Full"              = expression("Obesity"),
  "Lipodystrophy|Full"        = expression("Lipodystrophy"),
  "All_T2D_Pooled|Full"       = expression("All T2D (pooled)")
)

prep_cl <- function(dt, model_label, or_c, lo_c, hi_c) {
  d <- copy(dt)
  d[, key := paste0(Cluster, "|", Subset)]
  d <- d[key %in% cl_order]
  d[, `:=`(Model = model_label, OR = num(get(or_c)), CI_lo = num(get(lo_c)), CI_hi = num(get(hi_c)))]
  d[, .(Model, key, Outcome, OR, CI_lo, CI_hi)]
}

p2a_dt <- rbindlist(list(
  prep_cl(s7b[Arm == "Discovery"], "1. Primary Suzuki 2024\n(Discovery)", "ivw_or", "or_lo", "or_hi"),
  prep_cl(s18b[Weight_Filter == "All_Clumped" & Arm == "MVP_EUR"], "2. External Mahajan T2D-noUKBB\n(Zero-Overlap MVP)", "ivw_or", "or_lo", "or_hi"),
  prep_cl(s19c[Design == "UnionIV_Suzuki" & Arm == "MVP_EUR"], "3. Union-IV MVMR (+Pulit BMI)\n(MVP EUR)", "mvmr_or", "or_lo", "or_hi"),
  prep_cl(s19c[Design == "ClusterOnly_Mahajan" & Arm == "MVP_EUR"], "4. Cluster-Only MVMR (+Pulit BMI)\n(Zero-Overlap MVP)", "mvmr_or", "or_lo", "or_hi")
))
p2a_dt[, key   := factor(key, levels = rev(cl_order))]
p2a_dt[, Model := factor(Model, levels = unique(Model))]

p2a <- ggplot(p2a_dt, aes(x = OR, y = key, color = Outcome, shape = Outcome)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#555555", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.22, position = position_dodge(0.55), linewidth = 0.55) +
  geom_point(size = 2.2, position = position_dodge(0.55)) +
  facet_wrap(~ Model, nrow = 1) +
  scale_y_discrete(labels = cl_expr_labs) +
  scale_x_log10(breaks = c(0.6, 0.8, 1.0, 1.25, 1.6), limits = c(0.58, 1.90)) +
  scale_color_manual(values = c(AAA = COL_AAA, CAD = COL_CAD)) +
  scale_shape_manual(values = c(AAA = 16, CAD = 17)) +
  labs(
    title = "a   Partitioned type 2 diabetes endotypes: primary, external-weight, and BMI-adjusted MVMR",
    x = "Odds ratio per unit T2D genetic liability (95% CI, log scale)", y = NULL,
    color = "Outcome", shape = "Outcome"
  ) +
  theme_pub(9.0) +
  theme(legend.position = "top", panel.spacing = unit(0.65, "lines"))

# Panel B: Continuous Glycaemic / Insulin-Resistance / Proinsulin Axes
tr_order <- c("FG_adjBMI", "HbA1c_all", "HbA1c_glycemic", "TwoHGlu_adjBMI", "FI_adjBMI", "PROI_noBMI")
tr_clean <- c(
  "FG_adjBMI"      = "Fasting glucose (BMI-adj.)",
  "HbA1c_all"      = "HbA1c (unfiltered, 78 IVs)",
  "HbA1c_glycemic" = "HbA1c (RBC-filtered, 32 IVs)",
  "TwoHGlu_adjBMI" = "2-hour glucose (BMI-adj.)",
  "FI_adjBMI"      = "Fasting insulin (BMI-adj.)",
  "PROI_noBMI"     = "Fasting proinsulin (no BMI)"
)
s17d[, Set := "Full"]
s17e[, Set := "Excl"]
p2b_dt <- rbindlist(list(s17d, s17e), fill = TRUE)[Trait %in% tr_order]
p2b_dt[, `:=`(
  Trait_lbl = factor(tr_clean[Trait], levels = rev(unname(tr_clean))),
  Arm_lbl   = factor(Arm, levels = c("Discovery", "MVP_EUR", "FinnGen"),
                     labels = c("Discovery (AAAgen / Aragam)", "MVP EUR (Non-UKB)", "FinnGen R13 (Non-Overlapping)")),
  OR    = num(ivw_or),
  CI_lo = pmax(0.20, num(or_lo)),
  CI_hi = pmin(4.80, num(or_hi)),
  Grp   = factor(paste0(Outcome, "_", Set), levels = c("AAA_Full", "AAA_Excl", "CAD_Full", "CAD_Excl"))
)]

p2b <- ggplot(p2b_dt, aes(x = OR, y = Trait_lbl, color = Grp, shape = Grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#555555", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.20, position = position_dodge(0.65), linewidth = 0.52) +
  geom_point(size = 2.0, position = position_dodge(0.65)) +
  facet_wrap(~ Arm_lbl, nrow = 1) +
  scale_x_log10(breaks = c(0.3, 0.5, 1.0, 2.0, 4.0), limits = c(0.20, 4.90)) +
  scale_color_manual(
    values = c(AAA_Full = COL_AAA, AAA_Excl = "#EF8A62", CAD_Full = COL_CAD, CAD_Excl = "#67A9CF"),
    labels = c(expression("AAA (Full)"), expression("AAA (excl. "*italic(TCF7L2)*")"),
               expression("CAD (Full)"), expression("CAD (excl. "*italic(TCF7L2)*")"))
  ) +
  scale_shape_manual(
    values = c(AAA_Full = 16, AAA_Excl = 1, CAD_Full = 17, CAD_Excl = 2),
    labels = c(expression("AAA (Full)"), expression("AAA (excl. "*italic(TCF7L2)*")"),
               expression("CAD (Full)"), expression("CAD (excl. "*italic(TCF7L2)*")"))
  ) +
  labs(
    title = expression(bold("b   Continuous glycaemic, insulin-resistance, and proinsulin axes (Full vs. excl. ") * bolditalic(TCF7L2) * bold(")")),
    x = "Odds ratio per unit glycaemic/islet trait (95% CI, log scale)", y = NULL,
    color = NULL, shape = NULL
  ) +
  theme_pub(9.0) +
  theme(legend.position = "bottom", panel.spacing = unit(0.8, "lines"), plot.margin = margin(10, 12, 14, 10))

p_fig2 <- p2a / p2b + plot_layout(heights = c(1.16, 1.0))
save_fig(p_fig2, "Fig2_T2D_Endotypes_Glycaemic_Axes", w = 12.6, h = 9.4)

# ==============================================================================
# FIGURE 3: Global rg, Zero-UKB CFA, MR-APSS, Risk Factors & Conditioning
# ==============================================================================
message("\nBuilding Figure 3...")
s1b <- read_panel("Table_S1_CFA_Global_rg", "Panel B.")
s1c <- read_panel("Table_S1_CFA_Global_rg", "Panel C.")
s2f <- read_panel("Table_S2_Causal_Triangulation", "Panel F.")
s2g <- read_panel("Table_S2_Causal_Triangulation", "Panel G.")
s3a <- read_panel("Table_S3_RiskFactors_Cond_rg", "Panel A.")
s3b <- read_panel("Table_S3_RiskFactors_Cond_rg", "Panel B.")

# 3a: Global rg across 3 arms
s1c[, `:=`(
  rg = num(rg_AAA_CAD), lo = num(CI_lo_95), hi = num(CI_hi_95), p = num(P_rg),
  Arm_clean = c("Discovery\n(AAAgen vs. Aragam)", "Non-UKB Sensitivity\n(MVP EUR)", "Non-Overlapping\n(FinnGen R13)")
)]
s1c[, `:=`(Arm_clean = factor(Arm_clean, levels = rev(Arm_clean)),
           lbl_math  = fmt_est_p_math(rg, p, 3, 1))]

p3a <- ggplot(s1c, aes(x = rg, y = Arm_clean, color = Arm_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.8) +
  geom_point(size = 3.0) +
  geom_text(aes(x = hi + 0.015, label = lbl_math), parse = TRUE, hjust = 0, size = 2.45) +
  annotate("text", x = 0.01, y = 0.56, hjust = 0, size = 2.3, color = "#222222", parse = TRUE,
           label = "paste('Disc. vs. FinnGen: ', italic(Z)[het] == 3.05, ', ', italic(P)[het] == 0.0023)") +
  scale_color_manual(values = c(COL_FG, COL_MVP, COL_AAA)) +
  coord_cartesian(xlim = c(-0.02, 0.75)) +
  labs(title = "a   Global AAA\u2013CAD genetic correlation",
       x = expression(bold("Global ") * bolditalic(r)[g] * bold(" (95% CI)")), y = NULL) +
  theme_pub(8.6) + theme(legend.position = "none")

# 3b: Zero-UKB 3-Factor CFA
cfa_dt <- s1b[op == "~~" & lhs != rhs & lhs %in% c("AAA_F", "CAD_F") & rhs %in% c("CAD_F", "TAA_F")]
cfa_dt[, `:=`(
  est = num(STD_All), se = num(STD_Genotype_SE), p = num(p_value),
  Pair = fifelse(lhs == "AAA_F" & rhs == "TAA_F", "AAA vs. TAA\n(Aneurysm axis)",
         fifelse(lhs == "AAA_F" & rhs == "CAD_F", "AAA vs. CAD\n(Zero-UKB latent)",
                 "CAD vs. TAA\n(Anatomical comparator)"))
)]
cfa_dt[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se,
              lbl_math = fmt_est_p_math(est, p, 3, 1))]
cfa_dt[, Pair := factor(Pair, levels = c("CAD vs. TAA\n(Anatomical comparator)",
                                         "AAA vs. CAD\n(Zero-UKB latent)",
                                         "AAA vs. TAA\n(Aneurysm axis)"))]

p3b <- ggplot(cfa_dt, aes(x = est, y = Pair, color = Pair)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.8) +
  geom_point(size = 3.0) +
  geom_text(aes(x = hi + 0.015, label = lbl_math), parse = TRUE, hjust = 0, size = 2.45) +
  scale_color_manual(values = c(COL_GRAY, COL_CAD, COL_TAA)) +
  coord_cartesian(xlim = c(-0.03, 0.90)) +
  labs(title = "b   Zero-UKB 3-factor CFA (MVP + FinnGen)",
       x = expression(bold("Standardized latent ") * bolditalic(r)[g] * bold(" (95% CI)")), y = NULL) +
  theme_pub(8.6) + theme(legend.position = "none")

# 3c: MR-APSS leave-6-locus attenuation (fixed clipped title & quoted "MR-APSS")
ap_full <- s2f[!(Exposure == "CAD_MVP" | Outcome == "CAD_MVP"), .(Exposure, Outcome, Mode = "Full IVs", beta = num(beta), se = num(se), pval = num(pval))]
ap_ex6  <- s2g[Mode == "Excl_6_Major", .(Exposure, Outcome, Mode = "Excl. 6 major loci", beta = num(beta), se = num(se), pval = num(pval))]
ap_dt   <- rbindlist(list(ap_full, ap_ex6))
ap_dt[, `:=`(
  Dir_lbl = paste0(gsub("_", " ", Exposure), " \u2192 ", gsub("_", " ", Outcome)),
  lo = beta - 1.96 * se, hi = beta + 1.96 * se
)]
ap_dt[, Dir_lbl := factor(Dir_lbl, levels = rev(unique(ap_full[, paste0(gsub("_", " ", Exposure), " \u2192 ", gsub("_", " ", Outcome))])))]
ap_dt[, Mode := factor(Mode, levels = c("Full IVs", "Excl. 6 major loci"))]

p3c <- ggplot(ap_dt, aes(x = beta, y = Dir_lbl, color = Mode, shape = Mode)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, position = position_dodge(0.55), linewidth = 0.65) +
  geom_point(size = 2.4, position = position_dodge(0.55)) +
  scale_color_manual(values = c("Full IVs" = COL_AAA, "Excl. 6 major loci" = COL_CAD)) +
  scale_shape_manual(values = c(16, 17)) +
  labs(title = "c   MR-APSS leave-6-locus attenuation",
       subtitle = expression(paste("58.5%\u201386.8% drop; CAUSE ", italic(P) >= 0.108, "; LCV ", italic(P) >= 0.345)),
       x = expression(bold("MR-APSS causal estimate (") * bolditalic(beta) * bold(", 95% CI)")),
       y = NULL, color = NULL, shape = NULL) +
  theme_pub(8.6) + theme(legend.position = "bottom")

# 3d: 6 Cardiometabolic risk factors rg divergence
rf_long <- rbindlist(list(
  s3a[, .(Arm, Risk_Factor, Outcome = "AAA", rg = num(rg_AAA), se = num(SE_AAA), P_diff = num(P_diff_two_sided))],
  s3a[, .(Arm, Risk_Factor, Outcome = "CAD", rg = num(rg_CAD), se = num(SE_CAD), P_diff = num(P_diff_two_sided))]
))
rf_long[, `:=`(
  lo = rg - 1.96 * se, hi = rg + 1.96 * se,
  Arm_lbl = fifelse(Arm == "Discovery", "Discovery", "FinnGen R13"),
  Risk_Factor = factor(Risk_Factor, levels = rev(c("T2D", "PP", "SBP", "DBP", "CigDay", "SmkInit")))
)]
star_rf <- unique(rf_long[P_diff < 0.0083, .(Arm_lbl, Risk_Factor, x_pos = 0.455)])

p3d <- ggplot(rf_long, aes(x = rg, y = Risk_Factor, color = Outcome, shape = Outcome)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, position = position_dodge(0.55), linewidth = 0.55) +
  geom_point(size = 2.2, position = position_dodge(0.55)) +
  geom_text(data = star_rf, aes(x = x_pos, y = Risk_Factor), label = "*", inherit.aes = FALSE,
            size = 4.5, fontface = "bold", color = "black") +
  facet_wrap(~ Arm_lbl, nrow = 1) +
  scale_color_manual(values = c(AAA = COL_AAA, CAD = COL_CAD)) +
  scale_shape_manual(values = c(AAA = 16, CAD = 17)) +
  coord_cartesian(xlim = c(-0.16, 0.49)) +
  labs(title = "d   Cardiometabolic risk-factor global genetic correlations",
       subtitle = expression(paste("* Cross-disease ", italic(P)[diff] < 0.0083, " (six-trait Bonferroni)")),
       x = expression(bold("LDSC ") * bolditalic(r)[g] * bold(" (95% CI)")), y = NULL, color = NULL, shape = NULL) +
  theme_pub(8.6) + theme(legend.position = "bottom", plot.margin = margin(10, 12, 10, 16))

# 3e: Multivariable GenomicSEM Conditioning
c_keep <- c("Unadjusted", "Cond_Smoking_Both", "Cond_T2D", "Cond_DBP", "Cond_SBP", "Cond_PP", "Cond_SBP_DBP", "Cond_Smoking_SBP_DBP_T2D")
c_lbls <- c(
  "Unadjusted"               = "Unadjusted Discovery",
  "Cond_Smoking_Both"        = "Smoking (SmkInit + CigDay)",
  "Cond_T2D"                 = "Type 2 diabetes (T2D)",
  "Cond_DBP"                 = "Diastolic BP (DBP)",
  "Cond_SBP"                 = "Systolic BP (SBP)",
  "Cond_PP"                  = "Pulse pressure (PP)",
  "Cond_SBP_DBP"             = "Combined SBP + DBP",
  "Cond_Smoking_SBP_DBP_T2D" = "Joint (Smk + SBP + DBP + T2D)"
)
cond_dt <- s3b[Model %in% c_keep]
cond_dt[, `:=`(
  rg = num(rg_cond), lo = num(CI_lo), hi = num(CI_hi), att = num(Attenuation_pct),
  Lbl = factor(c_lbls[Model], levels = rev(unname(c_lbls))),
  Cat = fifelse(Model == "Unadjusted", "Base", fifelse(num(Attenuation_pct) > 5, "Attenuates", "Unchanged / Increases"))
)]

p3e <- ggplot(cond_dt, aes(x = rg, y = Lbl, color = Cat)) +
  geom_vline(xintercept = 0.3404, linetype = "dotted", color = "#333333", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.65) +
  geom_point(size = 2.5) +
  geom_text(aes(x = hi + 0.012, label = ifelse(Model == "Unadjusted", "0.340", sprintf("%+.1f%%", -att))),
            hjust = 0, size = 2.5, fontface = "bold", family = FONT_FAM) +
  scale_color_manual(values = c("Base" = "black", "Attenuates" = COL_FG, "Unchanged / Increases" = COL_MVP)) +
  coord_cartesian(xlim = c(0.14, 0.52)) +
  labs(title = "e   Multivariable GenomicSEM conditioning (5,000 bootstraps)",
       subtitle = expression("Labels show % change in AAA\u2013CAD "*italic(r)[g]*" relative to unadjusted (0.340)"),
       x = expression(bold("Conditional ") * bolditalic(r)[g] * bold(" (95% CI)")), y = NULL) +
  theme_pub(8.6) + theme(legend.position = "none")

p_fig3 <- ((p3a | p3b | p3c) / (p3d | p3e)) + plot_layout(heights = c(1.0, 1.15)) &
  theme(plot.margin = margin(11, 14, 10, 12))
save_fig(p_fig3, "Fig3_Global_Architecture_Causality_RiskFactors", w = 13.8, h = 8.8)

# ==============================================================================
# FIGURE 4: LAVA 97 Loci, 96 Independent Q_het Loci (+ Suzuki T2D Coloc), & TAA
# ==============================================================================
message("\nBuilding Figure 4...")
s5a  <- read_panel("Table_S5_LAVA_97Loci_Cond", "Panel A.")
s6c  <- read_panel("Table_S6_Qhet_96Loci_101Blocks", "Panel C.")
s6d  <- read_panel("Table_S6_Qhet_96Loci_101Blocks", "Panel D.")

# 4a: LAVA 97 FDR < 0.05 loci
s5a[, `:=`(rho_v = num(rho), mlogp = -log10(pmax(num(p), 1e-120)), locus_s = as.character(locus))]
s5a[, Dir := fifelse(rho_v >= 0, "Positive local correlation", "Negative local antagonism")]
lava_lbl <- c(
  "1398" = "'9p21 '~italic('CDKN2B-AS1')", "1084" = "'6q25 '~italic(LPA)", "2318" = "'19p13 '~italic(LDLR)",
  "1264" = "'8p21 '~italic(LPL)", "96" = "'1p13 '~italic(SORT1)", "1351" = "'8q24 '~italic(TRIB1)",
  "2351" = "'19q13 '~italic(APOE)", "47" = "'1p32 '~italic(PCSK9)",
  "1711" = "'11q22.2 '~italic('MMP1/3/12')", "1712" = "'11q22.3 '~italic(PDGFD)",
  "2076" = "'15q24 '~italic('CYP1A1/CSK')", "1519" = "'10p11 '~italic(JCAD)", "731" = "'4q31 '~italic(ZNF827)"
)
s5a[, lbl := ifelse(locus_s %in% names(lava_lbl), lava_lbl[locus_s], "")]

p4a <- ggplot(s5a, aes(x = rho_v, y = mlogp, color = Dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_point(aes(size = mlogp), alpha = 0.85) +
  geom_text_repel(data = s5a[nzchar(lbl)], aes(label = lbl), parse = TRUE, size = 2.5,
                  color = "black", max.overlaps = Inf, box.padding = 0.48, point.padding = 0.30, force = 4.5, seed = 42, min.segment.length = 0.1) +
  scale_color_manual(values = c("Positive local correlation" = COL_FG, "Negative local antagonism" = COL_AAA)) +
  scale_size_continuous(range = c(1.6, 4.2), guide = "none") +
  coord_cartesian(xlim = c(-1.05, 1.05), ylim = c(-4, 116)) +
  labs(title = "a   LAVA local genetic correlations (97 FDR < 0.05 loci)",
       x = expression(bold("Local genetic correlation (") * bolditalic(rho) * bold(")")),
       y = expression(bold(-log[10] * "(") * bolditalic(P) * bold(")")), color = NULL) +
  theme_pub(8.8) + theme(legend.position = "bottom")

# 4b: 96 LD-independent Q_het loci + Suzuki 2024 T2D Colocalisation overlay
q96 <- s6c[toupper(as.character(in_Primary96)) %in% c("TRUE", "1")]
q96[, `:=`(zA = num(Z_AAA_Disc), zC = num(Z_CAD_Disc))]
q96[, Class_lbl := fcase(
  qhet_class == "Antagonistic_OppositeSign_BothSig", "Opp.-sign, both sig. (n = 41)",
  qhet_class == "Antagonistic_OneDominant",          "Opp.-sign, one dom. (n = 39)",
  qhet_class == "AAA_Specific_Dominant",             "AAA-specific dom. (n = 7)",
  qhet_class == "CAD_Specific_Dominant",             "CAD-specific dom. (n = 6)",
  qhet_class == "Asymmetric_Shared_SameSign",        "Asymmetric same-sign (n = 3)"
)]
q96[, T2D_coloc := fifelse(SNP %in% c("rs7903146", "rs11657101"), "Dual_T2D", "Other")]
q_lbls <- c(
  "rs7903146"  = "bolditalic(TCF7L2)*'*'",
  "rs11657101" = "italic('ERN1/ACE')~'(cand.)'",
  "rs11172113" = "italic(LRP1)", "rs1892971" = "italic(MMP12)", "rs7662070" = "italic(ZNF827)",
  "rs2128739"  = "italic(PDGFD)", "rs956129" = "italic(SMAD3)", "rs9349379" = "italic(PHACTR1)",
  "rs35212307" = "italic(WDR12)", "rs11661542" = "italic(RBBP8)", "rs2470890" = "italic('CYP1A1/CSK')",
  "rs10811650" = "'9p21'", "rs10455872" = "italic(LPA)"
)
q96[, lbl := ifelse(SNP %in% names(q_lbls), q_lbls[SNP], "")]

p4b <- ggplot(q96, aes(x = zC, y = zA, color = Class_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.4) +
  geom_point(size = 2.1, alpha = 0.85) +
  geom_point(data = q96[T2D_coloc == "Dual_T2D"], shape = 23, size = 4.2, stroke = 1.0, fill = NA, color = "black") +
  geom_text_repel(data = q96[nzchar(lbl)], aes(label = lbl), parse = TRUE, size = 2.45,
                  color = "black", max.overlaps = Inf, box.padding = 0.52, point.padding = 0.25, force = 5.0, seed = 42, min.segment.length = 0.1) +
  scale_color_manual(values = c(
    "Opp.-sign, both sig. (n = 41)" = COL_AAA,
    "Opp.-sign, one dom. (n = 39)"  = "#F4A582",
    "AAA-specific dom. (n = 7)"     = COL_TAA,
    "CAD-specific dom. (n = 6)"     = COL_CAD,
    "Asymmetric same-sign (n = 3)"  = COL_FG
  )) +
  labs(
    title = expression(bold("b   96 LD-independent ") * bolditalic(Q)[het] * bold(" loci & Suzuki 2024 T2D colocalisation")),
    subtitle = "FinnGen R13: 71/95 (74.7%) het.; 35/41 (85.4%) opp.-sign | Diamonds: dual T2D coloc.",
    x = expression(bold("Discovery CAD ") * bolditalic(Z) * bold("-score")),
    y = expression(bold("Discovery AAA ") * bolditalic(Z) * bold("-score")), color = NULL
  ) +
  theme_pub(8.8) + theme(legend.position = "bottom", legend.text = element_text(size = 7.6)) +
  coord_cartesian(xlim = c(-16, 34), ylim = c(-16, 17)) +
  guides(color = guide_legend(ncol = 2))

# 4c: Descriptive TAA alignment (35/41 = 85.4%)
taa_bar <- data.table(
  Group = factor(c("Opposite-sign\nboth sig.\n(35/41)", "CAD-specific\ncontrol\n(3/6)", "Combined\ncontrols\n(5/9)"),
                 levels = c("Opposite-sign\nboth sig.\n(35/41)", "CAD-specific\ncontrol\n(3/6)", "Combined\ncontrols\n(5/9)")),
  k = c(35, 3, 5), n = c(41, 6, 9)
)
taa_bar[, `:=`(
  pct = 100 * k / n,
  lo  = 100 * sapply(seq_len(.N), function(i) binom.test(k[i], n[i])$conf.int[1]),
  hi  = 100 * sapply(seq_len(.N), function(i) binom.test(k[i], n[i])$conf.int[2])
)]

p4c <- ggplot(taa_bar, aes(x = Group, y = pct, fill = Group)) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_col(width = 0.56, color = "black", linewidth = 0.45) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.14, linewidth = 0.6) +
  geom_text(aes(y = hi + 4.5, label = sprintf("%.1f%%", pct)), fontface = "bold", size = 3.0, family = FONT_FAM) +
  scale_fill_manual(values = c(COL_TAA, "#6C7A89", "#95A5A6")) +
  coord_cartesian(ylim = c(0, 114)) +
  labs(title = "c   Descriptive FinnGen TAA alignment",
       subtitle = expression(paste("35/41 (85.4%), two-sided exact binomial ", italic(P) == 4.87 %*% 10^-6, " (", italic(p)[0] == 0.50, ")")),
       x = NULL, y = "TAA aligned to Discovery AAA (%)") +
  theme_pub(8.8) + theme(legend.position = "none")

# 4d: Landmark loci in FinnGen TAA (quoted "log-odds", true x10^-n P, italicized genes)
taa_expr_map <- c(
  "rs7662070" = expression(italic(ZNF827)~"(rs7662070)"),
  "rs11172113"= expression(italic(LRP1)~"(rs11172113)"),
  "rs956129"  = expression(italic(SMAD3)~"(rs956129)"),
  "rs11661542"= expression(italic(RBBP8)~"(rs11661542)"),
  "rs35212307"= expression(italic(WDR12)~"(rs35212307)"),
  "rs7903146" = expression(italic(TCF7L2)~"(rs7903146)"),
  "rs1892971" = expression(italic(MMP12)~"(rs1892971)"),
  "rs9349379" = expression(italic(PHACTR1)~"(rs9349379)"),
  "rs2128739" = expression(italic(PDGFD)~"(rs2128739)"),
  "rs17293632"= expression(italic(SMAD3)~"(rs17293632)")
)
s6d[, `:=`(
  beta = num(BETA_TAA), lo = num(CI_lo), hi = num(CI_hi), p = num(P_TAA),
  p_math = fmt_p_math(num(P_TAA)),
  Tier = fifelse(num(P_TAA) < 0.001, "Bonferroni-significant",
         fifelse(num(P_TAA) < 0.05, "Nominal (P < 0.05)", "Null (P \u2265 0.05)"))
)]
s6d <- s6d[order(p)]
s6d[, SNP := factor(SNP, levels = rev(SNP))]

p4d <- ggplot(s6d, aes(x = beta, y = SNP, color = Tier)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.65) +
  geom_point(size = 2.5) +
  geom_text(aes(x = 0.165, label = p_math), parse = TRUE, hjust = 0, size = 2.4, color = "black") +
  scale_y_discrete(labels = taa_expr_map) +
  scale_color_manual(values = c("Bonferroni-significant" = COL_TAA, "Nominal (P < 0.05)" = COL_MVP, "Null (P \u2265 0.05)" = COL_GRAY)) +
  coord_cartesian(xlim = c(-0.15, 0.29)) +
  labs(title = "d   Landmark loci in FinnGen TAA",
       x = expression(bold("FinnGen TAA log-odds effect (") * bolditalic(beta) * bold(", 95% CI)")),
       y = NULL, color = NULL) +
  theme_pub(8.8) + theme(legend.position = "bottom")

p_fig4 <- (p4a | p4b) / (p4c | p4d) + plot_layout(heights = c(1.18, 1.0))
save_fig(p_fig4, "Fig4_Local_LAVA_Qhet96_Coloc_TAA", w = 13.0, h = 9.4)

# ==============================================================================
# FIGURE 5: Arterial-Enriched LRP1 (a-c) & Multi-Trait TCF7L2 (d-f)
# ==============================================================================
message("\nBuilding Figure 5...")
s8a  <- read_panel("Table_S8_TCF7L2_Paradox", "Panel A.")
s8d  <- read_panel("Table_S8_TCF7L2_Paradox", "Panel D.")
s8g  <- read_panel("Table_S8_TCF7L2_Paradox", "Panel G.")
s10b <- read_panel("Table_S10_UKBLD_CS_Pairs", "Panel B.")
s11a <- read_panel("Table_S11_GTEx5_eQTL_mashr", "Panel A.")
s11c <- read_panel("Table_S11_GTEx5_eQTL_mashr", "Panel C.")

# 5a: LRP1 rs11172113-C across 7 cohorts
r_lrp_s6 <- s6c[SNP == "rs11172113"][1]
r_lrp_d  <- s11c[gene_label == "12q13_LRP1" & tissue == "Artery_Aorta" & arm == "Discovery"][1]
r_lrp_m  <- s11c[gene_label == "12q13_LRP1" & tissue == "Artery_Aorta" & arm == "MVP_EUR_Sens"][1]

lrp_7 <- data.table(
  Cohort = c("AAA (Discovery)", "AAA (MVP Sens.)", "AAA (FinnGen)", "TAA (FinnGen)",
             "CAD (Discovery)", "CAD (MVP Sens.)", "CAD (FinnGen)"),
  Trait  = c("AAA", "AAA", "AAA", "TAA", "CAD", "CAD", "CAD"),
  beta   = c(num(r_lrp_d$beta_AAA), num(r_lrp_m$beta_AAA), num(r_lrp_s6$BETA_AAA_FG), num(r_lrp_s6$BETA_TAA_FG),
             num(r_lrp_d$beta_CAD), num(r_lrp_m$beta_CAD), num(r_lrp_s6$BETA_CAD_FG)),
  se     = c(abs(num(r_lrp_d$beta_AAA) / num(r_lrp_s6$Z_AAA_Disc)),
             abs(num(r_lrp_m$beta_AAA) / num(r_lrp_s6$Z_AAA_MVP)),
             num(r_lrp_s6$SE_AAA_FG), num(r_lrp_s6$SE_TAA_FG),
             abs(num(r_lrp_d$beta_CAD) / num(r_lrp_s6$Z_CAD_Disc)),
             abs(num(r_lrp_m$beta_CAD) / num(r_lrp_s6$Z_CAD_MVP)),
             num(r_lrp_s6$SE_CAD_FG))
)
lrp_7[, `:=`(lo = beta - 1.96 * se, hi = beta + 1.96 * se,
             p_math = fmt_p_math(2 * pnorm(-abs(beta / se))))]
lrp_7[, Cohort := factor(Cohort, levels = rev(Cohort))]

p5a <- ggplot(lrp_7, aes(x = beta, y = Cohort, color = Trait)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.65) +
  geom_point(size = 2.5) +
  geom_text(aes(x = 0.068, label = p_math), parse = TRUE, hjust = 0, size = 2.35, color = "black") +
  scale_color_manual(values = c(AAA = COL_AAA, CAD = COL_CAD, TAA = COL_TAA)) +
  coord_cartesian(xlim = c(-0.18, 0.22)) +
  labs(title = expression(bold("a   ") * bolditalic(LRP1) * bold(" (rs11172113-C) across cohorts")),
       subtitle = "UKB-LD coloc.susie: Disc. PP.H4 = 0.9999, MVP = 0.9946",
       x = expression(bold("Allelic effect (") * bolditalic(beta) * bold(", 95% CI)")), y = NULL, color = NULL) +
  theme_pub(8.4) + theme(legend.position = "bottom")

# 5b: GTEx v8 5-tissue mashr (LRP1)
m_lrp <- s11a[grepl("LRP1", pair_key)][1]
mash_dt <- data.table(
  Tissue = c("Artery (Aorta)", "Artery (Tibial)", "Artery (Coronary)", "Liver", "Whole Blood"),
  Group  = c("Arterial", "Arterial", "Arterial", "Non-arterial", "Non-arterial"),
  pm     = c(num(m_lrp$mash_pm_Artery_Aorta), num(m_lrp$mash_pm_Artery_Tibial), num(m_lrp$mash_pm_Artery_Coronary),
             num(m_lrp$mash_pm_Liver), num(m_lrp$mash_pm_Whole_Blood)),
  psd    = c(num(m_lrp$mash_psd_Artery_Aorta), num(m_lrp$mash_psd_Artery_Tibial), num(m_lrp$mash_psd_Artery_Coronary),
             num(m_lrp$mash_psd_Liver), num(m_lrp$mash_psd_Whole_Blood)),
  lfsr   = c(num(m_lrp$mash_lfsr_Artery_Aorta), num(m_lrp$mash_lfsr_Artery_Tibial), num(m_lrp$mash_lfsr_Artery_Coronary),
             num(m_lrp$mash_lfsr_Liver), num(m_lrp$mash_lfsr_Whole_Blood))
)
mash_dt[, `:=`(lo = pm - 1.96 * psd, hi = pm + 1.96 * psd,
               lfsr_math = ifelse(lfsr < 1e-16, "italic(lfsr) < 10^-16", fmt_p_math(lfsr, prefix = "italic(lfsr)")))]
mash_dt[, Tissue := factor(Tissue, levels = rev(Tissue))]

p5b <- ggplot(mash_dt, aes(x = pm, y = Tissue, color = Group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.20, linewidth = 0.7) +
  geom_point(size = 2.7) +
  geom_text(aes(x = 0.088, label = lfsr_math), parse = TRUE, hjust = 0, size = 2.35, color = "black") +
  scale_color_manual(values = c("Arterial" = COL_AAA, "Non-arterial" = COL_GRAY)) +
  coord_cartesian(xlim = c(-0.31, 0.36)) +
  labs(title = expression(bold("b   GTEx v8 5-tissue mashr (") * bolditalic(LRP1) * bold(")")),
       subtitle = expression(paste("3 Arteries ", italic(P)[het] == 0.731, "; 5 Tissues ", italic(P)[het] == 5.06 %*% 10^-21)),
       x = "Posterior eQTL effect (rs11172113-C, 95% CrI)", y = NULL, color = NULL) +
  theme_pub(8.4) + theme(legend.position = "bottom")

# 5c: 3-way HyPrColoc (LRP1)
hp_lrp <- s11c[gene_label == "12q13_LRP1" & tissue %in% c("Artery_Aorta", "Artery_Tibial", "Artery_Coronary")]
hp_lrp[, `:=`(
  PP = num(posterior_prob),
  Tissue = factor(gsub("Artery_", "Artery\n", tissue), levels = c("Artery\nAorta", "Artery\nTibial", "Artery\nCoronary")),
  Arm_lbl = fifelse(arm == "Discovery", "Discovery", "MVP Sens.")
)]

p5c <- ggplot(hp_lrp, aes(x = Tissue, y = PP, fill = Arm_lbl)) +
  geom_hline(yintercept = 0.80, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_col(position = position_dodge(0.72), width = 0.64, color = "black", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.3f", PP)), position = position_dodge(0.72), vjust = -0.45, size = 2.4, family = FONT_FAM) +
  scale_fill_manual(values = c("Discovery" = COL_AAA, "MVP Sens." = COL_MVP)) +
  coord_cartesian(ylim = c(0, 1.14)) +
  labs(title = expression(bold("c   3-way HyPrColoc (") * bolditalic(LRP1) * bold(")")),
       subtitle = expression("Higher arterial "*italic(LRP1)*" \u2192 \u2191AAA/TAA, \u2193CAD"),
       x = NULL, y = "Posterior probability (PP)", fill = NULL) +
  theme_pub(8.4) + theme(legend.position = "bottom")

# 5d: TCF7L2 rs7903146-T across 8 datasets (quoted "T-allele", true x10^-n P)
tcf_lbl_map <- c(
  "T2D_Suzuki_EUR" = "T2D (Suzuki EUR)", "CAD_Aragam" = "CAD (Discovery)",
  "CAD_MVP" = "CAD (MVP Sens.)", "CAD_FinnGen" = "CAD (FinnGen)",
  "AAA_AAAgen" = "AAA (Discovery)", "AAA_MVP" = "AAA (MVP Sens.)",
  "AAA_FinnGen" = "AAA (FinnGen)", "TAA_FinnGen" = "TAA (FinnGen, nom.)"
)
s8a[, `:=`(
  beta = num(BETA_T), lo = num(CI_lo), hi = num(CI_hi),
  Trait = fifelse(startsWith(dataset, "T2D"), "T2D", fifelse(startsWith(dataset, "CAD"), "CAD",
          fifelse(startsWith(dataset, "TAA"), "TAA", "AAA"))),
  Lbl = factor(tcf_lbl_map[dataset], levels = rev(unname(tcf_lbl_map))),
  p_math = ifelse(dataset == "T2D_Suzuki_EUR", "italic(P) < 10^-300", fmt_p_math(num(P)))
)]

p5d <- ggplot(s8a, aes(x = beta, y = Lbl, color = Trait)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.65) +
  geom_point(size = 2.5) +
  geom_text(aes(x = 0.305, label = p_math), parse = TRUE, hjust = 0, size = 2.35, color = "black") +
  scale_color_manual(values = c(AAA = COL_AAA, CAD = COL_CAD, T2D = COL_T2D, TAA = COL_TAA)) +
  coord_cartesian(xlim = c(-0.14, 0.56)) +
  labs(title = expression(bold("d   ") * bolditalic(TCF7L2) * bold(" (rs7903146-T) across 8 datasets")),
       x = expression(bold("T-allele effect (") * bolditalic(beta) * bold(", 95% CI)")), y = NULL, color = NULL) +
  theme_pub(8.4) + theme(legend.position = "bottom")

# 5e: Local LAVA bivariate rho with T2D at TCF7L2
lava_tcf <- s8d[phen2 == "T2D"]
lava_tcf[, `:=`(
  rho_v = num(rho), lo = num(rho.lower), hi = num(rho.upper),
  p_math = fmt_p_math(num(p)),
  Lbl = c("T2D vs. AAA (Disc.)", "T2D vs. CAD (Disc.)", "T2D vs. AAA (MVP)", "T2D vs. CAD (MVP)", "T2D vs. TAA (FinnGen)")[
    match(phen1, c("AAA_AAAgen", "CAD_Aragam", "AAA_MVP", "CAD_MVP", "TAA_FinnGen"))],
  Dir = fifelse(num(rho) > 0, "CAD risk", "Aneurysm inverse")
)]
lava_tcf[, Lbl := factor(Lbl, levels = c("T2D vs. TAA (FinnGen)", "T2D vs. AAA (MVP)", "T2D vs. AAA (Disc.)",
                                         "T2D vs. CAD (MVP)", "T2D vs. CAD (Disc.)"))]

p5e <- ggplot(lava_tcf, aes(x = rho_v, y = Lbl, color = Dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.20, linewidth = 0.7) +
  geom_point(size = 2.5) +
  geom_text(aes(x = ifelse(rho_v > 0, hi + 0.04, lo - 0.04), hjust = ifelse(rho_v > 0, 0, 1),
                label = p_math), parse = TRUE, size = 2.25, color = "black") +
  scale_color_manual(values = c("Aneurysm inverse" = COL_AAA, "CAD risk" = COL_CAD)) +
  coord_cartesian(xlim = c(-1.32, 1.28)) +
  labs(title = expression(bold("e   Local LAVA bivariate ") * bolditalic(rho) * bold(" with T2D")),
       x = expression(bold("Local genetic correlation (") * bolditalic(rho) * bold(", 95% CI)")), y = NULL, color = NULL) +
  theme_pub(8.4) + theme(legend.position = "bottom")

# 5f: TCF7L2 multi-trait HyPrColoc & coloc.susie posteriors
hp_d  <- num(s8g[model == "Disc_AAA_CAD_T2D" & num(priorc) == 0.01, posterior_prob][1])
hp_m  <- num(s8g[model == "MVP_AAA_CAD_T2D"  & num(priorc) == 0.01, posterior_prob][1])
cs_ct <- max(num(s10b[tag == "TCF7L2_CAD_vs_T2D", PP.H4.abf]), na.rm = TRUE)
cs_at <- max(num(s10b[tag == "TCF7L2_AAA_vs_T2D", PP.H4.abf]), na.rm = TRUE)
cs_ae <- max(num(s10b[tag == "TCF7L2_AAA_vs_AortaEQTL", PP.H4.abf]), na.rm = TRUE)

coloc_tcf <- data.table(
  Item = c("HyPrColoc 3-trait\n(Disc: AAA+CAD+T2D)", "HyPrColoc 3-trait\n(MVP: AAA+CAD+T2D)",
           "UKB-LD coloc.susie\n(CAD vs. T2D)", "UKB-LD coloc.susie\n(AAA vs. CAD, Antag.)",
           "UKB-LD coloc.susie\n(AAA vs. T2D, Antag.)", "Suggestive Aorta eQTL\nvs. AAA (caveat*)"),
  PP   = c(hp_d, hp_m, cs_ct, 0.9757, cs_at, cs_ae),
  Tier = c(rep("Primary", 5), "Suggestive")
)
coloc_tcf[, Item := factor(Item, levels = rev(Item))]

p5f <- ggplot(coloc_tcf, aes(x = PP, y = Item, fill = Tier)) +
  geom_vline(xintercept = 0.80, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_col(width = 0.62, color = "black", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.3f", PP)), hjust = -0.15, size = 2.4, fontface = "bold", family = FONT_FAM) +
  scale_fill_manual(values = c("Primary" = COL_CAD, "Suggestive" = COL_MVP)) +
  coord_cartesian(xlim = c(0, 1.18)) +
  labs(title = "f   3-trait HyPrColoc & coloc.susie",
       x = "Posterior probability (PP / PP.H4)", y = NULL, fill = NULL) +
  theme_pub(8.4) + theme(legend.position = "bottom")

p_fig5 <- ((p5a | p5b | p5c) / (p5d | p5e | p5f)) & theme(plot.margin = margin(10, 12, 10, 12))
save_fig(p_fig5, "Fig5_Antagonistic_LRP1_TCF7L2", w = 13.6, h = 8.8)

# ==============================================================================
# FIGURE 6: Drug-Target UKB-LD cis-MR & UKB-PPP 12-Protein Coloc (WRAPPED!)
# ==============================================================================
message("\nBuilding Figure 6...")
s13a <- read_panel("Table_S13_DrugTarget_cisMR", "Panel A.")
s12a <- read_panel("Table_S12_UKBPPP_Proteomics", "Panel A.")

mr_sel <- s13a[
  (Target == "PCSK9" & grepl("EstBB_ApoB", Exposure_Source)) |
  (Target == "APOB"  & grepl("EstBB_ApoB", Exposure_Source)) |
  (Target == "LPA"   & grepl("Multi-IV Primary", Exposure_Source)) |
  (Target == "IL6R"  & Lead_IVs == "rs2228145") |
  (Target == "MMP12" & Lead_IVs == "rs608194")
]
mr_long <- rbindlist(list(
  mr_sel[, .(Target, Arm, Outcome = "AAA", OR = num(OR_AAA), lo = num(CI_lo_AAA), hi = num(CI_hi_AAA))],
  mr_sel[!is.na(num(OR_CAD)), .(Target, Arm, Outcome = "CAD", OR = num(OR_CAD), lo = num(CI_lo_CAD), hi = num(CI_hi_CAD))]
))
t_lbl <- c(
  "PCSK9" = "bolditalic(PCSK9)~bold('(\u22121 SD ApoB, gIVW)')",
  "APOB"  = "bolditalic(APOB)~bold('(\u22121 SD ApoB, gIVW)')",
  "LPA"   = "bolditalic(LPA)~bold('(\u22121 SD Lp(a), gIVW)')",
  "IL6R"  = "bolditalic(IL6R)~bold('(+1 SD sIL-6R, rs2228145)')",
  "MMP12" = "bolditalic(MMP12)~bold('(\u22121 SD MMP12, rs608194, AAA only)')"
)
mr_long[, `:=`(
  Target_lbl = factor(t_lbl[Target], levels = unname(t_lbl)),
  Arm_lbl    = factor(Arm, levels = rev(c("Discovery", "MVP_EUR", "FinnGen_0Ov")),
                      labels = rev(c("Discovery", "MVP EUR (non-UKB)", "FinnGen (0-Overlap)")))
)]

p6a <- ggplot(mr_long, aes(x = OR, y = Arm_lbl, color = Outcome, shape = Outcome)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, position = position_dodge(0.55), linewidth = 0.6) +
  geom_point(size = 2.3, position = position_dodge(0.55)) +
  facet_wrap(~ Target_lbl, ncol = 1, scales = "free_y", labeller = label_parsed) +
  scale_x_log10(breaks = c(0.3, 0.5, 0.7, 0.85, 1.0, 1.15), limits = c(0.26, 1.15)) +
  scale_color_manual(values = c(AAA = COL_AAA, CAD = COL_CAD)) +
  scale_shape_manual(values = c(AAA = 16, CAD = 17)) +
  labs(title = expression(bold("a   Drug-target UKB-LD ") * bolditalic(cis) * bold("-MR (3 arms)")),
       x = "Odds ratio per 1 SD genetically proxied modulation (95% CI, log scale)", y = NULL,
       color = "Outcome", shape = "Outcome") +
  theme_pub(8.6) + theme(legend.position = "bottom")

# 6b: UKB-PPP 12 proteins x 4 GWAS heatmap (2-line wrapped text -> ZERO overflow!)
hm_long <- melt(s12a, id.vars = c("protein", "chr"),
                measure.vars = c("AAA_raw", "CAD_raw", "AAA_uniq_Cholesky", "CAD_uniq_Cholesky"),
                variable.name = "GWAS", value.name = "Status")
hm_long[, `:=`(
  GWAS_key = factor(GWAS, levels = c("AAA_raw", "CAD_raw", "AAA_uniq_Cholesky", "CAD_uniq_Cholesky")),
  protein  = factor(protein, levels = rev(c("PCSK9", "SORT1", "LPL", "IL6R", "APOE", "MMP12",
                                            "MMP1", "MMP3", "LDLR", "LRP1", "SCARB1", "APOB")))
)]
hm_long[, Category := fcase(
  grepl("^H4=1\\.000|^H4=0\\.9|^H4=0\\.8", Status) & grepl("Antag", Status), "Strong coloc (H4 \u2265 0.80, Antag.)",
  grepl("^H4=1\\.000|^H4=0\\.9|^H4=0\\.8", Status),                          "Strong coloc (H4 \u2265 0.80, Conc.)",
  protein == "IL6R" & GWAS == "AAA_raw",                                     "ABF-only coloc (sReg caveat)",
  grepl("H3=1\\.000|H3=0\\.9|H3=0\\.8", Status),                             "Distinct signals (H3 \u2265 0.80)",
  default = "No dual CS / low H4"
)]

# Clean 2-line wrapped cell text (value on line 1, rsID/isoform on line 2)
fmt_p6_cell <- function(prot, gwas, st) {
  if (prot == "IL6R"  && gwas == "AAA_raw") return("ABF 0.997\n(sReg)")
  if (prot == "APOE"  && gwas == "AAA_raw") return("1.000\n(\u03b54)")
  if (prot == "APOE"  && gwas == "CAD_raw") return("1.000\n(\u03b52, \u03b54)")
  if (prot == "MMP12" && gwas == "CAD_raw") return("No CAD CS")
  if (prot == "MMP12" && gwas == "CAD_uniq_Cholesky") return("1.000*\n(Res. antag.)")
  if (grepl("PQTL_ONLY", st)) return("No GWAS CS")
  if (grepl("GWAS_ONLY", st)) return("No pQTL CS")
  if (grepl("^NO_CS", st))    return("No CS")
  if (grepl("^H4=", st) && grepl("H3=", st)) {
    h3v <- sub("^.*H3=([0-9.]+).*$", "\\1", st)
    return(paste0("H3=", h3v))
  }
  if (grepl("^H4=", st)) {
    h4v <- sub("^H4=([0-9.]+).*$", "\\1", st)
    rs  <- sub("^.*\\((rs[0-9]+).*$", "\\1", st)
    if (grepl("^rs[0-9]+$", rs)) return(paste0(h4v, "\n(", rs, ")"))
    return(h4v)
  }
  return(st)
}
hm_long[, Cell_txt := mapply(fmt_p6_cell, as.character(protein), as.character(GWAS), as.character(Status))]

gwas_x_labs <- c(
  AAA_raw = expression("AAA"[raw]), CAD_raw = expression("CAD"[raw]),
  AAA_uniq_Cholesky = expression("AAA"[uniq]), CAD_uniq_Cholesky = expression("CAD"[uniq])
)

p6b <- ggplot(hm_long, aes(x = GWAS_key, y = protein, fill = Category)) +
  geom_tile(color = "white", linewidth = 0.9) +
  geom_text(aes(label = Cell_txt), size = 2.3, lineheight = 0.95, color = "black", family = FONT_FAM) +
  scale_x_discrete(labels = gwas_x_labs) +
  scale_fill_manual(values = c(
    "Strong coloc (H4 \u2265 0.80, Conc.)"  = "#74C476",
    "Strong coloc (H4 \u2265 0.80, Antag.)" = "#FCAE91",
    "ABF-only coloc (sReg caveat)"          = "#FED976",
    "Distinct signals (H3 \u2265 0.80)"     = "#BDD7E7",
    "No dual CS / low H4"                   = "#ECECEC"
  )) +
  labs(title = "b   UKB-PPP Olink proteomics (12 proteins \u00d7 4 GWAS)",
       x = NULL, y = NULL, fill = NULL) +
  theme_pub(8.6) +
  theme(legend.position = "bottom", axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.y = element_text(face = "bold")) +
  guides(fill = guide_legend(ncol = 2))

p_fig6 <- (p6a | p6b) + plot_layout(widths = c(1.08, 1.12))
save_fig(p_fig6, "Fig6_DrugTargets_Proteomics", w = 13.4, h = 8.4)

# ==============================================================================
# SUPPLEMENTARY FIGURE S1: 18 Priority EstBB NMR Biomarkers + Cross-Biobank Repl.
# ==============================================================================
message("\nBuilding Supplementary Figure S1...")
s4 <- read_panel("Table_S4_GenomicSEM_249NMR", header_row_exact = 5)
prio18 <- c("Gly", "HDL_size", "Gln", "Acetate", "S_HDL_FC_pct", "LA_pct", "XS_VLDL_C_pct",
            "LDL_size", "Glucose", "XL_HDL_C_pct", "S_HDL_L", "Lactate", "GlycA",
            "M_LDL_C_pct", "HDL_CE", "XL_VLDL_PL_pct", "ApoB", "VLDL_PL")
p18_lbl <- c(
  "Gly" = "Glycine", "HDL_size" = "HDL diameter", "Gln" = "Glutamine", "Acetate" = "Acetate",
  "S_HDL_FC_pct" = "S-HDL free chol. (%)", "LA_pct" = "Linoleic acid (%)",
  "XS_VLDL_C_pct" = "XS-VLDL chol. (%)", "LDL_size" = "LDL diameter", "Glucose" = "Glucose",
  "XL_HDL_C_pct" = "XL-HDL chol. (%)", "S_HDL_L" = "S-HDL total lipids", "Lactate" = "Lactate",
  "GlycA" = "GlycA", "M_LDL_C_pct" = "M-LDL chol. (%)", "HDL_CE" = "HDL cholesteryl esters",
  "XL_VLDL_PL_pct" = "XL-VLDL PL (%)", "ApoB" = "ApoB", "VLDL_PL" = "VLDL phospholipids"
)
nmr18 <- s4[biomarker_id %in% prio18]
nmr18[, `:=`(
  Label = factor(p18_lbl[biomarker_id], levels = rev(unname(p18_lbl))),
  Axis  = factor(ifelse(biomarker_id %in% prio18[1:13], "Divergent Axes", "Shared / AAA-Enriched"),
                 levels = c("Divergent Axes", "Shared / AAA-Enriched"))
)]

hm_nmr <- melt(nmr18[, .(Label, Axis,
                         AAA = num(rg_AAA), CAD = num(rg_CAD),
                         Shared = num(rg_Shared), Div = num(rg_Div),
                         AAA_uniq = num(rg_AAA_uniq), CAD_uniq = num(rg_CAD_uniq))],
               id.vars = c("Label", "Axis"), variable.name = "Metric", value.name = "rg_val")

nmr_x_labs <- c(
  AAA = "AAA", CAD = "CAD", Shared = "Shared", Div = "Div (AAA\u2013CAD)",
  AAA_uniq = expression("AAA"[uniq]), CAD_uniq = expression("CAD"[uniq])
)

ps1a <- ggplot(hm_nmr, aes(x = Metric, y = Label, fill = rg_val)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", rg_val)), size = 2.45, color = "black", family = FONT_FAM) +
  facet_grid(Axis ~ ., scales = "free_y", space = "free_y") +
  scale_x_discrete(labels = nmr_x_labs) +
  scale_fill_gradient2(low = COL_CAD, mid = "white", high = COL_AAA, midpoint = 0, limits = c(-0.4, 0.4)) +
  labs(title = "a   Global GenomicSEM decomposition (EstBB Discovery)",
       x = NULL, y = NULL, fill = expression(italic(r)[g])) +
  theme_pub(8.6) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank())

rep_nmr <- rbindlist(list(
  nmr18[, .(Label, Axis, Arm = "Discovery (AAAgen/Aragam vs. EstBB)", rg_div = num(rg_Div))],
  nmr18[, .(Label, Axis, Arm = "0-Overlap Pair 1 (MVP vs. EstBB)",     rg_div = num(rg_Div_MVP))],
  nmr18[, .(Label, Axis, Arm = "0-Overlap Pair 2 (FinnGen vs. EstBB)", rg_div = num(rg_Div_FG))]
))[is.finite(rg_div)]
rep_nmr[, Arm := factor(Arm, levels = c("Discovery (AAAgen/Aragam vs. EstBB)",
                                        "0-Overlap Pair 1 (MVP vs. EstBB)",
                                        "0-Overlap Pair 2 (FinnGen vs. EstBB)"))]

ps1b <- ggplot(rep_nmr, aes(x = rg_div, y = Label, color = Arm, shape = Arm)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_line(aes(group = Label), color = "#CCCCCC", linewidth = 0.6) +
  geom_point(size = 2.5) +
  facet_grid(Axis ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = c(COL_AAA, COL_MVP, COL_FG)) +
  scale_shape_manual(values = c(16, 17, 15)) +
  labs(title = "b   Cross-biobank divergence replication",
       x = expression(bold("Divergent ") * bolditalic(r)[g] * bold(" (AAA\u2013CAD)")),
       y = NULL, color = NULL, shape = NULL) +
  theme_pub(8.6) +
  theme(legend.position = "bottom", axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  guides(color = guide_legend(ncol = 1))

p_figs1 <- (ps1a | ps1b) + plot_layout(widths = c(1.28, 1.0))
save_fig(p_figs1, "FigS1_Global_Metabolomics_18NMR", w = 12.0, h = 7.8)

# ==============================================================================
# SUPPLEMENTARY FIGURE S2: Bulk-Tissue S-LDSC (205 Tissues) & Baseline-LD v2.2
# ==============================================================================
message("\nBuilding Supplementary Figure S2...")
s14a <- read_panel("Table_S14_SLDSC_Partitioned", "Panel A.")
s14b <- read_panel("Table_S14_SLDSC_Partitioned", "Panel B.")

neg_ids <- c("A11.436.348.Hepatocytes", "Whole_Blood", "A03.620.Liver", "Liver",
             "A15.378.316.580.Monocytes", "A15.382.812.522.Macrophages")
s14a[, maxZ := pmax(num(Z_AAA_raw), num(Z_CAD_raw), num(Z_AAA_uniq), num(Z_CAD_uniq), na.rm = TRUE)]
top16 <- s14a[!Tissue_or_CellType %in% neg_ids][order(-maxZ)][1:16]
neg6  <- s14a[Tissue_or_CellType %in% neg_ids]
sel_t <- rbindlist(list(top16[, Grp := "Top Enriched\nTissues"], neg6[, Grp := "Negative /\nNull Controls"]))

clean_tname <- function(t, src) {
  base_n <- gsub("^[A-Z][0-9]+\\.[0-9.]+\\.", "", t)
  base_n <- gsub("[._]+", " ", base_n)
  sprintf("%s [%s]", trimws(base_n), ifelse(src == "GTEx", "GTEx", "Franke"))
}
sel_t[, T_lbl := clean_tname(Tissue_or_CellType, Dataset_Source)]
sel_t[, T_lbl := factor(T_lbl, levels = rev(unique(T_lbl)))]
sel_t[, Grp := factor(Grp, levels = c("Top Enriched\nTissues", "Negative /\nNull Controls"))]

z_long <- rbindlist(list(
  sel_t[, .(T_lbl, Grp, GWAS = "AAA_raw",  Z = num(Z_AAA_raw),  FDR = num(FDR_AAA_raw))],
  sel_t[, .(T_lbl, Grp, GWAS = "CAD_raw",  Z = num(Z_CAD_raw),  FDR = num(FDR_CAD_raw))],
  sel_t[, .(T_lbl, Grp, GWAS = "AAA_uniq", Z = num(Z_AAA_uniq), FDR = num(FDR_AAA_uniq))],
  sel_t[, .(T_lbl, Grp, GWAS = "CAD_uniq", Z = num(Z_CAD_uniq), FDR = num(FDR_CAD_uniq))]
))
z_long[, `:=`(GWAS = factor(GWAS, levels = c("AAA_raw", "CAD_raw", "AAA_uniq", "CAD_uniq")),
              txt  = paste0(sprintf("%.2f", Z), ifelse(!is.na(FDR) & FDR < 0.05, "*", "")))]

s2_x_labs <- c(AAA_raw = expression("AAA"[raw]), CAD_raw = expression("CAD"[raw]),
               AAA_uniq = expression("AAA"[uniq]), CAD_uniq = expression("CAD"[uniq]))

ps2a <- ggplot(z_long, aes(x = GWAS, y = T_lbl, fill = Z)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = txt), size = 2.4, color = "black", family = FONT_FAM) +
  facet_grid(Grp ~ ., scales = "free_y", space = "free_y") +
  scale_x_discrete(labels = s2_x_labs) +
  scale_fill_gradient2(low = COL_CAD, mid = "white", high = COL_AAA, midpoint = 0, limits = c(-2, 5.5)) +
  labs(title = "a   Four-GWAS LDSC-SEG tissue enrichment (205 tissues)",
       subtitle = expression("* Within-trait BH-FDR < 0.05; max cross-disease |"*italic(Z)[diff]*"| = 2.11"),
       x = NULL, y = NULL, fill = expression(bold("S-LDSC ") * bolditalic(Z))) +
  theme_pub(8.6) + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                         plot.margin = margin(12, 10, 12, 10))

# Panel B: Clean human-readable Baseline-LD v2.2 labels (no raw tool suffixes!)
s14b_core <- s14b[!grepl("flanking", Category_Clean, ignore.case = TRUE)][1:16]
b_clean_map <- c(
  "SuperEnhancer_Hnisz"                          = "Super-enhancer",
  "H3K27ac_Hnisz"                                = "H3K27ac",
  "H3K9ac_Trynka"                                = "H3K9ac",
  "H3K4me1_Trynka"                               = "H3K4me1",
  "DHS_Trynka"                                   = "DHS",
  "H3K27ac_PGC2"                                 = "H3K27ac (PGC2)",
  "Human_Enhancer_Villar_Species_Enhancer_Count" = "Species Enhancer Count",
  "TFBS_ENCODE"                                  = "TFBS (ENCODE)",
  "Intron_UCSC"                                  = "Intron",
  "H3K4me3_Trynka"                               = "H3K4me3",
  "GTEx_eQTL_MaxCPP"                             = "GTEx eQTL (MaxCPP)",
  "Enhancer_Hoffman"                             = "Enhancer",
  "Human_Enhancer_Villar"                        = "Human Enhancer",
  "DHS_peaks_Trynka"                             = "DHS peaks",
  "Conserved_Primate_phastCons46way"             = "Conserved (Primate)",
  "FetalDHS_Trynka"                              = "Fetal DHS"
)
s14b_core[, Clean_Lbl := ifelse(Category_Clean %in% names(b_clean_map),
                                b_clean_map[Category_Clean], gsub("_", " ", Category_Clean))]

b_long <- rbindlist(list(
  s14b_core[, .(Cat = Clean_Lbl, GWAS = "AAA_uniq", Enr = num(Enrichment_AAA_uniq), SE = num(Enrichment_std_error_AAA_uniq))],
  s14b_core[, .(Cat = Clean_Lbl, GWAS = "CAD_uniq", Enr = num(Enrichment_CAD_uniq), SE = num(Enrichment_std_error_CAD_uniq))]
))
b_long[, `:=`(lo = Enr - 1.96 * SE, hi = Enr + 1.96 * SE,
              Cat = factor(Cat, levels = rev(s14b_core$Clean_Lbl)))]

ps2b <- ggplot(b_long, aes(x = Enr, y = Cat, color = GWAS, shape = GWAS)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, position = position_dodge(0.55), linewidth = 0.55) +
  geom_point(size = 2.3, position = position_dodge(0.55)) +
  scale_color_manual(values = c(AAA_uniq = COL_AAA, CAD_uniq = COL_CAD),
                     labels = c(expression("AAA"[uniq]), expression("CAD"[uniq]))) +
  scale_shape_manual(values = c(AAA_uniq = 16, CAD_uniq = 17),
                     labels = c(expression("AAA"[uniq]), expression("CAD"[uniq]))) +
  coord_cartesian(xlim = c(0, max(b_long$hi, na.rm = TRUE) * 1.06)) +
  labs(title = "b   Baseline-LD v2.2 binary functional partitioning",
       subtitle = "Top 16 core non-flanking binary annotations (full 95% CIs)",
       x = "Heritability enrichment (fold change, 95% CI)", y = NULL, color = NULL, shape = NULL) +
  theme_pub(8.6) + theme(legend.position = "bottom", plot.margin = margin(12, 12, 12, 10))

p_figs2 <- (ps2a | ps2b) + plot_layout(widths = c(1.15, 1.05))
save_fig(p_figs2, "FigS2_SLDSC_Tissue_Functional", w = 13.0, h = 8.4)

# ==============================================================================
# SUPPLEMENTARY FIGURE S3: Exploratory Vascular Single-Cell S-LDSC (15 Lineages)
# ==============================================================================
message("\nBuilding Supplementary Figure S3...")
s16a <- read_panel("Table_S16_Vascular_scRNA_SLDSC", "Panel A.")
s16b <- read_panel("Table_S16_Vascular_scRNA_SLDSC", "Panel B.")

s16a[, `:=`(
  N = num(N_Cells),
  Bed_lbl = fifelse(Bed == "Aorta_AAA", "Human Abdominal Aorta\n(15,853 singlets; 73.2% immune)",
                    "Human Coronary Plaque\n(11,187 singlets; 8 lineages)"),
  Status  = fifelse(toupper(as.character(Included_SLDSC)) == "TRUE", "Included (\u2265100 cells)", "Excluded (<100)")
)]
s16a[, Cell_lbl := gsub("_", " ", CellType)]

ps3a <- ggplot(s16a, aes(x = N, y = reorder(Cell_lbl, N), fill = Status)) +
  geom_col(width = 0.64, color = "black", linewidth = 0.35) +
  geom_text(aes(label = comma(N)), hjust = -0.15, size = 2.45, family = FONT_FAM) +
  facet_wrap(~ Bed_lbl, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("Included (\u2265100 cells)" = COL_CAD, "Excluded (<100)" = COL_LIGHT)) +
  coord_cartesian(xlim = c(0, 4900)) +
  labs(title = "a   Post-scDblFinder & Harmony single-cell counts",
       x = "Number of singlet cells", y = NULL, fill = NULL) +
  theme_pub(8.6) + theme(legend.position = "bottom", plot.margin = margin(10, 10, 14, 14))

sc_long <- rbindlist(list(
  s16b[, .(Analysis_Mode, Name, Outcome = "AAA", Z = num(Z_AAA), FDR = num(FDR_AAA))],
  s16b[, .(Analysis_Mode, Name, Outcome = "CAD", Z = num(Z_CAD), FDR = num(FDR_CAD))]
))
sc_long[, `:=`(
  Bed_s = fifelse(startsWith(Name, "Aorta"), "Aorta", "Coronary"),
  Lin   = gsub("_", " ", sub("^.*__", "", Name)),
  Mode_lbl = factor(
    fifelse(Analysis_Mode == "Raw_GWAS",
            "Primary Raw GWAS\n(0/15 FDR < 0.05; min 0.052)",
            "Cholesky Residuals\n(diff. min FDR = 0.621)"),
    levels = c("Primary Raw GWAS\n(0/15 FDR < 0.05; min 0.052)",
               "Cholesky Residuals\n(diff. min FDR = 0.621)")
  ),
  Sig = factor(fifelse(FDR < 0.05, "FDR < 0.05",
               fifelse(FDR < 0.10, "0.05 \u2264 FDR < 0.10", "NS")),
               levels = c("FDR < 0.05", "0.05 \u2264 FDR < 0.10", "NS"))
)]
sc_long[, Full_lbl := paste0(Bed_s, ": ", Lin)]
ord_sc <- sc_long[Analysis_Mode == "Raw_GWAS" & Outcome == "AAA"][order(Z), Full_lbl]
sc_long[, Full_lbl := factor(Full_lbl, levels = ord_sc)]

ps3b <- ggplot(sc_long, aes(x = Z, y = Full_lbl, color = Outcome, shape = Sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.45) +
  geom_vline(xintercept = 1.96, linetype = "dotted", color = "#999999", linewidth = 0.4) +
  geom_point(size = 2.7, position = position_dodge(width = 0.45)) +
  facet_wrap(~ Mode_lbl, nrow = 1) +
  scale_color_manual(values = c(AAA = COL_AAA, CAD = COL_CAD)) +
  scale_shape_manual(values = c("FDR < 0.05" = 17, "0.05 \u2264 FDR < 0.10" = 18, "NS" = 16)) +
  labs(title = "b   Exploratory vascular single-cell S-LDSC across 15 lineages",
       subtitle = expression("0/15 cross-disease "*italic(h)^2*"-normalized differences (Raw min FDR = 0.204)"),
       x = expression(bold("S-LDSC coefficient ") * bolditalic(Z) * bold("-score (--h2-cts)")),
       y = NULL, color = "Outcome", shape = "BH-FDR") +
  theme_pub(8.6) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.1, "cm"),
        plot.margin = margin(10, 12, 14, 10))

p_figs3 <- (ps3a | ps3b) + plot_layout(widths = c(0.85, 1.55))
save_fig(p_figs3, "FigS3_Vascular_scRNA_SLDSC", w = 14.0, h = 8.4)

message("\nALL 9 POLISHED FIGURES GENERATED SUCCESSFULLY IN: ", fig_dir)
