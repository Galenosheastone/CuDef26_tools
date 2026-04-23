#!/usr/bin/env Rscript

# Build the PCA figure set for this project.
# Run from the project folder with:
#   Rscript make_pi_pca_figures.R
# Optional:
#   Rscript make_pi_pca_figures.R path/to/input.csv path/to/output_dir
#   Rscript make_pi_pca_figures.R --include-glucose-mannose
#   Rscript make_pi_pca_figures.R path/to/input.csv path/to/output_dir --include-glucose-mannose

options(stringsAsFactors = FALSE)

get_script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(file_arg) == 0) {
    return(normalizePath(getwd()))
  }
  dirname(normalizePath(sub("^--file=", "", file_arg[1])))
}

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript make_pi_pca_figures.R [input.csv] [output_dir] [--include-glucose-mannose|--exclude-glucose-mannose]",
      "",
      "Default behavior:",
      "  --exclude-glucose-mannose",
      sep = "\n"
    )
  )
}

raw_args <- commandArgs(trailingOnly = TRUE)
include_glucose_mannose <- FALSE
positional_args <- character(0)

for (arg in raw_args) {
  if (arg == "--include-glucose-mannose") {
    include_glucose_mannose <- TRUE
  } else if (arg == "--exclude-glucose-mannose") {
    include_glucose_mannose <- FALSE
  } else if (arg %in% c("-h", "--help")) {
    print_usage()
    quit(save = "no", status = 0)
  } else {
    positional_args <- c(positional_args, arg)
  }
}

if (length(positional_args) > 2) {
  print_usage()
  stop("Expected at most 2 positional arguments: [input.csv] [output_dir]")
}

project_dir <- get_script_dir()
input_path <- if (length(positional_args) >= 1) positional_args[1] else file.path(project_dir, "CuDef2026_analysis_gos_4_16_26_merged_metadata.csv")
out_dir <- if (length(positional_args) >= 2) positional_args[2] else dirname(input_path)

if (!file.exists(input_path)) {
  stop("Input file not found: ", input_path)
}

df <- read.csv(input_path, check.names = FALSE)

# ---- 1. Choose metabolite columns and drop sugars for the main PCA ----
all_metabolite_cols <- names(df)[5:52]
metabolite_cols <- if (include_glucose_mannose) {
  all_metabolite_cols
} else {
  setdiff(all_metabolite_cols, c("Glucose", "Mannose"))
}
analysis_tag <- if (include_glucose_mannose) "all_metabolites" else "no_glucose_mannose"
analysis_label <- if (include_glucose_mannose) "All Metabolites" else "Without Glucose/Mannose"

cat("Running PCA figure build in mode: ", analysis_label, "\n", sep = "")
cat("Input file: ", normalizePath(input_path), "\n", sep = "")
cat("Output directory: ", normalizePath(out_dir, mustWork = FALSE), "\n\n", sep = "")

# ---- 2. Small helper functions used by multiple figure panels ----
fmt_p <- function(p) {
  if (!is.finite(p)) {
    return("p = NA")
  }
  if (p < 0.001) {
    return(paste0("p = ", format(p, scientific = TRUE, digits = 2)))
  }
  paste0("p = ", format(round(p, 3), nsmall = 3))
}

make_boxplot_panel <- function(values, groups, cols, main, p_label, ylab = "PC1 score") {
  keep <- !is.na(groups) & !is.na(values)
  groups <- groups[keep]
  values <- values[keep]
  group_levels <- levels(groups)
  counts <- table(groups)
  x_labs <- paste0(group_levels, "\n(n=", counts[group_levels], ")")

  boxplot(
    values ~ groups,
    col = cols[group_levels],
    border = "#333333",
    outline = FALSE,
    ylab = ylab,
    xlab = "",
    xaxt = "n",
    main = paste(main, "\n", p_label),
    cex.main = 0.95
  )
  axis(1, at = seq_along(group_levels), labels = x_labs, cex.axis = 0.85)
  stripchart(
    values ~ groups,
    vertical = TRUE,
    method = "jitter",
    jitter = 0.15,
    pch = 21,
    bg = "#ffffff",
    col = "#333333",
    add = TRUE
  )
  abline(h = 0, lty = 3, col = "#999999")
}

make_scatter_panel <- function(x, y, main, xlab, point_col = "#2c3e50") {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))

  plot(
    x, y,
    pch = 21,
    bg = point_col,
    col = "#333333",
    cex = 1.3,
    main = paste0(main, "\n", "rho = ", round(unname(ct$estimate), 3), ", ", fmt_p(ct$p.value)),
    xlab = xlab,
    ylab = "PC1 score"
  )
  abline(lm(y ~ x), col = "#d95f02", lwd = 2)
  abline(h = 0, lty = 3, col = "#999999")
}

make_continuous_pca_plot <- function(df, value_col, out_path, main_title, xlab, ylab) {
  vals <- as.numeric(df[[value_col]])
  ok <- is.finite(vals)
  pal <- colorRampPalette(c("#2c7bb6", "#ffffbf", "#d7191c"))(100)
  idx <- rep(NA_integer_, length(vals))

  if (any(ok)) {
    rng <- range(vals[ok], na.rm = TRUE)
    if (diff(rng) == 0) {
      idx[ok] <- 50
    } else {
      scaled <- (vals[ok] - rng[1]) / diff(rng)
      idx[ok] <- pmax(1, pmin(100, floor(scaled * 99) + 1))
    }
  }

  cols <- ifelse(ok, pal[idx], "#bdbdbd")
  rng <- range(vals[ok], na.rm = TRUE)
  med <- median(vals[ok], na.rm = TRUE)
  png(out_path, width = 1180, height = 820, res = 140)
  layout(matrix(c(1, 2), nrow = 1), widths = c(5.2, 1.1))

  par(mar = c(5, 5, 4.5, 2), xpd = NA)
  plot(
    df$PC1, df$PC2,
    pch = 19,
    cex = 1.4,
    col = cols,
    xlab = xlab,
    ylab = ylab,
    main = main_title,
    cex.main = 1.05
  )
  text(df$PC1, df$PC2, labels = df$study_id, pos = 3, cex = 0.7, col = "#444444")
  abline(v = 0, h = 0, lty = 3, col = "#bbbbbb")
  grid()

  par(mar = c(5, 2, 4.5, 5))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = rng)
  y_breaks <- seq(rng[1], rng[2], length.out = length(pal) + 1)
  rect(0.25, y_breaks[-length(y_breaks)], 0.65, y_breaks[-1], col = pal, border = NA)
  rect(0.25, rng[1], 0.65, rng[2], border = "#555555")
  axis(4, at = c(rng[1], med, rng[2]), labels = round(c(rng[1], med, rng[2]), 2), las = 1, cex.axis = 0.9)
  text(0.45, rng[2] + 0.06 * diff(rng), labels = value_col, font = 2, cex = 0.95, xpd = NA)
  text(0.18, rng[2], labels = "High", adj = 1, cex = 0.8, col = "#444444", xpd = NA)
  text(0.18, rng[1], labels = "Low", adj = 1, cex = 0.8, col = "#444444", xpd = NA)
  dev.off()
}

annotation_bar <- function(color_vec, label) {
  n <- length(color_vec)
  par(mar = c(0.2, 6, 0.2, 1))
  plot.new()
  plot.window(xlim = c(0.5, n + 0.5), ylim = c(0, 1))
  rect(seq_len(n) - 0.5, 0, seq_len(n) + 0.5, 1, col = color_vec, border = NA)
  text(0.45, 0.5, label, xpd = NA, adj = 1, cex = 0.9)
}

draw_heatmap_legend <- function(pal, zlim) {
  par(mar = c(1.4, 8, 1.8, 2))
  plot.new()
  plot.window(xlim = c(zlim[1], zlim[2]), ylim = c(0, 1.35))
  xs <- seq(zlim[1], zlim[2], length.out = length(pal) + 1)
  rect(xs[-length(xs)], 0.25, xs[-1], 0.6, col = pal, border = NA)
  rect(zlim[1], 0.25, zlim[2], 0.6, border = "#555555")
  axis(1, at = c(zlim[1], 0, zlim[2]), labels = c(zlim[1], 0, zlim[2]), cex.axis = 0.9, line = -0.6)
}

draw_annotation_legend <- function(ctp_cols, inpt_cols, cudef_cols) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend(
    "center",
    legend = c("CTP 1", "CTP 2", "CTP 3", "No metadata", "Outpatient", "Inpatient", "Adequate", "Deficient"),
    fill = c(ctp_cols["CTP 1"], ctp_cols["CTP 2"], ctp_cols["CTP 3"], ctp_cols["No metadata"],
             inpt_cols["Outpatient"], inpt_cols["Inpatient"], cudef_cols["adeq"], cudef_cols["def"]),
    border = NA,
    bty = "n",
    ncol = 4,
    cex = 0.9
  )
}

# ---- 3. Build the PCA object and metadata labels used across figures ----
X <- as.data.frame(lapply(df[metabolite_cols], as.numeric))
Xlog <- log2(X + 1)
pca <- prcomp(Xlog, center = TRUE, scale. = FALSE)
df$PC1 <- pca$x[, 1]
df$PC2 <- pca$x[, 2]

km <- kmeans(matrix(df$PC1, ncol = 1), centers = 2, nstart = 100)
centers <- tapply(df$PC1, km$cluster, mean)
left_lab <- as.integer(names(which.min(centers)))
df$pc1_mode <- ifelse(km$cluster == left_lab, "left_mode", "right_mode")

matched <- subset(df, metadata_match == "yes")

df$ctpclass_label <- ifelse(
  df$metadata_match == "yes" & !is.na(df$ctpclass),
  paste("CTP", df$ctpclass),
  "No metadata"
)
df$ctpclass_label <- factor(df$ctpclass_label, levels = c("CTP 1", "CTP 2", "CTP 3", "No metadata"))
df$inpt_label <- ifelse(df$inpt == 1, "Inpatient", "Outpatient")
df$inpt_label[df$metadata_match == "no"] <- "Outpatient"
df$inpt_label <- factor(df$inpt_label, levels = c("Outpatient", "Inpatient"))

matched$ctpclass_label <- factor(paste("CTP", matched$ctpclass), levels = c("CTP 1", "CTP 2", "CTP 3"))
matched$inpt_label <- factor(ifelse(matched$inpt == 1, "Inpatient", "Outpatient"), levels = c("Outpatient", "Inpatient"))
matched$cudef_label <- factor(matched[["CuDef Status"]], levels = c("adeq", "def"))

var_explained <- 100 * summary(pca)$importance[2, 1:2]
ctp_cols <- c("CTP 1" = "#1b9e77", "CTP 2" = "#d95f02", "CTP 3" = "#7570b3", "No metadata" = "#bdbdbd")
inpt_cols <- c("Outpatient" = "#2c7fb8", "Inpatient" = "#d7191c")
cudef_cols <- c("adeq" = "#e7298a", "def" = "#66a61e")

# ---- 4. Figure 1: PCA colored by CTP class and shaped by inpatient status ----
pca_out <- if (include_glucose_mannose) {
  file.path(out_dir, "PI_Figure1_PCA_all_metabolites_by_ctpclass.png")
} else {
  file.path(out_dir, "PI_Figure1_PCA_by_ctpclass.png")
}
png(pca_out, width = 1120, height = 820, res = 140)
par(mar = c(5, 5, 4.5, 12), xpd = NA)
plot(
  df$PC1, df$PC2,
  pch = ifelse(df$inpt_label == "Inpatient", 17, 19),
  cex = 1.4,
  col = ctp_cols[as.character(df$ctpclass_label)],
  xlab = sprintf("PC1 (%.1f%%)", var_explained[1]),
  ylab = sprintf("PC2 (%.1f%%)", var_explained[2]),
  main = sprintf("Figure 1. PCA %s\nColor = CTP Class, Shape = Inpatient Status", analysis_label),
  cex.main = 1.05
)
abline(v = 0, h = 0, lty = 3, col = "#bbbbbb")
grid()
legend("topright", inset = c(-0.32, 0.01), legend = names(ctp_cols), col = ctp_cols, pch = 19, bty = "n", title = "Color", cex = 0.95)
legend("right", inset = c(-0.32, 0.34), legend = names(inpt_cols), pch = c(19, 17), pt.cex = 1.15, bty = "n", title = "Shape", cex = 0.95)
dev.off()

# ---- 5. Supplemental PCA overlays: color the same PCA by continuous metadata ----
cp_pca_out <- file.path(out_dir, sprintf("PCA_%s_by_Cp_activity.png", analysis_tag))
make_continuous_pca_plot(
  df,
  "Cp activity",
  cp_pca_out,
  sprintf("PCA %s Colored by Cp Activity", analysis_label),
  sprintf("PC1 (%.1f%%)", var_explained[1]),
  sprintf("PC2 (%.1f%%)", var_explained[2])
)

zn_pca_out <- file.path(out_dir, sprintf("PCA_%s_by_zn.png", analysis_tag))
make_continuous_pca_plot(
  df,
  "zn",
  zn_pca_out,
  sprintf("PCA %s Colored by Zn", analysis_label),
  sprintf("PC1 (%.1f%%)", var_explained[1]),
  sprintf("PC2 (%.1f%%)", var_explained[2])
)

fe_pca_out <- file.path(out_dir, sprintf("PCA_%s_by_Fe.png", analysis_tag))
make_continuous_pca_plot(
  df,
  "fe",
  fe_pca_out,
  sprintf("PCA %s Colored by Fe", analysis_label),
  sprintf("PC1 (%.1f%%)", var_explained[1]),
  sprintf("PC2 (%.1f%%)", var_explained[2])
)

# ---- 6. Figure 2: PC1 split across categorical metadata groups ----
kw_ctp <- kruskal.test(PC1 ~ ctpclass_label, data = matched)$p.value
wil_inpt <- wilcox.test(PC1 ~ inpt_label, data = matched, exact = FALSE)$p.value
wil_cudef <- wilcox.test(PC1 ~ cudef_label, data = matched, exact = FALSE)$p.value

box_out <- if (include_glucose_mannose) {
  file.path(out_dir, "PI_Figure2_PC1_by_metadata_groups_all_metabolites.png")
} else {
  file.path(out_dir, "PI_Figure2_PC1_by_metadata_groups.png")
}
png(box_out, width = 1500, height = 650, res = 150)
par(mfrow = c(1, 3), mar = c(6.5, 4.5, 4, 1))
make_boxplot_panel(matched$PC1, matched$ctpclass_label, ctp_cols, sprintf("PC1 by CTP Class\n(%s PCA)", analysis_label), fmt_p(kw_ctp))
make_boxplot_panel(matched$PC1, matched$inpt_label, inpt_cols, sprintf("PC1 by Inpatient Status\n(%s PCA)", analysis_label), fmt_p(wil_inpt), ylab = "")
make_boxplot_panel(matched$PC1, matched$cudef_label, cudef_cols, sprintf("PC1 by CuDef Status\n(%s PCA)", analysis_label), fmt_p(wil_cudef), ylab = "")
dev.off()

# ---- 7. Figure 3: PC1 against continuous clinical measurements ----
scatter_out <- if (include_glucose_mannose) {
  file.path(out_dir, "PI_Figure3_PC1_vs_continuous_metadata_all_metabolites.png")
} else {
  file.path(out_dir, "PI_Figure3_PC1_vs_continuous_metadata.png")
}
png(scatter_out, width = 1500, height = 650, res = 150)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 1))
make_scatter_panel(as.numeric(matched[["Cp activity"]]), matched$PC1, sprintf("PC1 vs Cp Activity\n(%s PCA)", analysis_label), "Cp activity", "#5e81ac")
make_scatter_panel(as.numeric(matched$zn), matched$PC1, sprintf("PC1 vs Zn\n(%s PCA)", analysis_label), "Zn", "#88c0d0")
make_scatter_panel(as.numeric(matched$fe), matched$PC1, sprintf("PC1 vs Fe\n(%s PCA)", analysis_label), "Fe", "#ebcb8b")
dev.off()

# ---- 8. Figure 4: Heatmap of the metabolites with the largest PC1 loadings ----
loading_rank <- sort(abs(pca$rotation[, 1]), decreasing = TRUE)
top_metabolites <- names(loading_rank)[1:15]

matched_idx <- which(df$metadata_match == "yes")
ordered_idx <- matched_idx[order(df$PC1[matched_idx])]
ordered_df <- df[ordered_idx, ]
heat_mat <- t(as.matrix(Xlog[ordered_idx, top_metabolites, drop = FALSE]))
rownames(heat_mat) <- top_metabolites
colnames(heat_mat) <- ordered_df$study_id
heat_mat <- t(scale(t(heat_mat)))

heat_pal <- colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(100)
heat_zlim <- c(-2.8, 2.8)
ctp_bar <- ctp_cols[as.character(ordered_df$ctpclass_label)]
inpt_bar <- inpt_cols[as.character(ifelse(ordered_df$inpt == 1, "Inpatient", "Outpatient"))]
cudef_bar <- cudef_cols[as.character(ordered_df[["CuDef Status"]])]

heat_out <- if (include_glucose_mannose) {
  file.path(out_dir, "PI_Figure4_top_PC1_metabolite_heatmap_all_metabolites.png")
} else {
  file.path(out_dir, "PI_Figure4_top_PC1_metabolite_heatmap.png")
}
png(heat_out, width = 1700, height = 1100, res = 150)
layout(matrix(c(1, 2, 3, 4, 5, 6), ncol = 1), heights = c(0.32, 0.32, 0.32, 4.7, 0.55, 0.95))
annotation_bar(ctp_bar, "CTP")
annotation_bar(inpt_bar, "Inpt")
annotation_bar(cudef_bar, "CuDef")
par(mar = c(6.2, 6, 4, 2))
image(
  x = seq_len(ncol(heat_mat)),
  y = seq_len(nrow(heat_mat)),
  z = t(heat_mat[nrow(heat_mat):1, ]),
  col = heat_pal,
  zlim = heat_zlim,
  axes = FALSE,
  xlab = "",
  ylab = "",
  main = sprintf("Figure 4. Heatmap of Top PC1-Driving Metabolites\nSamples Ordered by PC1 (%s PCA)", analysis_label)
)
axis(1, at = seq_len(ncol(heat_mat)), labels = colnames(heat_mat), las = 2, cex.axis = 0.65)
axis(2, at = seq_len(nrow(heat_mat)), labels = rev(rownames(heat_mat)), las = 2, cex.axis = 0.8)
boundary <- sum(ordered_df$pc1_mode == "left_mode")
abline(v = boundary + 0.5, lty = 2, lwd = 2, col = "#333333")
mtext("Study ID", side = 1, line = 4.9, cex = 0.95)
mtext("Metabolite", side = 2, line = 4.2, cex = 0.95)
draw_heatmap_legend(heat_pal, heat_zlim)
draw_annotation_legend(ctp_cols, inpt_cols, cudef_cols)
dev.off()

# ---- 9. Print the files written to disk ----
cat("Wrote:\n")
cat(" - ", pca_out, "\n", sep = "")
cat(" - ", cp_pca_out, "\n", sep = "")
cat(" - ", zn_pca_out, "\n", sep = "")
cat(" - ", fe_pca_out, "\n", sep = "")
cat(" - ", box_out, "\n", sep = "")
cat(" - ", scatter_out, "\n", sep = "")
cat(" - ", heat_out, "\n", sep = "")
