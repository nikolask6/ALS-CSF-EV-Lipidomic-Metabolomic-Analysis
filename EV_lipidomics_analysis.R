# =============================================================================
#  EV LIPIDOMICS  —  ALS vs Control
#  PCA  +  volcano  +  top up/down boxplots  +  pairwise stats (Excel)  +  heatmap
#
#  Publication-ready pipeline (ALS vs Control).
#    - group colours: ALS = pink, Control = blue (harmonised across figures)
#    - sample IDs recoded for display
#    - figure titles cleaned for publication
#
#  Requires: readxl, ggplot2, pheatmap, openxlsx, ggrepel.
# =============================================================================

## ====================  CONFIG  (edit here)  =================================
# base_dir = the folder that holds the four source workbooks. Outputs are written
# to  base_dir/Internal Standard Norm Analysis/<out_subdir>.  Edit base_dir to match your
# machine; nothing else below needs changing to run.
base_dir   <- "C:/Users/nikol/Documents/Jefferson/Raj Lipidomics Analysis"
xlsx_path  <- file.path(base_dir, "1 EV lipidomics.xlsx")
out_dir    <- file.path(base_dir, "Internal Standard Norm Analysis", "EV_lipidomics_out")
out_prefix <- "EV_lipidomics"                 # stem for output filenames
box_subdir <- "boxplots_individual_EVlipidomics"                    # individual-boxplot sub-folder

dataset_title <- "EV Lipidomics"                  # clean title used on every figure
feature_noun  <- "lipids"                   # "lipids" or "metabolites"
sheet_name <- "Lipid Species Analysis"
area_prefix <- "Splash Norm. Area: "                     # data-matrix column-header prefix
bg_col      <- "Background (FC<2)"                       # TRUE = background -> dropped
feature_col <- "LipidMolec"                  # feature identifier column
class_col   <- "Class"                 # secondary annotation column
input_desc  <- "Splash Norm. Area (internal-standard / SPLASH-normalised, Tier 1), 'Lipid Species Analysis' sheet"

drop_samples <- c("EV8", "EV10")                      

# Subject -> group (define ALL subjects; dropped ones are simply excluded).
group_map <- c(
  EV1="ALS", EV2="ALS", EV3="ALS", EV4="ALS", EV5="ALS",
  EV6="ALS", EV7="ALS", EV8="ALS", EV9="ALS",
  EV10="Control", EV11="Control", EV12="Control", EV13="Control",
  EV14="Control", EV15="Control", EV16="Control", EV17="Control", EV18="Control"
)
group_levels <- c("ALS", "Control")           # ratio sign = ALS minus Control

# --- Figure colours: ALS = pink, Control = blue -----------------------------
grp_colours  <- c(ALS = "#D81B60", Control = "#2C6FBB")

# --- Display-ID recode: subjects removed cohort-wide (renumber the rest) -----
id_prefix   <- "EV"
removed_ids <- c(8, 10)

fc_thresh <- 1.5                              # |fold change| cut-off
p_thresh  <- 0.05                             # p-value cut-off
n_label   <- 15                               # top hits labelled per direction (volcano)
n_box     <- 10                               # top features per direction (boxplots)
heatmap_col_mode <- "group"                   # "group" = ALS/Control blocks; "cluster" = tree

# --- Validation against the Core Original analysis ---------------------
RUN_VERIFICATION <- TRUE
validation_drop  <- character(0)
pca_target_text  <- "n/a (Tier-1 internal-standard normalisation)"
stored_stat_cols <- c(
  p  = "p-value: ALS_Ctrl",
  q  = "q-value: ALS_Ctrl",
  lr = "Log2 ratio: ALS_Ctrl",
  fc = "FC: ALS_Ctrl")
## ===========================================================================

## ===========================================================================
##  Shared pipeline body (identical across all four scripts).
##  Only the CONFIG block above changes between datasets.
## ===========================================================================

suppressWarnings(suppressMessages({
  library(readxl); library(ggplot2); library(pheatmap); library(openxlsx)
}))
use_repel <- requireNamespace("ggrepel", quietly = TRUE)   # non-overlapping labels
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---- Publication theme (shared by every ggplot below) ----------------------
theme_pub <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey30"))

## ---- Sample-ID recode (display only) ---------------------------------------
recode_id <- function(ids) {
  n <- suppressWarnings(as.integer(sub(id_prefix, "", ids)))
  paste0(id_prefix, n - vapply(n, function(x) sum(removed_ids < x), integer(1)))
}

## ---- HELPER: pairwise ALS-vs-Control stats (analysis AND validation) -------
pairwise_stats <- function(logmat, als_id, ctl_id) {
  A <- logmat[, als_id, drop = FALSE]; C <- logmat[, ctl_id, drop = FALSE]
  tt        <- lapply(seq_len(nrow(logmat)), function(i) t.test(A[i, ], C[i, ], var.equal = TRUE))
  pval      <- vapply(tt, function(x) x$p.value,           numeric(1))
  tstat     <- vapply(tt, function(x) unname(x$statistic), numeric(1))
  log2ratio <- rowMeans(A) - rowMeans(C)
  fc        <- ifelse(log2ratio >= 0, 2^log2ratio, -2^(-log2ratio))   # signed fold change
  data.frame(p_value = pval, q_value = p.adjust(pval, method = "BH"),
             t_statistic = tstat,
             log2_ratio_ALS_Ctrl = log2ratio, FC_ALS_Ctrl = fc,
             sd_ALS = apply(A, 1, sd), sd_Control = apply(C, 1, sd),
             check.names = FALSE)
}

## ---- 1. READ ---------------------------------------------------------------
raw <- as.data.frame(
  read_excel(xlsx_path, sheet = sheet_name, .name_repair = "minimal"),
  check.names = FALSE
)
raw <- raw[!is.na(raw[[feature_col]]), ]             # keep real feature rows

## ---- 2. BUILD MATRIX  (features x samples) ---------------------------------
keep_samples <- setdiff(names(group_map), drop_samples)
area_cols    <- paste0(area_prefix, keep_samples)
stopifnot(all(area_cols %in% names(raw)))

mat <- sapply(raw[area_cols], as.numeric)
colnames(mat) <- keep_samples
rownames(mat) <- raw[[feature_col]]

bg          <- as.logical(raw[[bg_col]])
keep_feat   <- !is.na(bg) & !bg                      # above-background features
mat         <- mat[keep_feat, , drop = FALSE]
rownames(mat) <- make.unique(rownames(mat))   # disambiguate duplicate feature names (isomers) so stats, selection, and boxplots all reference the same row
if (anyNA(mat)) stop(sprintf("%d missing values in the data matrix - imputation needed before log2.", sum(is.na(mat))))
feat_class  <- raw[[class_col]][keep_feat]
grp         <- factor(group_map[colnames(mat)], levels = group_levels)

cat(sprintf("Matrix: %d %s x %d samples  (dropped: %s; %d background removed)\n",
            nrow(mat), feature_noun, ncol(mat), paste(drop_samples, collapse = "+"), sum(!keep_feat)))
cat(sprintf("Groups: %d ALS, %d Control\n", sum(grp == "ALS"), sum(grp == "Control")))

## ---- 3. TRANSFORM ----------------------------------------------------------
logm <- log2(mat)                                    # log2
z    <- t(scale(t(logm)))                            # per-feature (row) z-score
dimnames(z) <- dimnames(logm)

## ---- 4. PCA  (samples = observations) --------------------------------------
pca <- prcomp(t(z), center = TRUE, scale. = FALSE)
ve  <- 100 * pca$sdev^2 / sum(pca$sdev^2)
cat(sprintf("PCA variance: PC1 %.1f%%  PC2 %.1f%%  PC3 %.1f%%\n", ve[1], ve[2], ve[3]))

pca_df <- data.frame(Sample = rownames(pca$x), Group = grp,
                     PC1 = pca$x[, 1], PC2 = pca$x[, 2], PC3 = pca$x[, 3])
pca_df$Label <- recode_id(pca_df$Sample)             # display IDs (recoded)

p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = Group, label = Label)) +
  geom_hline(yintercept = 0, colour = "grey88") +
  geom_vline(xintercept = 0, colour = "grey88") +
  geom_point(size = 3) +
  scale_colour_manual(values = grp_colours) +
  labs(#title = paste0(dataset_title, " \u2014 Principal Component Analysis"),
       #subtitle = sprintf("ALS vs Control  \u00b7  %d %s", nrow(mat), feature_noun),
       x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
       colour = "Group") +
  theme_pub
p_pca <- p_pca + if (use_repel)
  ggrepel::geom_text_repel(size = 3, show.legend = FALSE, seed = 1) else
  geom_text(vjust = -0.9, size = 3, show.legend = FALSE)
ggsave(file.path(out_dir, sprintf("PCA_%s.png", out_prefix)), p_pca, width = 8, height = 5.5, dpi = 200)

## ---- 5. PAIRWISE STATS:  ALS vs Control ------------------------------------
als_id <- names(which(group_map[keep_samples] == "ALS"))
ctl_id <- names(which(group_map[keep_samples] == "Control"))
ps        <- pairwise_stats(logm, als_id, ctl_id)

direction <- ifelse(abs(ps$FC_ALS_Ctrl) <= fc_thresh | ps$p_value >= p_thresh, "n.s.",
                    ifelse(ps$FC_ALS_Ctrl > 0, "Up in ALS", "Down in ALS"))

stats_df <- data.frame(
  feature = rownames(mat), class = feat_class,
  p_value = ps$p_value, q_value = ps$q_value, t_statistic = ps$t_statistic,
  log2_ratio_ALS_Ctrl = ps$log2_ratio_ALS_Ctrl, FC_ALS_Ctrl = ps$FC_ALS_Ctrl,
  sd_ALS = ps$sd_ALS, sd_Control = ps$sd_Control,
  direction = direction,
  sig_absFCgt1.5_p05 = (abs(ps$FC_ALS_Ctrl) > fc_thresh) & (ps$p_value < p_thresh),
  sig_absFCgt1.5_q05 = (abs(ps$FC_ALS_Ctrl) > fc_thresh) & (ps$q_value < p_thresh),
  check.names = FALSE
)
names(stats_df)[1:2] <- c(feature_col, class_col)    # keep dataset-native column names
stats_df <- stats_df[order(stats_df$p_value), ]
cat(sprintf("Stats: %d %s; %d sig (|FC|>%.1f & p<%.2f); %d sig (& q<%.2f)\n",
            nrow(stats_df), feature_noun, sum(stats_df$sig_absFCgt1.5_p05), fc_thresh, p_thresh,
            sum(stats_df$sig_absFCgt1.5_q05), p_thresh))

## ---- 6. VOLCANO  (log2 ratio vs -log10 p; significance by FDR q-value) ------
##  Significance / colouring uses  |FC| > fc_thresh  AND  adjusted p (q) < p_thresh.
##  The y-axis stays -log10(raw p); the horizontal dashed line is drawn at the
##  raw-p value that corresponds to the q < p_thresh boundary, so points above it
##  (and beyond the fold-change lines) are exactly the q-significant hits.
stats_df$neglog10p <- -log10(stats_df$p_value)

volc_dir <- ifelse(abs(stats_df$FC_ALS_Ctrl) <= fc_thresh | stats_df$q_value >= p_thresh, "n.s.",
                   ifelse(stats_df$FC_ALS_Ctrl > 0, "Up in ALS", "Down in ALS"))
stats_df$volc_dir <- factor(volc_dir, levels = c("Up in ALS", "Down in ALS", "n.s."))

# raw-p level at the q < p_thresh cut (BH q is monotonic in p) -> reference line
q_sig  <- stats_df$q_value < p_thresh
p_at_q <- if (any(q_sig)) max(stats_df$p_value[q_sig]) else NA_real_
hl_q   <- if (!is.na(p_at_q)) geom_hline(yintercept = -log10(p_at_q), linetype = 2, colour = "grey60") else NULL

# Label the top n_label per direction (ordered by p). Every other feature gets an
# empty label, but is still passed to ggrepel so the drawn labels are pushed away
# from ALL data points (not just the labelled ones) - fixes label/point overlap.
stats_df$flabel <- ""
up_i   <- which(stats_df$volc_dir == "Up in ALS")[seq_len(min(n_label, sum(stats_df$volc_dir == "Up in ALS")))]
down_i <- which(stats_df$volc_dir == "Down in ALS")[seq_len(min(n_label, sum(stats_df$volc_dir == "Down in ALS")))]
stats_df$flabel[c(up_i, down_i)] <- stats_df[[feature_col]][c(up_i, down_i)]

vcol <- c("Up in ALS"   = grp_colours[["ALS"]],
          "Down in ALS" = grp_colours[["Control"]], "n.s." = "grey75")

p_volc <- ggplot(stats_df, aes(log2_ratio_ALS_Ctrl, neglog10p, colour = volc_dir)) +
  geom_vline(xintercept = c(-1, 1) * log2(fc_thresh), linetype = 2, colour = "grey60") +
  hl_q +
  geom_point(alpha = 0.85, size = 1.9) +
  scale_colour_manual(values = vcol, name = NULL) +
  labs(#title = paste0(dataset_title, " \u2014 ALS vs Control"),
       subtitle = sprintf("Dashed lines: |fold change| > %.1f and adjusted p (q) < %.2f", fc_thresh, p_thresh),
       x = expression(log[2]~"ratio (ALS / Control)"), y = expression(-log[10]~italic(p))) +
  theme_pub
p_volc <- p_volc + if (use_repel)
  ggrepel::geom_text_repel(aes(label = flabel), size = 2.7,
                           show.legend = FALSE, max.overlaps = Inf, seed = 1,
                           box.padding = 0.6, point.padding = 0.4, force = 2,
                           min.segment.length = 0, segment.colour = "grey70",
                           max.time = 3, max.iter = 100000) else
  geom_text(aes(label = flabel), size = 2.6, vjust = -0.7,
            show.legend = FALSE, check_overlap = TRUE)
ggsave(file.path(out_dir, sprintf("volcano_%s.png", out_prefix)), p_volc, width = 8, height = 6.5, dpi = 200)

## ---- 6b. BOXPLOTS:  top n_box up + top n_box down, in ONE panel ------------
feat_key <- names(stats_df)[1]
top_up   <- head(stats_df[[feat_key]][stats_df$direction == "Up in ALS"],   n_box)
top_down <- head(stats_df[[feat_key]][stats_df$direction == "Down in ALS"], n_box)
sel      <- c(top_up, top_down)                       # up first, then down
if (length(sel) > 0) {
  grp_vec <- factor(group_map[colnames(z)], levels = group_levels)
  ridx    <- match(sel, rownames(z))
  box_df  <- do.call(rbind, lapply(seq_along(sel), function(k) data.frame(
    feature = sel[k], group = grp_vec, z = z[ridx[k], ],
    row.names = NULL, check.names = FALSE)))
  box_df$feature <- factor(box_df$feature, levels = sel)   # up on left, down on right

  p_box <- ggplot(box_df, aes(feature, z, fill = group)) +
    geom_hline(yintercept = 0, colour = "grey85") +
    geom_boxplot(outlier.shape = NA, width = 0.7, alpha = 0.6,
                 position = position_dodge(0.8)) +
    geom_point(aes(colour = group), size = 0.9, show.legend = FALSE,
               position = position_dodge(0.8)) +
    geom_vline(xintercept = length(top_up) + 0.5, linetype = 2, colour = "grey40") +
    scale_fill_manual(values = grp_colours) + scale_colour_manual(values = grp_colours) +
    labs(title = sprintf("%s \u2014 Top %d Up / Top %d Down in ALS", dataset_title, n_box, n_box),
         x = NULL, y = "Per-feature z-score (log2 abundance)", fill = NULL) +
    theme_pub +
    theme(legend.position = "top",
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
  ggsave(file.path(out_dir, "boxplots_top_up_down.png"), p_box,
         width = max(7, 0.55 * length(sel) + 2), height = 6, dpi = 200)
}

## ---- 6c. INDIVIDUAL BOXPLOTS: one file per molecule ------------------------
box_dir <- file.path(out_dir, box_subdir)
dir.create(box_dir, showWarnings = FALSE, recursive = TRUE)
sel_ind  <- sel
sel_dir  <- c(rep("up", length(top_up)), rep("down", length(top_down)))
grp_vec  <- factor(group_map[colnames(logm)], levels = group_levels)
safe <- function(x) substr(gsub("_+", "_", gsub("[^A-Za-z0-9._-]", "_", x)), 1, 60)

for (k in seq_along(sel_ind)) {
  f  <- sel_ind[k]
  ri <- match(f, rownames(logm)); if (is.na(ri)) next
  st <- stats_df[match(f, stats_df[[feat_key]]), ]
  d  <- data.frame(group = grp_vec, value = as.numeric(logm[ri, ]), row.names = NULL)

  p_ind <- ggplot(d, aes(group, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.5) +
    geom_jitter(aes(colour = group), width = 0.12, size = 2, show.legend = FALSE) +
    scale_fill_manual(values = grp_colours) + scale_colour_manual(values = grp_colours) +
    labs(title = f,
         subtitle = sprintf("FC %.2f   p = %.3g   q = %.3g",
                            st$FC_ALS_Ctrl, st$p_value, st$q_value),
         x = NULL, y = "log2 normalised abundance") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none", panel.grid.minor = element_blank(),
          plot.title    = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 7.5, colour = "grey30"))
  ggsave(file.path(box_dir, sprintf("%02d_%s_%s.png", k, sel_dir[k], safe(f))),
         p_ind, width = 3.6, height = 4.2, dpi = 200)
}
cat(sprintf("Individual boxplots: %d files in %s\n", length(sel_ind), box_dir))

## ---- 7. HEATMAP  (z-scored; green-black-red) -------------------------------
lim <- 3; zc <- pmin(pmax(z, -lim), lim)
ann_col <- data.frame(Group = grp); rownames(ann_col) <- colnames(z)
pal <- colorRampPalette(c("green", "black", "red"))(100)
brk <- seq(-lim, lim, length.out = 101)
order_within <- function(idx) {
  if (length(idx) < 3) return(idx)
  idx[hclust(dist(t(z[, idx, drop = FALSE])), method = "average")$order]
}
hm <- list(color = pal, breaks = brk,
           clustering_distance_rows = "euclidean", clustering_method = "average",
           show_rownames = FALSE, fontsize_col = 9, border_color = NA,
           main = NA,                              # no title (removed for publication)
           filename = file.path(out_dir, sprintf("heatmap_%s.png", out_prefix)),
           width = 6, height = 8.5)
if (heatmap_col_mode == "group") {
  ord      <- c(order_within(which(grp == "Control")), order_within(which(grp == "ALS")))
  mat_disp <- zc[, ord, drop = FALSE]
  ann_disp <- ann_col[ord, , drop = FALSE]
  hm$cluster_cols <- FALSE; hm$gaps_col <- sum(grp == "Control")
} else {
  mat_disp <- zc; ann_disp <- ann_col
  hm$cluster_cols <- TRUE; hm$clustering_distance_cols <- "euclidean"
}
disp_labels          <- recode_id(colnames(mat_disp))   # recoded display IDs
colnames(mat_disp)   <- disp_labels
rownames(ann_disp)   <- disp_labels
hm$annotation_col    <- ann_disp
hm$annotation_colors <- list(Group = grp_colours)
hm <- c(list(mat_disp), hm)
do.call(pheatmap, hm)

## ---- 8. WRITE EXCEL  (stats + PCA scores + loadings + methods) -------------
load_df <- data.frame(feature = rownames(pca$rotation), class = feat_class,
                      PC1_loading = pca$rotation[, 1], PC2_loading = pca$rotation[, 2],
                      check.names = FALSE)
names(load_df)[1:2] <- c(feature_col, class_col)
load_df <- load_df[order(-abs(load_df$PC1_loading)), ]

pca_out <- data.frame(Sample = pca_df$Label, Sample_original = pca_df$Sample,
                      Group = pca_df$Group, PC1 = pca_df$PC1, PC2 = pca_df$PC2, PC3 = pca_df$PC3,
                      check.names = FALSE)

methods <- data.frame(Step = c(
  "Input", "Background filter", "Samples removed", "Transform 1", "Transform 2",
  "PCA", "t-test", "FDR", "log2 ratio", "Fold change", "Significance"),
  Detail = c(
  input_desc,
  sprintf("Features with '%s' = TRUE removed (%d -> %d)", bg_col, length(keep_feat), nrow(mat)),
  paste(drop_samples, collapse = ", "),
  "log2", "per-feature (row) z-score / auto-scaling",
  "prcomp on samples (PC1/PC2 reported)",
  "Student's two-sample t-test on log2 values (var.equal = TRUE)",
  sprintf("Benjamini-Hochberg q-value over the %d %s", nrow(mat), feature_noun),
  "mean(log2 ALS) - mean(log2 Control)",
  "signed: 2^ratio if up, -2^(-ratio) if down",
  sprintf("|FC| > %.1f and p < %.2f (and q-variant)", fc_thresh, p_thresh)),
  check.names = FALSE)

wb <- createWorkbook()
addWorksheet(wb, "Pairwise_ALS_vs_Control"); writeData(wb, 1, stats_df)
addWorksheet(wb, "PCA_scores");             writeData(wb, 2, pca_out)
addWorksheet(wb, "PCA_loadings");           writeData(wb, 3, load_df)
addWorksheet(wb, "Methods");                writeData(wb, 4, methods)
freezePane(wb, 1, firstRow = TRUE); setColWidths(wb, 1, 1:ncol(stats_df), "auto")
saveWorkbook(wb, file.path(out_dir, sprintf("%s_pairwise_stats.xlsx", out_prefix)), overwrite = TRUE)

## ---- 9. VALIDATION  (reproduce the analyst's ORIGINAL analysis) ------------
##  Drops only 'validation_drop' so the cohort matches the sample set behind the
##  analyst's stored stat columns / original PCA figure. Small residuals (< ~1%)
##  are expected where stored columns predate the corrected areas.
if (RUN_VERIFICATION) {
  vs    <- setdiff(names(group_map), validation_drop)
  vmat  <- sapply(raw[paste0(area_prefix, vs)], as.numeric)[keep_feat, ]
  colnames(vmat) <- vs
  vlogm <- log2(vmat)
  vz    <- t(scale(t(vlogm)))

  vve <- (function(p) 100 * p$sdev^2 / sum(p$sdev^2))(prcomp(t(vz)))
  cat(sprintf("\n[VALIDATE] PCA (%s removed): PC1 %.1f%%  PC2 %.1f%%   (analyst figure: %s)\n",
              paste(validation_drop, collapse = "+"), vve[1], vve[2], pca_target_text))

  v_als <- names(which(group_map[vs] == "ALS"))
  v_ctl <- names(which(group_map[vs] == "Control"))
  vps   <- pairwise_stats(vlogm, v_als, v_ctl)

  if (all(stored_stat_cols %in% names(raw))) {
    s  <- raw[keep_feat, stored_stat_cols]
    md <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)), na.rm = TRUE)
    cat("[VALIDATE] Pairwise stats vs stored columns (max |difference|):\n")
    cat(sprintf("            p-value    : %.2e\n", md(vps$p_value,             s[[stored_stat_cols["p"]]])))
    cat(sprintf("            q-value    : %.2e\n", md(vps$q_value,             s[[stored_stat_cols["q"]]])))
    cat(sprintf("            log2 ratio : %.2e\n", md(vps$log2_ratio_ALS_Ctrl, s[[stored_stat_cols["lr"]]])))
    cat(sprintf("            |FC|       : %.2e\n", md(abs(vps$FC_ALS_Ctrl), abs(as.numeric(s[[stored_stat_cols["fc"]]])))))
    vcmp <- data.frame(
      feature = rownames(mat), class = feat_class,
      p_recomputed = vps$p_value,             p_stored = as.numeric(s[[stored_stat_cols["p"]]]),
      q_recomputed = vps$q_value,             q_stored = as.numeric(s[[stored_stat_cols["q"]]]),
      log2ratio_recomputed = vps$log2_ratio_ALS_Ctrl, log2ratio_stored = as.numeric(s[[stored_stat_cols["lr"]]]),
      FC_recomputed = vps$FC_ALS_Ctrl,        FC_stored = as.numeric(s[[stored_stat_cols["fc"]]]),
      check.names = FALSE)
    names(vcmp)[1:2] <- c(feature_col, class_col)
    vcmp <- vcmp[order(vcmp$p_recomputed), ]
    write.csv(vcmp, file.path(out_dir, "VALIDATION_pairwise_vs_stored.csv"), row.names = FALSE)
    cat("[VALIDATE] Wrote side-by-side comparison: VALIDATION_pairwise_vs_stored.csv\n")
  } else {
    cat("[VALIDATE] Stored stat columns not found - skipping stats validation.\n")
  }
}

cat("\nDone. Outputs in: ", normalizePath(out_dir), "\n", sep = "")


## ---- 10. LIPID-CLASS DIRECTION PLOT (lipidomics add-on) --------------------
##  Summarises each lipid CLASS as a whole from the pairwise-stats sheet: the
##  distribution of per-lipid effects, one box per class, ordered by median and
##  coloured by direction (pink = higher in ALS, blue = higher in control).
##  Each individual lipid is drawn as a SQUARE if it is significant, else a CIRCLE.
class_metric <- "log2fc"   # "log2fc" (interpretable) or "tstat" (variance-weighted)
sig_rule     <- "q"        # point shape significance: "q" (|FC|>1.5 & q<0.05, matches
                           #   the volcano) or "p" (|FC|>1.5 & p<0.05)

ps_xlsx <- file.path(out_dir, sprintf("%s_pairwise_stats.xlsx", out_prefix))
cs <- openxlsx::read.xlsx(ps_xlsx, sheet = "Pairwise_ALS_vs_Control")

metric_col <- if (class_metric == "tstat") "t_statistic" else "log2_ratio_ALS_Ctrl"
x_lab      <- if (class_metric == "tstat") "t-statistic (ALS vs Control)" else
                                            expression(log[2]~"fold change (ALS / Control)")

cs$value <- cs[[metric_col]]
cs <- cs[is.finite(cs$value), ]

# per-lipid significance -> point shape (square = significant, circle = not)
sig_col   <- if (sig_rule == "q") "sig_absFCgt1.5_q05" else "sig_absFCgt1.5_p05"
sig_label <- if (sig_rule == "q") sprintf("Significant (|FC| > %.1f, q < %.2f)", fc_thresh, p_thresh) else
                                  sprintf("Significant (|FC| > %.1f, p < %.2f)", fc_thresh, p_thresh)
cs$is_sig  <- as.logical(cs[[sig_col]])
cs$sig_lab <- factor(ifelse(cs$is_sig, sig_label, "Not significant"),
                     levels = c(sig_label, "Not significant"))

# per-class summary: n, number significant, mean/median, direction
cls_v <- split(cs$value, cs$Class); cls_s <- split(cs$is_sig, cs$Class)
summ <- data.frame(
  Class  = names(cls_v),
  n      = vapply(cls_v, length, integer(1)),
  n_sig  = vapply(cls_s, sum, integer(1)),
  mean   = vapply(cls_v, mean,   numeric(1)),
  median = vapply(cls_v, median, numeric(1)),
  row.names = NULL)
summ$direction <- ifelse(summ$median >= 0, "Up in ALS", "Down in ALS")
summ <- summ[order(summ$median), ]

lev <- summ$Class
cs$Class   <- factor(cs$Class,   levels = lev)
summ$Class <- factor(summ$Class, levels = lev)
lab_map <- setNames(sprintf("%s (%d)", as.character(summ$Class), summ$n), as.character(summ$Class))
cs$direction <- factor(summ$direction[match(cs$Class, summ$Class)],
                       levels = c("Up in ALS", "Down in ALS"))
cls_cols <- c("Up in ALS" = grp_colours[["ALS"]], "Down in ALS" = grp_colours[["Control"]])

p_cls <- ggplot(cs, aes(value, Class)) +
  geom_vline(xintercept = 0, colour = "grey55", linetype = 2) +
  geom_boxplot(aes(fill = direction), outlier.shape = NA, width = 0.62,
               alpha = 0.55, colour = "grey30") +
  geom_point(aes(fill = direction, shape = sig_lab),
             position = position_jitter(height = 0.18, seed = 1),
             size = 1.9, stroke = 0.3, colour = "grey25", alpha = 0.9) +
  scale_fill_manual(values = cls_cols, name = NULL) +
  scale_shape_manual(values = c(22, 21), drop = FALSE, name = NULL) +   # 22 = square, 21 = circle
  scale_y_discrete(labels = lab_map) +
  labs(x = x_lab, y = NULL) +
  guides(fill  = "none",                       # no title / subtitle / direction legend
         shape = guide_legend(order = 1, override.aes = list(fill = "grey40", size = 2.4))) +
  theme_pub + theme(legend.position = "top", legend.margin = margin(1, 1, 1, 1))
ggsave(file.path(out_dir, sprintf("lipid_class_direction_%s.png", out_prefix)),
       p_cls, width = 8, height = 6.6, dpi = 200)
write.csv(summ[order(-summ$median), c("Class","n","n_sig","mean","median","direction")],
          file.path(out_dir, sprintf("lipid_class_summary_%s.csv", out_prefix)), row.names = FALSE)
cat(sprintf("Lipid-class direction plot + summary written to %s\n", out_dir))


## ---- 11. EV PARTICLE COUNT: ALS vs Control (particle count x input volume) --
## Plots each EV sample's particle count x loaded volume
##  ALS vs Control, using the same styling as the per-feature boxplots (section 6c).
##  Same sample cohort as the figures
##  Plotted on a log2 y-axis to match the per-feature panels.
nf <- suppressWarnings(suppressMessages(as.data.frame(
  read_excel(xlsx_path, sheet = "Norm. Factors", col_names = FALSE, .name_repair = "minimal"),
  check.names = FALSE)))
pv_row_i <- which(trimws(as.character(nf[[1]])) == "Particle*Vol")[1]
if (is.na(pv_row_i)) stop("Could not find a 'Particle*Vol' row in the 'Norm. Factors' sheet.")
pv_names <- trimws(as.character(unlist(nf[1, ])))          # header row = sample IDs
pv_all   <- suppressWarnings(as.numeric(unlist(nf[pv_row_i, ])))
names(pv_all) <- pv_names

pc_samples <- setdiff(names(group_map), drop_samples)      # same cohort as the analysis
if (!all(pc_samples %in% names(pv_all)))
  stop("Particle*Vol missing for: ", paste(setdiff(pc_samples, names(pv_all)), collapse = ", "))
pv <- as.numeric(pv_all[pc_samples])
if (anyNA(pv)) stop("Non-numeric / missing Particle*Vol for: ",
                    paste(pc_samples[is.na(pv)], collapse = ", "))

pc_df <- data.frame(Sample = pc_samples,
                    group  = factor(group_map[pc_samples], levels = group_levels),
                    pv     = pv,
                    value  = log2(pv), row.names = NULL)

# Student's two-sample t-test on log2 (matches the pipeline's var.equal = TRUE);
# signed fold change ALS / Control (same convention as the feature stats).
pcA <- pc_df$value[pc_df$group == "ALS"]; pcC <- pc_df$value[pc_df$group == "Control"]
pc_tt <- t.test(pcA, pcC, var.equal = TRUE)
pc_lr <- mean(pcA) - mean(pcC)
pc_fc <- if (pc_lr >= 0) 2^pc_lr else -2^(-pc_lr)

p_pc <- ggplot(pc_df, aes(group, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.5) +
  geom_jitter(aes(colour = group), width = 0.12, size = 2, show.legend = FALSE) +
  scale_fill_manual(values = grp_colours) + scale_colour_manual(values = grp_colours) +
  labs(title = "EV Particle Count",
       subtitle = sprintf("FC %.2f (ALS / Control)   p = %.3g",
                          pc_fc, pc_tt$p.value),
       x = NULL, y = expression(log[2]~"(particle count "%*%" input volume)")) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", panel.grid.minor = element_blank(),
        plot.title    = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 7.5, colour = "grey30"))
ggsave(file.path(out_dir, "particle_count_ALS_vs_Control.png"), p_pc,
       width = 3.6, height = 4.2, dpi = 200)

write.csv(data.frame(Sample = recode_id(pc_df$Sample), Sample_original = pc_df$Sample,
                     Group = pc_df$group, ParticleTimesVolume = pc_df$pv,
                     log2_ParticleTimesVolume = pc_df$value, check.names = FALSE),
          file.path(out_dir, "particle_count_ALS_vs_Control.csv"), row.names = FALSE)
cat(sprintf("Particle-count boxplot: %d ALS vs %d Control; FC %.2f (ALS/Control), p = %.3g\n",
            sum(pc_df$group == "ALS"), sum(pc_df$group == "Control"), pc_fc, pc_tt$p.value))
