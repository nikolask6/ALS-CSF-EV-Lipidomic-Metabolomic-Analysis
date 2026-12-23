# =============================================================================
#  EV vs SUPERNATANT  —  ALS/Control log2 fold-change concordance scatter plots
#  Lipids (left) and metabolites (right), side by side.
#
#  Each point = one EV row paired with one Sup row of the same name (see Pairing).
#  x = EV log2(ALS/Control), y = Sup log2(ALS/Control).
#  Colour/shape = significance: EV only, Sup only, both, neither.
#  Annotated with n, Pearson r and Spearman rho.

#  Run top-to-bottom in RStudio.  Requires: readxl, ggplot2, ggrepel (optional).
# =============================================================================

## ====================  CONFIG  (edit here)  =================================
base_dir <- "C:/Users/nikol/Documents/Jefferson/Raj Lipidomics Analysis"
ana_dir  <- file.path(base_dir, "Internal Standard Norm Analysis")
out_dir  <- file.path(ana_dir, "EV_vs_Sup_concordance")

# Significance call used for highlighting. Both are columns already in the
# pairwise-stats workbooks; the script draws one figure per entry.
#   q05 = |FC| > 1.5 and BH q < 0.05   (manuscript / volcano definition)
#   p05 = |FC| > 1.5 and raw p < 0.05
sig_defs <- c(q05 = "sig_absFCgt1.5_q05",
              p05 = "sig_absFCgt1.5_p05")
sig_text <- c(q05 = "|FC| > 1.5 and q < 0.05",
              p05 = "|FC| > 1.5 and p < 0.05")

label_cats  <- c("Both")   # which categories get text labels (add "EV only", "Sup only" if wanted)
label_max   <- 25          # cap on labels per panel (largest |log2FC| first)
label_width <- 28          # truncate long metabolite names for display

# Category colours (Okabe-Ito, colour-blind safe) + redundant shapes
cat_cols   <- c("Neither"  = "grey78",
                "EV only"  = "#E69F00",
                "Sup only" = "#56B4E9",
                "Both"     = "#1A1A1A")
cat_shapes <- c("Neither" = 16, "EV only" = 17, "Sup only" = 15, "Both" = 16)
cat_sizes  <- c("Neither" = 1.6, "EV only" = 2.2, "Sup only" = 2.2, "Both" = 2.6)
## ===========================================================================

suppressWarnings(suppressMessages({ library(readxl); library(ggplot2) }))
use_repel <- requireNamespace("ggrepel", quietly = TRUE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

theme_pub <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey30"),
        strip.background = element_rect(fill = "grey95"),
        strip.text    = element_text(face = "bold", size = 12),
        aspect.ratio  = 1,
        legend.position = "bottom")

## ---- 1. Read + verify the Tier-1 workbooks ---------------------------------
read_pw <- function(sub, file, id_col) {
  f <- file.path(ana_dir, sub, file)
  if (!file.exists(f)) stop("Missing workbook: ", f)
  meth <- as.data.frame(read_excel(f, sheet = "Methods"))
  inp  <- meth$Detail[meth$Step == "Input"]
  if (!grepl("Tier 1", inp) || grepl("_PC", inp))
    stop("Not a Tier-1 internal-standard workbook: ", f, "\n  Input = ", inp)
  d <- as.data.frame(read_excel(f, sheet = "Pairwise_ALS_vs_Control"))
  d$feature <- d[[id_col]]
  message(sprintf("  %-38s %3d features | %s", file, nrow(d), inp))
  d
}
message("Reading pairwise-stats workbooks:")
EVl  <- read_pw("EV_lipidomics_out",    "EV_lipidomics_pairwise_stats.xlsx",    "LipidMolec")
Supl <- read_pw("Sup_lipidomics_out",   "Sup_lipidomics_pairwise_stats.xlsx",   "LipidMolec")
EVm  <- read_pw("EV_metabolomics_out",  "EV_metabolomics_pairwise_stats.xlsx",  "Name")
Supm <- read_pw("Sup_metabolomics_out", "Sup_metabolomics_pairwise_stats.xlsx", "Name")

## ---- 2. Pair EV and Sup by feature name -------------------------------------
pair_fractions <- function(ev, sup, panel) {
  m <- merge(ev, sup, by = "feature", suffixes = c(".ev", ".sup"))   # exact-name inner join
  rep_n <- table(m$feature); rep_n <- rep_n[rep_n > 1]
  message(sprintf("  %s: %d points from %d names", panel, nrow(m), length(unique(m$feature))))
  if (length(rep_n))
    message(sprintf("    %d names give >1 point (isomers paired as written): %s", length(rep_n),
                    paste(sprintf("%s x%d", names(rep_n), rep_n), collapse = "; ")))
  m$panel   <- panel
  m$ev_lfc  <- m$log2_ratio_ALS_Ctrl.ev
  m$sup_lfc <- m$log2_ratio_ALS_Ctrl.sup
  m
}
message("Pairing:")
pairs <- list(Lipids      = pair_fractions(EVl, Supl, "Lipids"),
              Metabolites = pair_fractions(EVm, Supm, "Metabolites"))

## ---- 3. Concordance statistics ---------------------------------------------
lins_ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  2 * mean((x - mx) * (y - my)) / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
}
fmt_p <- function(p) if (p < 1e-15) "< 1e-15" else if (p < 0.001) sprintf("= %.1e", p) else sprintf("= %.3f", p)
panel_stats <- do.call(rbind, lapply(pairs, function(d) {
  pr <- cor.test(d$ev_lfc, d$sup_lfc, method = "pearson")
  sr <- suppressWarnings(cor.test(d$ev_lfc, d$sup_lfc, method = "spearman"))
  data.frame(panel = d$panel[1], n = nrow(d),
             r = unname(pr$estimate), r_p = pr$p.value,
             rho = unname(sr$estimate), rho_p = sr$p.value,
             ccc = lins_ccc(d$ev_lfc, d$sup_lfc))
}))
panel_stats$label <- with(panel_stats, sprintf(
  "n = %d\nPearson r = %.2f (p %s)\nSpearman \u03c1 = %.2f (p %s)",
  n, r, sapply(r_p, fmt_p), rho, sapply(rho_p, fmt_p)))
print(panel_stats[, c("panel", "n", "r", "r_p", "rho", "rho_p", "ccc")], digits = 3)

## ---- 4. One figure per significance definition -----------------------------
for (k in names(sig_defs)) {
  sc <- sig_defs[[k]]
  df <- do.call(rbind, lapply(pairs, function(d) {
    e <- as.logical(d[[paste0(sc, ".ev")]]); s <- as.logical(d[[paste0(sc, ".sup")]])
    d$category <- ifelse(e & s, "Both", ifelse(e, "EV only", ifelse(s, "Sup only", "Neither")))
    d[, c("panel", "feature", "ev_lfc", "sup_lfc", "category")]
  }))
  df$category <- factor(df$category, levels = names(cat_cols))
  df <- df[order(df$category), ]                       # draw significant points on top

  # Legend keys carry the per-category counts for each panel
  cnt <- table(df$panel, df$category)
  message(sprintf("\n[%s] category counts:", k)); print(cnt)
  key_lab <- setNames(names(cat_cols), names(cat_cols))   # plain category names (counts are printed to the console)

  # Labels: chosen categories, largest |log2FC| first, capped per panel
  df$lab <- ""
  for (pn in unique(df$panel)) {
    idx <- which(df$panel == pn & df$category %in% label_cats)
    idx <- idx[order(-pmax(abs(df$ev_lfc[idx]), abs(df$sup_lfc[idx])))][seq_len(min(label_max, length(idx)))]
    nm  <- sub("\\.[0-9]+$", "", df$feature[idx])       # drop make.unique() suffix for display
    df$lab[idx] <- ifelse(nchar(nm) > label_width, paste0(substr(nm, 1, label_width - 1), "\u2026"), nm)
  }

  # Symmetric, equal x/y limits within each panel (so y = x is the true diagonal)
  lim <- do.call(rbind, lapply(split(df, df$panel), function(d) {
    m <- max(abs(c(d$ev_lfc, d$sup_lfc))) * 1.08
    data.frame(panel = d$panel[1], x = c(-m, m), y = c(-m, m))
  }))
  ann <- merge(panel_stats[, c("panel", "label")],
               aggregate(x ~ panel, lim, max), by = "panel")   # x = +m; drawn at top-left (-m, +m)

  p <- ggplot(df, aes(ev_lfc, sup_lfc)) +
    geom_blank(data = lim, aes(x, y)) +
    geom_hline(yintercept = 0, colour = "grey85") +
    geom_vline(xintercept = 0, colour = "grey85") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = "grey30", linewidth = 0.6) +
    geom_point(aes(colour = category, shape = category, size = category), alpha = 0.9) +
    geom_label(data = ann, aes(x = -x, y = x, label = label), inherit.aes = FALSE,
               hjust = 0, vjust = 1, size = 3, label.size = 0, fill = alpha("white", 0.85),
               lineheight = 1.05) +
    facet_wrap(~ panel, scales = "free") +
    scale_colour_manual(values = cat_cols, labels = key_lab, name = "Significant in:", drop = FALSE) +
    scale_shape_manual (values = cat_shapes, labels = key_lab, name = "Significant in:", drop = FALSE) +
    scale_size_manual  (values = cat_sizes,  labels = key_lab, name = "Significant in:", drop = FALSE) +
    guides(colour = guide_legend(nrow = 1)) +
    labs(subtitle = sprintf("Features measured in both fractions; significance = %s. Dashed: y = x; solid: least-squares fit.",
                            sig_text[[k]]),
         x = expression("EV  " * log[2] * " ratio (ALS / Control)"),
         y = expression("Supernatant  " * log[2] * " ratio (ALS / Control)")) +
    theme_pub

  p <- p + if (use_repel)
    ggrepel::geom_text_repel(aes(label = lab), size = 2.5, max.overlaps = Inf, seed = 1,
                             box.padding = 0.4, point.padding = 0.25, min.segment.length = 0,
                             segment.colour = "grey60", segment.size = 0.3, max.time = 3,
                             show.legend = FALSE) else
    geom_text(aes(label = lab), size = 2.4, vjust = -0.8, check_overlap = TRUE, show.legend = FALSE)

  stem <- file.path(out_dir, sprintf("EV_vs_Sup_log2FC_scatter_%s", k))
  ggsave(paste0(stem, ".png"), p, width = 12, height = 7.2, dpi = 600, bg = "white")
  ggsave(paste0(stem, ".pdf"), p, width = 12, height = 7.2, device = cairo_pdf)
  message("Saved: ", stem, ".png / .pdf")
}
