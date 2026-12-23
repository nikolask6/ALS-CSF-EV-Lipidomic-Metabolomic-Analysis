#!/usr/bin/env Rscript
# =============================================================================
# lipidr enrichment (LSEA) — CSF EV & supernatant lipidomics, ALS vs Control

# =============================================================================
# METHOD:
#   limma differential abundance (ALS - Control) on log2 Splash_PC areas, then
#   lipid-set enrichment analysis (LSEA = GSEA/fgsea) on lipids ranked by log2FC,
#   over class / total-chain-length / total-unsaturation sets, BH-corrected across
#   all sets together (lipidr's pooled correction).

# Inputs (in LipidR/):  {EV,Sup}_lipidr_data.csv, _lipidr_clin.csv, _lipid_annotation.csv
# Outputs: Internal Standard Norm Analysis/lipidr_out/
#   {tag}_de_results.csv        per-lipid limma DE (all lipids; Class/total_cl/
#                               total_cs are the reproduced parser values)
#   {tag}_lsea_results.csv      LSEA per set (set, NES, pval, padj, size, leadingEdge)
#   {tag}_significant_sets.csv  padj < qcut & size >= min_size, ordered by padj
#   {tag}_unparsed_lipids.csv   names the parser could not read (expected: none)
#   plot_lsea_{tag}_{class,length,unsat}.png
#
# Requires: lipidr (Bioconductor), SummarizedExperiment, fgsea (Bioconductor), ggplot2.
# =============================================================================

## ---- CONFIG ---------------------------------------------------------------
base_dir <- "C:/Users/nikol/Documents/Jefferson/Raj Lipidomics Analysis"
in_dir   <- file.path(base_dir, "Internal Standard Norm Analysis", "LipidR")
out_dir  <- file.path(base_dir, "Internal Standard Norm Analysis", "lipidr_out")
qcut     <- 0.05          # FDR cutoff for significant sets
min_size <- 3             # minimum lipids per set (original setting)
rank_by  <- "logFC"       # LSEA ranking metric (original setting)

## ---- packages -------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("lipidr", "fgsea")) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p)
suppressPackageStartupMessages({
  library(lipidr); library(SummarizedExperiment); library(fgsea); library(ggplot2)
})
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---- style ----------------------------------------------------------------
theme_pub <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "grey30"),
        axis.text.x = element_text(angle = 45, hjust = 1))
grp_cols  <- c(ALS = "#D81B60", Control = "#2C6FBB")                     # lipidomics palette
fill_cols <- c("Up in ALS" = grp_cols[["ALS"]], "Down in ALS" = grp_cols[["Control"]], "n.s." = "grey80")

## ---- lipid-name parser (reproduces the ORIGINAL lipidr parsing exactly) ----
# class: base name before "("; ether chain ('e') -> "-O", plasmalogen ('p') -> "-P".
# total_cl / total_cs: sum of every C:D token (handles d/t/m sphingoid, e/p, +O).
parse_lipid <- function(name) {
  base <- sub("\\(.*$", "", name)
  link <- regmatches(name, gregexpr("[0-9]+:[0-9]+([pe]?)", name))[[1]]
  lett <- sub("^[0-9]+:[0-9]+", "", link)
  toks <- regmatches(name, gregexpr("[0-9]+:[0-9]+", name))[[1]]
  if (!length(toks)) return(list(Class = NA_character_, total_cl = NA_integer_, total_cs = NA_integer_))
  cl <- sum(as.integer(sub(":.*$", "", toks))); cs <- sum(as.integer(sub("^.*:", "", toks)))
  cls <- if ("p" %in% lett) paste0(base, "-P") else if ("e" %in% lett) paste0(base, "-O") else base
  list(Class = cls, total_cl = cl, total_cs = cs)
}

## ---- styled enrichment figure (per-lipid log2FC by set; sig sets by direction)
plot_enrich_box <- function(de, enr, tag, dataset_title) {
  specs <- list(
    class  = list(col = "Class",    prefix = "Class_",    lab = "Lipid class",  order = "alpha"),
    length = list(col = "total_cl", prefix = "total_cl_", lab = "Chain length", order = "numeric"),
    unsat  = list(col = "total_cs", prefix = "total_cs_", lab = "Unsaturation", order = "numeric"))
  for (g in names(specs)) {
    sp <- specs[[g]]
    d  <- data.frame(grp = as.character(de[[sp$col]]), logFC = de$logFC, stringsAsFactors = FALSE)
    d  <- d[!is.na(d$grp) & !is.na(d$logFC), , drop = FALSE]; if (!nrow(d)) next
    ss <- enr[grepl(paste0("^", sp$prefix), enr$set) &
                !is.na(enr$padj) & enr$padj < qcut & enr$size >= min_size, , drop = FALSE]
    ss$grp <- sub(sp$prefix, "", ss$set)
    dirmap <- setNames(ifelse(ss$NES > 0, "Up in ALS", "Down in ALS"), ss$grp)
    dvals  <- ifelse(d$grp %in% names(dirmap), dirmap[d$grp], "n.s.")
    all_lv  <- c("Up in ALS", "Down in ALS", "n.s.")
    present <- all_lv[all_lv %in% dvals]          # keep only directions this panel actually has
    d$dir  <- factor(dvals, levels = present)
    lv <- if (sp$order == "numeric") as.character(sort(unique(as.numeric(d$grp)))) else
          if (sp$order == "alpha")   sort(unique(d$grp), method = "radix") else  # shared A->Z order (EV & Sup line up)
          names(sort(tapply(d$logFC, d$grp, median)))
    d$grp <- factor(d$grp, levels = lv); n_by <- table(d$grp)
    labs_x <- setNames(sprintf("%s (%d)", levels(d$grp), as.integer(n_by[levels(d$grp)])), levels(d$grp))
    p <- ggplot(d, aes(grp, logFC, fill = dir)) +
      geom_hline(yintercept = 0, colour = "grey60", linetype = 2) +
      geom_boxplot(outlier.shape = NA, colour = "grey30", alpha = 0.85, width = 0.7) +
      geom_jitter(width = 0.15, size = 0.6, alpha = 0.5, colour = "grey25") +
      scale_fill_manual(values = fill_cols, limits = present, drop = TRUE, name = NULL) +
      scale_x_discrete(labels = labs_x) +
      labs(title = dataset_title, subtitle = sprintf("%s  \u00b7  LSEA", sp$lab),
           x = NULL, y = expression(log[2]~"fold change (ALS / Control)")) +
      theme_pub
    ggsave(file.path(out_dir, sprintf("plot_lsea_%s_%s.png", tag, g)), p,
           width = max(6, 0.32 * length(lv) + 2), height = 5, dpi = 200)
    cat("  wrote plot_lsea_", tag, "_", g, ".png (", length(lv), " sets; ", nrow(ss), " significant)\n", sep = "")
  }
}

## ---- one function per dataset ---------------------------------------------
run_lipidr <- function(tag, dataset_title) {
  message("\n==== ", tag, " ====")
  df <- read.csv(file.path(in_dir, paste0(tag, "_lipidr_data.csv")), check.names = FALSE)
  d  <- as_lipidomics_experiment(df)
  d  <- add_sample_annotation(d, file.path(in_dir, paste0(tag, "_lipidr_clin.csv")))
  d$Group <- factor(d$Group, levels = c("Control", "ALS"))
  assay(d, "Area") <- log2(assay(d, "Area"))                  # already Splash_PC-normalised

  de <- de_analysis(d, ALS - Control, measure = "Area")       # limma; all lipids tested
  de$Molecule <- as.character(de$Molecule)

  ## reproduce the original set assignments from the names (version-independent)
  pk <- lapply(de$Molecule, parse_lipid)
  de$Class    <- vapply(pk, `[[`, character(1), "Class")
  de$total_cl <- vapply(pk, `[[`, integer(1),   "total_cl")
  de$total_cs <- vapply(pk, `[[`, integer(1),   "total_cs")
  write.csv(de, file.path(out_dir, paste0(tag, "_de_results.csv")), row.names = FALSE)

  unp <- de$Molecule[is.na(de$Class)]                         # expected: none
  write.csv(data.frame(Lipid = unp), file.path(out_dir, paste0(tag, "_unparsed_lipids.csv")), row.names = FALSE)

  ## build class / chain-length / unsaturation sets (ether/plasmalogen INCLUDED)
  keep <- !is.na(de$Class)
  sets <- c(split(de$Molecule[keep], paste0("Class_",    de$Class[keep])),
            split(de$Molecule[keep], paste0("total_cl_", de$total_cl[keep])),
            split(de$Molecule[keep], paste0("total_cs_", de$total_cs[keep])))
  ranks <- tapply(de$logFC, de$Molecule, mean); ranks <- sort(ranks, decreasing = TRUE)

  ## LSEA = fgsea over all sets together (pooled BH), the lipidr lsea approach
  set.seed(1)
  enr <- fgsea(pathways = sets, stats = ranks, minSize = min_size,
               maxSize = length(ranks) - 1, eps = 0)
  enr <- as.data.frame(enr)
  enr$leadingEdge <- vapply(enr$leadingEdge, function(v) paste(v, collapse = "; "), character(1))
  names(enr)[names(enr) == "pathway"] <- "set"
  enr <- enr[order(enr$padj), ]
  write.csv(enr, file.path(out_dir, paste0(tag, "_lsea_results.csv")), row.names = FALSE)
  sig <- enr[!is.na(enr$padj) & enr$padj < qcut & enr$size >= min_size, , drop = FALSE]
  write.csv(sig, file.path(out_dir, paste0(tag, "_significant_sets.csv")), row.names = FALSE)

  plot_enrich_box(de, enr, tag, dataset_title)
  message(tag, ": ", nrow(de), " lipids; ", length(unp), " unparsed; ", nrow(sig), " significant set(s).")
  invisible(list(de = de, enr = enr, sig = sig))
}

## ---- run both fractions ---------------------------------------------------
ev  <- run_lipidr("EV",  "EV Lipidomics")
sup <- run_lipidr("Sup", "Supernatant Lipidomics")
message("\nDone. Outputs in ", out_dir, "/")
