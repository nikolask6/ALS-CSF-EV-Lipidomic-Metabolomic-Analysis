# =============================================================================
#  RaMP-DB METABOLITE PATHWAY ENRICHMENT  —  Supernatant Metabolomics
# -----------------------------------------------------------------------------
#  Over-representation analysis (ORA) of the significant metabolites against
#  Reactome / KEGG / WikiPathways via RaMP-DB. Metabolites only — lipid-class
#  enrichment is handled separately in LipidR.
#
#  Run AFTER Sup_metabolomics_analysis.R has written its pairwise-stats
#  workbook. Standalone: set base_dir if needed, then run top to bottom.
#  Requires: RaMP (>=3.0), DBI, RSQLite, openxlsx, ggplot2  + a local RaMP-DB.
# =============================================================================

## ====================  CONFIG  ============================================
frac_label    <- "Sup"
dataset_title <- "Supernatant Metabolomics"
base_dir      <- "C:/Users/nikol/Documents/Jefferson/Raj Lipidomics Analysis"

qcut         <- 0.05                 # FDR cutoff for enriched pathways
top_n        <- 20                   # # pathways shown per plot
drop_sources <- c("pfocr")           # figure-OCR pseudo-pathways (noisy)

# reads the metabolomics pairwise stats; writes into Internal Standard Norm Analysis/<frac>_ramp
met_xlsx <- file.path(base_dir, "Internal Standard Norm Analysis",
                      sprintf("%s_metabolomics_out", frac_label),
                      sprintf("%s_metabolomics_pairwise_stats.xlsx", frac_label))
out_dir  <- file.path(base_dir, "Internal Standard Norm Analysis", sprintf("%s_ramp", frac_label))
## ===========================================================================

## ---- setup: packages, RaMP db, sqlite path ---------------------------------
suppressMessages({ library(RaMP); library(DBI); library(RSQLite)
                   library(openxlsx); library(ggplot2) })
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rampDB <- RaMP()
ramp_sqlite <- NA
if (isS4(rampDB)) for (s in slotNames(rampDB)) {
  v <- tryCatch(slot(rampDB, s), error = function(e) NULL)
  if (is.character(v) && length(v) == 1 && file.exists(v) &&
      grepl("sqlite", v, ignore.case = TRUE)) ramp_sqlite <- v
}

## ---- publication theme + palettes ------------------------------------------
theme_pub <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "grey30"))
# metabolomics group palette (matches the Figure 4 scripts): purple / green
grp_cols <- c(ALS = "#7B3FA0", Control = "#4DAC26")
# pathway-source palette (Okabe-Ito, distinct from the group colours)
src_disp <- c(reactome = "Reactome", kegg = "KEGG", wiki = "WikiPathways")
src_cols <- c(Reactome = "#0072B2", KEGG = "#E69F00", WikiPathways = "#CC79A7")
dir_disp <- c(all_significant = "All significant", up_in_ALS = "Up in ALS", down_in_ALS = "Down in ALS")

## ---- helpers ---------------------------------------------------------------
# keep FDR-significant pathway rows, drop noisy sources, compute BH if needed
fdr_filter <- function(res, q = qcut) {
  df <- if (is.data.frame(res)) res else {
    d <- Filter(is.data.frame, res); if (length(d)) d[[which.max(sapply(d, nrow))]] else NULL }
  if (is.null(df) || !nrow(df)) return(df)
  if ("pathwaySource" %in% names(df)) df <- df[!df$pathwaySource %in% drop_sources, , drop = FALSE]
  if (!nrow(df)) return(df)
  fcol <- grep("fdr|adj", names(df), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(fcol)) { pcol <- grep("pval|p_value|^p$", names(df), ignore.case = TRUE, value = TRUE)[1]
    if (is.na(pcol)) return(df); df$FDR <- p.adjust(df[[pcol]], "BH"); fcol <- "FDR" }
  df[!is.na(df[[fcol]]) & df[[fcol]] <= q, , drop = FALSE]
}

# clean dot-plot of enriched pathways (x = -log10 FDR, size = hits, colour = source)
wrap_lab <- function(x, w = 46) vapply(as.character(x),
             function(s) paste(strwrap(s, width = w), collapse = "\n"), character(1))
plot_pathways <- function(df, dir_key, file, top = top_n) {
  if (is.null(df) || !nrow(df)) { cat("  (no pathways to plot:", dir_key, ")\n"); return(invisible()) }
  fcol <- grep("fdr|adj|FDR", names(df), value = TRUE)[1]
  df <- df[order(df[[fcol]]), ]; df <- df[!duplicated(df$pathwayName), ]
  df <- head(df, top)
  df$nhit   <- suppressWarnings(as.integer(df$Num_In_Path))
  src_nice  <- ifelse(is.na(src_disp[df$pathwaySource]), df$pathwaySource, src_disp[df$pathwaySource])
  df$Source <- factor(src_nice, levels = names(src_cols))
  lab <- wrap_lab(df$pathwayName)
  df$pathwayName <- factor(lab, levels = rev(lab))
  p <- ggplot(df, aes(-log10(.data[[fcol]]), pathwayName)) +
    geom_vline(xintercept = -log10(qcut), linetype = 2, colour = "grey60") +
    geom_point(aes(size = nhit, colour = Source)) +
    scale_colour_manual(values = src_cols, drop = TRUE, name = "Source") +
    scale_size_continuous(name = "Metabolite hits") +
    labs(title = dataset_title,
         subtitle = dir_disp[[dir_key]],
         x = expression(-log[10]~FDR), y = NULL) +
    theme_pub
  ggsave(file, p, width = 9, height = 0.34 * nrow(df) + 1.7, dpi = 200, limitsize = FALSE)
  cat("  wrote", file, "\n")
}

# significant analyte sets from the stats table, using the CORRECTED p (q) cutoff:
#   significant = |FC| > 1.5 AND q < 0.05  (the sig_absFCgt1.5_q05 column);
#   up / down split on the sign of the fold change.
make_sets <- function(df) {
  f   <- names(df)[1]
  sig <- df[as.logical(df[["sig_absFCgt1.5_q05"]]) %in% TRUE, , drop = FALSE]
  fc  <- sig[["FC_ALS_Ctrl"]]
  list(all_significant = unique(sig[[f]]),
       up_in_ALS       = unique(sig[[f]][fc > 0]),
       down_in_ALS     = unique(sig[[f]][fc < 0]))
}

## ###########################################################################
## METABOLITE PATHWAY ENRICHMENT  (RaMP over-representation analysis)
## ###########################################################################
cat("\n================  METABOLITE PATHWAY ENRICHMENT  ================\n")
met      <- read.xlsx(met_xlsx, 1)
met_feat <- names(met)[1]                                  # Name
met_sets <- make_sets(met)
met_measured <- unique(met[[met_feat]])
cat(sprintf("  significant (|FC|>1.5 & q<%.2f): %d all  |  %d up  |  %d down\n",
            qcut, length(met_sets$all_significant),
            length(met_sets$up_in_ALS), length(met_sets$down_in_ALS)))

## 1. name -> hmdb via RaMP's own synonym table (fast, index-friendly)
stopifnot(!is.na(ramp_sqlite))
clean_nm <- function(x) trimws(sub("\\s*\\(mzCloud ID.*$", "", x))
name_to_hmdb <- function(names_vec) {
  nm  <- unique(clean_nm(names_vec))
  con <- dbConnect(RSQLite::SQLite(), ramp_sqlite); on.exit(dbDisconnect(con))
  q <- dbGetQuery(con, sprintf(
    "SELECT DISTINCT s.Synonym AS syn, src.sourceId AS hmdb
       FROM analytesynonym s JOIN source src ON s.rampId = src.rampId
      WHERE src.IDtype = 'hmdb' AND s.Synonym IN (%s) COLLATE NOCASE",
    paste(sprintf("'%s'", gsub("'", "''", nm)), collapse = ",")))
  if (!nrow(q)) return(setNames(character(0), character(0)))
  q$syn <- tolower(q$syn); q <- q[order(-nchar(q$hmdb)), ]; q <- q[!duplicated(q$syn), ]
  setNames(q$hmdb, q$syn)
}
hmdb_map <- name_to_hmdb(met_measured)
write.csv(data.frame(input = names(hmdb_map), hmdb = unname(hmdb_map)),
          file.path(out_dir, "metabolite_hmdb_mapping.csv"), row.names = FALSE)
met_ids <- function(v) { k <- tolower(clean_nm(unique(v))); unname(hmdb_map[k][!is.na(hmdb_map[k])]) }
cat(sprintf("  metabolite coverage: %d / %d measured mapped to hmdb\n",
            length(met_ids(met_measured)), length(met_measured)))

## 2. PATHWAY ORA per set (all / up / down) + a plot each
for (s in names(met_sets)) {
  ids <- met_ids(met_sets[[s]]); if (length(ids) < 3) { cat("  <3 mapped ids [", s, "], skipped\n"); next }
  ora <- tryCatch(runEnrichPathways(analytes = ids, db = rampDB),
                  error = function(e) { cat("  ORA failed [", s, "]:", conditionMessage(e), "\n"); NULL })
  hit <- fdr_filter(ora)
  if (!is.null(hit) && nrow(hit)) {
    write.csv(hit, file.path(out_dir, sprintf("metabolite_pathways_%s.csv", s)), row.names = FALSE)
    plot_pathways(hit, s, file.path(out_dir, sprintf("plot_metabolite_pathways_%s.png", s)))
  } else cat("  (no FDR-significant pathways for", s, ")\n")
}

## 3. CHEMICAL-CLASS enrichment (metabolite chemical classes; RaMP)
cc <- tryCatch(runEnrichChemClass(mets = met_ids(met_sets$all_significant), db = rampDB),
               error = function(e) { cat("  chem-class failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(cc)) {
  saveRDS(cc, file.path(out_dir, "metabolite_chemclass.rds"))

  # runEnrichChemClass() returns a list; the ClassyFire class / sub_class /
  # super_class tables live either at the top level or nested under
  # $chemical_class_enrichment. Handle both.
  cc_tabs <- if (is.data.frame(cc)) list(cc) else
             if (!is.null(cc$chemical_class_enrichment))
               Filter(is.data.frame, cc$chemical_class_enrichment) else
               Filter(is.data.frame, cc)

  if (length(cc_tabs)) {
    d  <- cc_tabs[[which.max(sapply(cc_tabs, nrow))]]     # richest classification level
    nm <- grep("class_name|class|name", names(d), ignore.case = TRUE, value = TRUE)[1]

    # --- FDR standard: plot/rank on the BH-adjusted q-value and keep q < qcut,
    #     matching the pathway ORA (fdr_filter) and the manuscript Methods.
    #     RaMP already reports 'Pval_FDR'; fall back to BH on the raw p if absent.
    fdr_col <- grep("fdr|adj", names(d), ignore.case = TRUE, value = TRUE)[1]
    if (is.na(fdr_col)) {
      praw <- grep("^pval$|p_value|^p$", names(d), ignore.case = TRUE, value = TRUE)[1]
      d$Pval_FDR <- p.adjust(as.numeric(d[[praw]]), "BH"); fdr_col <- "Pval_FDR"
    }
    d[[fdr_col]] <- as.numeric(d[[fdr_col]])

    d <- d[!is.na(d[[fdr_col]]) & d[[fdr_col]] <= qcut, , drop = FALSE]   # q < 0.05
    d <- head(d[order(d[[fdr_col]]), ], 15)

    if (!is.na(nm) && nrow(d)) {
      d[[nm]] <- factor(wrap_lab(d[[nm]]), levels = rev(wrap_lab(d[[nm]])))
      pcc <- ggplot(d, aes(-log10(.data[[fdr_col]]), .data[[nm]])) +
        geom_vline(xintercept = -log10(qcut), linetype = 2, colour = "grey60") +
        geom_point(colour = grp_cols[["ALS"]], size = 2.6) +
        labs(x = expression(-log[10]~FDR), y = NULL) + theme_pub
      ggsave(file.path(out_dir, "plot_metabolite_chemclass.png"), pcc, width = 7.5, height = 5, dpi = 200)
      cat("  wrote plot_metabolite_chemclass.png (FDR q <", qcut, ")\n")
    } else cat("  (no chemical classes pass FDR q <", qcut, ")\n")
  }
}

cat("\n[RaMP] done. All outputs in", normalizePath(out_dir), "\n")

