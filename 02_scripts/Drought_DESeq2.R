#######################################

#__Date:__ 5-14-2026 (revised 12-7-2026)
#__Author:__ John Lemas
#
# REVISION NOTES
#  - Six sister lines per lineage are now modelled (line_ID, nested in lineage).
#  - Design for treatment effects + interactions:
#        ~ line_ID + DW + DW_D + DW_H
#    where DW = 1 for drought plants, DW_D / DW_H = 1 for drought plants of
#    lineage D / H. This is the full-rank equivalent of
#        ~ line_ID + trt + lineage:trt
#    (that literal formula is rank-deficient because line_ID already contains
#    lineage, so DESeq2 refuses it). Coefficients:
#        DW    = C DW vs C WW
#        DW_D  = (D DW - D WW) - (C DW - C WW)
#        DW_H  = (H DW - H WW) - (C DW - C WW)
#  - Baseline lineage differences (D WW vs C WW, H WW vs C WW) come from a
#    separate well-watered-only model, ~ lineage, so plants (not the 6 fixed
#    lines) supply the error for the lineage comparison.
#  - The four *_BC samples (same plant as 1, 16, 62, 71) are batch-correction
#    libraries run to even out measurement between sequencing runs. They are
#    KEPT by default (collapse_bc <- FALSE) so all 144 samples flow downstream
#    (WGCNA etc.). Set collapse_bc <- TRUE to sum them into the original plant.
#  - New output: resLFC_trt_ctl.rds / sig_trt_ctl.txt (C DW vs C WW).
#  - New output: master_results_all_contrasts.csv (all contrasts in one table).
#  - File names of all pre-existing outputs are unchanged.

# List of packages required
packages <- c("DESeq2",
              "tidyverse")

# if not installed, install and load it
for (package in packages) {
  if (!(package %in% rownames(installed.packages()))) {
    BiocManager::install(package)
  }
  suppressPackageStartupMessages(library(package, character.only = TRUE))
}

#################################################

# Set the working directory:
message(">>> setting working directory")
setwd("/Users/jmlemas/Library/CloudStorage/OneDrive-MichiganStateUniversity/Dissertation/BARD/B.hybridum_BARD")
# "frac" = fractional multimapper counts (counts_multi.txt, primary)
# "uniq" = unique-only counts (counts_unique.txt) -> writes to *_results_uniq
run <- "frac"
sfx <- if (run == "uniq") "_uniq" else ""
counts_file <- if (run == "uniq") "03_outputs/03_featureCounts/counts_unique.txt" else
                                   "03_outputs/03_featureCounts/counts_multi.txt"
drt_out <- paste0("03_outputs/04_DESeq2/Drought_results", sfx)
if (!dir.exists(drt_out)) {
  dir.create(drt_out, recursive = TRUE)
}

# FALSE = keep the *_BC batch-correction libraries as separate samples (144 samples,
# matches downstream scripts). TRUE = sum each into its original plant (140 samples).
collapse_bc <- FALSE

# Significance call used for every sig_*.txt file
sig_padj <- 0.01
sig_lfc  <- 2

# ===========>------- Counts + metadata --------<=========== #

# Import the counts data file
message(">>> importing counts from featureCounts")
countsData <- read.table(file = counts_file, header = FALSE, row.names = 1, skip = 2)

# Read in the metadata
message(">>> importing metadata")
metadata_full <- read.table(file = "01_inputs/B.hyb_metadata.txt", header = FALSE)

# Add headers
colnames(metadata_full) <- c("fasta1","name1")

# Now add headers for the counts file. the final columns should be the samples in order from the metadata
as.vector(metadata_full$name1)
colnames(countsData) <- c("chr", "start", "stop", "strand", "length", as.vector(metadata_full$name1))

################### COUNT MATRIX INPUT ###################
# The drought study has 144 samples, and they should be
# the last 144 to feed into featureCounts.

message(">>> generating cts and coldata")
message(">>> subsetting full counts table to cts")

head(countsData[,39:182])
dim(countsData[,39:182])

cts <- as.matrix(countsData[,39:182])

# Used -M --fraction in featurecounts to deal with multimapping,
# so we need to round the counts data to whole numbers
cts <- round(cts)

message(">>> done. generate coldata from drought experiment metadata..")

# Row names and col names need to be identical between cts and metadata
metadata <- read.table(file = "01_inputs/drought_metadata.txt", header = TRUE)

rownames(metadata) <- metadata$name2

# create DESeq2 input and designate factors
coldata <- metadata[,c("lineage","trt","rep","date","batch","line","plate")]
coldata$line_ID <- factor(metadata$line)          # six sister lines per lineage
coldata$line    <- NULL
coldata$trt     <- factor(coldata$trt,     levels = c("WW","DW"))
coldata$lineage <- factor(coldata$lineage, levels = c("C","D","H"))
coldata$rep     <- as.factor(coldata$rep)
coldata$batch   <- as.factor(coldata$batch)
coldata$date    <- as.factor(coldata$date)
coldata$plate   <- as.factor(coldata$plate)

# Double check that row names and column names are identical:
stopifnot(all(rownames(coldata) == colnames(cts)))

# Lines must be nested in lineage (each line_ID belongs to exactly one lineage)
stopifnot(all(rowSums(table(coldata$line_ID, coldata$lineage) > 0) == 1))

# ---- Collapse duplicate libraries of the same plant (the *_BC samples) ----
# name1 is the plant number; the BC libraries are "<plant>_BC".
if (collapse_bc) {
  plant <- sub("_BC$", "", as.character(metadata$name1))
  names(plant) <- rownames(metadata)
  grp <- factor(plant[colnames(cts)], levels = unique(plant[colnames(cts)]))
  first_name <- colnames(cts)[!duplicated(grp)]
  message(">>> summing ", sum(duplicated(grp)), " duplicate libraries into their original sample")

  gene_ids <- rownames(cts)
  cts <- vapply(levels(grp),
                function(g) rowSums(cts[, grp == g, drop = FALSE]),
                numeric(nrow(cts)))
  rownames(cts) <- gene_ids
  colnames(cts) <- first_name
  coldata <- coldata[first_name, ]
  stopifnot(all(rownames(coldata) == colnames(cts)))
}

message(">>> ", ncol(cts), " samples; plants per line x treatment:")
print(table(coldata$line_ID, coldata$trt))

# Indicator columns for the interaction model (see REVISION NOTES)
coldata$DW   <- as.numeric(coldata$trt == "DW")
coldata$DW_D <- as.numeric(coldata$trt == "DW" & coldata$lineage == "D")
coldata$DW_H <- as.numeric(coldata$trt == "DW" & coldata$lineage == "H")
str(coldata)

message(">>> saving cts and coldata")

write.table(coldata, file.path(drt_out, "coldata.txt"),
            quote = FALSE, sep = "\t", col.names = FALSE)

write.table(cts, file = file.path(drt_out, "cts.txt"),
            quote = FALSE, sep = "\t")

# ===========>------- Building dds objects --------<=========== #
# dds_full : all samples, treatment main effect adjusted for line
# dds_int  : all samples, within-lineage treatment effects + interactions
# dds_base : well-watered samples only, lineage baseline differences

message(">>> building dds_full: design = ~ line_ID + trt")
dds_full <- DESeqDataSetFromMatrix(countData = cts,
                                   colData = coldata,
                                   design = ~ line_ID + trt)

message(">>> building dds_int: design = ~ line_ID + DW + DW_D + DW_H")
dds_int <- DESeqDataSetFromMatrix(countData = cts,
                                  colData = coldata,
                                  design = ~ line_ID + DW + DW_D + DW_H)

message(">>> building dds_base: well-watered samples only, design = ~ lineage")
ww_samples <- rownames(coldata)[coldata$trt == "WW"]
dds_base <- DESeqDataSetFromMatrix(countData = cts[, ww_samples],
                                   colData = droplevels(coldata[ww_samples, ]),
                                   design = ~ lineage)

# keep genes with counts >= 10 in at least three samples
message(">>> subsetting for counts >= 10 in at least three samples")
filter_genes <- function(d) d[rowSums(counts(d) >= 10) >= 3, ]
dds_full <- filter_genes(dds_full)
dds_int  <- filter_genes(dds_int)
dds_base <- filter_genes(dds_base)

# PERFORM DESEQ2 analysis:
message(">>> performing full analysis")
dds_full <- DESeq(dds_full)
saveRDS(dds_full, file = file.path(drt_out, "dds_full.rds"))

message(">>> performing interaction analysis")
dds_int <- DESeq(dds_int)
saveRDS(dds_int, file = file.path(drt_out, "dds_int.rds"))

message(">>> performing baseline (well-watered only) analysis")
dds_base <- DESeq(dds_base)
saveRDS(dds_base, file = file.path(drt_out, "dds_base.rds"))

message(">>> coefficients in dds_int:")
print(resultsNames(dds_int))
stopifnot(all(c("DW", "DW_D", "DW_H") %in% resultsNames(dds_int)))
stopifnot(all(c("lineage_D_vs_C", "lineage_H_vs_C") %in% resultsNames(dds_base)))

# ===========>------- Generating Results --------<=========== #

# Helper: summary -> ashr shrinkage -> sig table (padj < sig_padj & |LFC| > sig_lfc)
# Log fold shrinkage gives more robust results for low-count genes; the strict
# H0 of |LFC| > 2 is only used for the all-sample treatment effect (res_trt).
shrink_and_save <- function(dds, res, stub) {
  summary(res)
  resLFC <- lfcShrink(dds, res = res, type = "ashr")
  summary(resLFC)
  sig <- as.data.frame(resLFC)
  sig <- sig[which(sig$padj < sig_padj & abs(sig$log2FoldChange) > sig_lfc), ]
  sig <- sig[order(sig$padj), ]
  message(">>> ", stub, ": ", nrow(sig), " significant genes")
  write.table(sig, file = file.path(drt_out, paste0(stub, ".txt")),
              quote = FALSE, sep = "\t")
  resLFC
}

# --------<======= All-sample treatment effect (DW vs WW, adjusted for line) ==========>---------- #

message(">>> treatment contrast using dds_full")
message('contrast=c("trt", "DW", "WW")')
message("lfcThreshold: 2, alpha: 0.01")

res_trt <- results(dds_full,
                   lfcThreshold = 2,
                   alpha = 0.01,
                   contrast = c("trt", "DW", "WW"))

summary(res_trt)

sig_trt_all <- as.data.frame(res_trt)
sig_trt_all <- sig_trt_all[which(sig_trt_all$padj < 0.01 & abs(sig_trt_all$log2FoldChange) > 2), ]
sig_trt_all <- sig_trt_all[order(sig_trt_all$padj), ]
write.table(sig_trt_all, file = file.path(drt_out, "sig_trt_all.txt"),
            quote = FALSE, sep = "\t")
saveRDS(res_trt, file = file.path(drt_out, "res_trt.rds"))

# --------<======= Drought treatment effects within each lineage ==========>---------- #
# 1. C DW vs C WW   (coefficient DW)
# 2. D DW vs D WW   (DW + DW_D)
# 3. H DW vs H WW   (DW + DW_H)

message(">>> C DW vs C WW")
res_ctl_trt <- results(dds_int, name = "DW", alpha = 0.05)
resLFC_trt_ctl <- shrink_and_save(dds_int, res_ctl_trt, "sig_trt_ctl")

message(">>> D DW vs D WW")
res_drt_trt <- results(dds_int, contrast = list(c("DW", "DW_D")), alpha = 0.05)
resLFC_trt_drt <- shrink_and_save(dds_int, res_drt_trt, "sig_trt_drt")

message(">>> H DW vs H WW")
res_hrb_trt <- results(dds_int, contrast = list(c("DW", "DW_H")), alpha = 0.05)
resLFC_trt_hrb <- shrink_and_save(dds_int, res_hrb_trt, "sig_trt_hrb")

# --------<======= Baseline lineage differences (well-watered only) ==========>---------- #
# 4. D WW vs C WW
# 5. H WW vs C WW
# From dds_base (~ lineage, WW plants only): each plant is a replicate of its
# lineage, so line-to-line variation is part of the error term.

message(">>> D WW vs C WW")
res_drt_baseline <- results(dds_base, contrast = c("lineage", "D", "C"), alpha = 0.05)
resLFC_baseline_drt <- shrink_and_save(dds_base, res_drt_baseline, "sig_baseline_drt")

message(">>> H WW vs C WW")
res_hrb_baseline <- results(dds_base, contrast = c("lineage", "H", "C"), alpha = 0.05)
resLFC_baseline_hrb <- shrink_and_save(dds_base, res_hrb_baseline, "sig_baseline_hrb")

# --------<======= Lineage x drought interactions ==========>---------- #
# 6. (D DW - D WW) - (C DW - C WW)   (coefficient DW_D)
# 7. (H DW - H WW) - (C DW - C WW)   (coefficient DW_H)

message(">>> (D DW - D WW) - (C DW - C WW)")
res_interaction_drt <- results(dds_int, name = "DW_D", alpha = 0.05)
resLFC_interaction_drt <- shrink_and_save(dds_int, res_interaction_drt, "sig_drt_genes")

message(">>> (H DW - H WW) - (C DW - C WW)")
res_interaction_hrb <- results(dds_int, name = "DW_H", alpha = 0.05)
resLFC_interaction_hrb <- shrink_and_save(dds_int, res_interaction_hrb, "sig_herb_genes")

# Save the subset results objects
message(">>> saving results objects")

saveRDS(resLFC_interaction_hrb, file = file.path(drt_out, "resLFC_interaction_hrb.rds"))
saveRDS(resLFC_interaction_drt, file = file.path(drt_out, "resLFC_interaction_drt.rds"))
saveRDS(resLFC_trt_ctl,         file = file.path(drt_out, "resLFC_trt_ctl.rds"))
saveRDS(resLFC_trt_drt,         file = file.path(drt_out, "resLFC_trt_drt.rds"))
saveRDS(resLFC_trt_hrb,         file = file.path(drt_out, "resLFC_trt_hrb.rds"))
saveRDS(resLFC_baseline_drt,    file = file.path(drt_out, "resLFC_baseline_drt.rds"))
saveRDS(resLFC_baseline_hrb,    file = file.path(drt_out, "resLFC_baseline_hrb.rds"))

# ===========>------- Master table of all contrasts --------<=========== #
# Same layout as master_results_all_contrasts.csv in Pinox_DESeq2.R

format_contrast <- function(res_obj, prefix, padj_thresh = 0.01, lfc_thresh = 2) {
  df <- as.data.frame(res_obj) %>%
    rownames_to_column(var = "gene_id") %>%
    dplyr::select(gene_id, log2FoldChange, pvalue, padj) %>%
    mutate(
      is_sig = !is.na(padj) & padj < padj_thresh & abs(log2FoldChange) > lfc_thresh
    )
  colnames(df)[-1] <- paste(prefix, colnames(df)[-1], sep = "_")
  return(df)
}

master_table <- list(
  format_contrast(res_trt,                "trt_main"),
  format_contrast(resLFC_trt_ctl,         "trt_ctl"),
  format_contrast(resLFC_trt_drt,         "trt_drt"),
  format_contrast(resLFC_trt_hrb,         "trt_hrb"),
  format_contrast(resLFC_baseline_drt,    "base_drt"),
  format_contrast(resLFC_baseline_hrb,    "base_hrb"),
  format_contrast(resLFC_interaction_drt, "int_drt"),
  format_contrast(resLFC_interaction_hrb, "int_hrb")
) %>%
  reduce(full_join, by = "gene_id")

sig_cols <- grep("_is_sig$", colnames(master_table), value = TRUE)
master_table$total_sig_contrasts <- rowSums(master_table[, sig_cols], na.rm = TRUE)

write.table(master_table,
            file = file.path(drt_out, "master_results_all_contrasts.csv"),
            quote = FALSE, sep = ",", row.names = FALSE)

message(">>> DESeq2 analysis complete")