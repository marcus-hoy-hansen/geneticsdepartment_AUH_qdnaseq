#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(QDNAseq)
  library(QDNAseq.hg38)
  library(BiocParallel)
})

BiocParallel::register(BiocParallel::SerialParam())

args <- commandArgs(trailingOnly = TRUE)

continue_aborted <- "--continue-aborted" %in% args
args <- args[args != "--continue-aborted"]

if (length(args) < 2) {
  stop("Usage: qdna_stable7_cli.R <sorted.bam> <sampleID> [binSize] [--continue-aborted]", call. = FALSE)
}

bamfile <- args[[1]]
sampleID <- args[[2]]
binSize <- if (length(args) >= 3) as.numeric(args[[3]]) else 500

if (is.na(binSize) || binSize <= 0) {
  stop("binSize must be a positive number", call. = FALSE)
}

readcounts_rds <- paste0(sampleID, "_readCounts.rds")
copynumber_rds <- paste0(sampleID, "_copyNumbers.rds")
dataDir <- "data"
dir.create(dataDir, showWarnings = FALSE, recursive = TRUE)
readcounts_rds <- file.path(dataDir, paste0(sampleID, "_readCounts.rds"))
copynumber_rds <- file.path(dataDir, paste0(sampleID, "_copyNumbers.rds"))

message("Loading hg38 bins...")
bins <- getBinAnnotations(binSize = binSize, genome = "hg38")

if (file.exists(readcounts_rds)) {
  message("Loading cached readCounts...")
  readCounts <- readRDS(readcounts_rds)
} else {
  message("Counting reads from BAM...")
  readCounts <- binReadCounts(bins, bamfiles = bamfile, chunkSize = 5e5)
  saveRDS(readCounts, readcounts_rds)
}

rm(bins)
gc()

if (continue_aborted && file.exists(copynumber_rds)) {
  message("Loading cached copyNumbers...")
  copyNumbers <- readRDS(copynumber_rds)
  rm(readCounts)
  gc()
} else {

  message("Filtering + normalization (with X/Y)...")

  rc_auto <- applyFilters(readCounts)
  rc_auto <- estimateCorrection(rc_auto)
  rc_fit <- Biobase::assayDataElement(rc_auto, "fit")

  rm(rc_auto)
  gc()

  readCounts <- applyFilters(readCounts, chromosomes = NA)
  readCounts <- correctBins(readCounts, fit = rc_fit)
  readCounts <- normalizeBins(readCounts)
  readCounts <- smoothOutlierBins(readCounts)

  rm(rc_fit)
  gc()

  message("Segmenting...")
  copyNumbers <- segmentBins(
    readCounts,
    alpha = 0.01,
    undo.splits = "sdundo",
    undo.SD = 0.80
  )

  rm(readCounts)
  gc()

  message("Calling CNVs...")
  copyNumbers <- callBins(copyNumbers)

  saveRDS(copyNumbers, copynumber_rds)
}

gc()

message("Plotting autosomes only...")
copyNumbers_plot <- copyNumbers[QDNAseq::chromosomes(copyNumbers) %in% as.character(1:22), ]
png(paste0(sampleID, "_QDNAseq_genome_plot.png"), width = 1400, height = 450)
plot(copyNumbers_plot, main = paste("QDNAseq CNV profile:", sampleID))
dev.off()

rm(copyNumbers_plot)
gc()

message("Exporting SEG (log2 segments)...")
seg_file <- file.path(dataDir, paste0(sampleID, "_segments_log2.seg"))

QDNAseq::exportBins(
  copyNumbers,
  file = seg_file,
  format = "seg",
  type = "segments",
  logTransform = TRUE
)

seg <- read.table(
  seg_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"LOG2_RATIO_MEAN" %in% colnames(seg)) {
  seg_raw <- scan(seg_file, what = character(), sep = "\n", quiet = TRUE)

  if (length(seg_raw) >= 7 && length(seg_raw) %% 7 == 0) {
    seg_matrix <- matrix(seg_raw, ncol = 7, byrow = TRUE)
    seg <- data.frame(
      ID = seg_matrix[, 1],
      chrom = seg_matrix[, 2],
      loc.start = as.numeric(seg_matrix[, 3]),
      loc.end = as.numeric(seg_matrix[, 4]),
      num.mark = as.numeric(seg_matrix[, 5]),
      LOG2_RATIO_MEAN = as.numeric(seg_matrix[, 6]),
      seg.mean = as.numeric(seg_matrix[, 7]),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    write.table(seg, file = seg_file, sep = "\t", quote = FALSE, row.names = FALSE)
  } else {
    stop("Could not parse SEG export into expected columns.", call. = FALSE)
  }
}

baseline_ploidy <- 2
seg$absolute_cn <- baseline_ploidy * 2^(seg$LOG2_RATIO_MEAN)

gain_threshold <- 0.07
loss_threshold <- -0.075

seg$CNV_class <- "Neutral"
seg$CNV_class[seg$LOG2_RATIO_MEAN >= gain_threshold] <- "Gain"
seg$CNV_class[seg$LOG2_RATIO_MEAN <= loss_threshold] <- "Loss"

write.table(
  seg,
  file = file.path(dataDir, paste0(sampleID, "_segments_with_CN_class.seg")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

rm(seg)
gc()

message("Exporting BED (log2)...")
QDNAseq::exportBins(
  copyNumbers,
  file = file.path(dataDir, paste0(sampleID, "_log2.bed")),
  format = "bed",
  logTransform = TRUE
)

message("Exporting IGV (log2)...")
QDNAseq::exportBins(
  copyNumbers,
  file = file.path(dataDir, paste0(sampleID, "_log2.igv")),
  format = "igv",
  logTransform = TRUE
)

message("Exporting filtered IGV (log2)...")
QDNAseq::exportBins(
  copyNumbers,
  file = file.path(dataDir, paste0(sampleID, "_log2_filtered.igv")),
  format = "igv",
  filter = TRUE,
  logTransform = TRUE
)

message("Exporting VCF (log2)...")
QDNAseq::exportBins(
  copyNumbers,
  file = file.path(dataDir, paste0(sampleID, "_log2.vcf")),
  format = "vcf",
  logTransform = TRUE
)

message("Done.")
