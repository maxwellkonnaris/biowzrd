#!/usr/bin/env Rscript
run_dada2 <- function(biop, inputfile, threads, outdir, debug_mode = FALSE,
                      taxonomy = Sys.getenv("RDP_DATABASE", "rdp_19_toGenus_trainset.fa.gz")) {
  if (!grepl("^[[:alnum:]][[:alnum:]_.-]*$", biop)) stop("Invalid project identifier")
  if (is.na(threads) || threads < 1L) stop("A positive thread count is required")
  sep <- if (grepl("\t", readLines(inputfile, n = 1L))) "\t" else ","
  manifest <- read.csv(inputfile, sep = sep, colClasses = "character",
                       check.names = FALSE, na.strings = character(), fill = FALSE)
  if (!all(c("Bioproject", "RunAccession", "Fastq1") %in% names(manifest))) {
    stop("Expected Bioproject, RunAccession and Fastq1")
  }
  rows <- manifest[manifest$Bioproject == biop, , drop = FALSE]
  ids <- rows$RunAccession
  if (!nrow(rows) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Missing or duplicate runs")
  if (any(nzchar(rows$Fastq2)) || any(rows$SequencingType != "16S") ||
      any(rows$Validated != "1")) stop("Expected validated single-end 16S samples")
  files <- normalizePath(rows$Fastq1, mustWork = TRUE)
  if (anyDuplicated(files) || any(dir.exists(files))) stop("Invalid or repeated files")
  taxonomy <- normalizePath(taxonomy, mustWork = TRUE)
  if (!requireNamespace("dada2", quietly = TRUE)) stop("Install Bioconductor dada2 first")
  targets <- file.path(outdir, paste0(biop, "_dada2_", c("counts_withchimeras", "counts", "taxa"), ".rds"))
  folder <- file.path(outdir, "filtered")
  if (any(file.exists(targets)) || !dir.create(folder, recursive = TRUE, showWarnings = FALSE)) {
    stop("Choose a fresh output directory")
  }
  set.seed(100)
  filtered <- file.path(folder, paste0(seq_along(ids), ".fastq.gz"))
  stats <- dada2::filterAndTrim(files, filtered, truncLen = 0, maxEE = 10, truncQ = 2,
                                maxN = 0, rm.phix = TRUE, compress = TRUE,
                                multithread = threads, verbose = debug_mode)
  if (nrow(stats) != length(ids) || any(stats[, "reads.out"] < 1)) stop("Sample lost during filtering")
  write.csv(data.frame(RunAccession = ids, stats), file.path(folder, "summary.csv"), row.names = FALSE)
  names(filtered) <- ids
  err <- dada2::learnErrors(filtered, nbases = 1e8, randomize = TRUE,
                             multithread = threads, verbose = debug_mode)
  samples <- lapply(filtered, function(path) {
    dada2::dada(dada2::derepFastq(path), err = err, multithread = threads, verbose = debug_mode)
  })
  counts <- dada2::makeSequenceTable(samples)
  clean <- dada2::removeBimeraDenovo(counts, method = "consensus", multithread = threads)
  if (!ncol(clean) || !identical(rownames(clean), ids)) stop("No retained variants or sample order changed")
  tax <- dada2::assignTaxonomy(dada2::getSequences(clean), taxonomy, multithread = threads)
  if (!identical(rownames(tax), colnames(clean))) stop("Taxonomy rows do not match variants")
  saveRDS(counts, targets[1])
  saveRDS(clean, targets[2])
  saveRDS(tax, targets[3])
  invisible(targets)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  debug <- "--debug" %in% args
  args <- args[args != "--debug"]
  if (!length(args) %in% 4:5) stop("Usage: run_dada2.R project manifest threads outdir [taxonomy] [--debug]")
  run_dada2(args[1], args[2], as.integer(args[3]), args[4], debug,
            if (length(args) == 5L) args[5] else Sys.getenv("RDP_DATABASE", "rdp_19_toGenus_trainset.fa.gz"))
}
