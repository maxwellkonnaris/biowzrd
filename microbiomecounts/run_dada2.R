#!/usr/bin/env Rscript
run_dada2 <- function(biop, inputfile, threads, outdir, debug_mode = FALSE,
                      taxonomy = Sys.getenv("RDP_DATABASE", "rdp_19_toGenus_trainset.fa.gz"),
                      use = "auto", trunc = 0, reverse_trunc = 0, max_ee = 10,
                      pool = "independent", chimera = "consensus", seed = 100,
                      learn_bases = 1e8, order = "random", min_overlap = 12,
                      mismatches = 0, bootstrap = 50, rank = "Genus", trace_reads = 0) {
  if (!grepl("^[[:alnum:]][[:alnum:]_.-]*$", biop)) stop("Invalid project identifier")
  if (threads < 1 || any(!is.finite(max_ee) | max_ee <= 0) || bootstrap > 100) stop("Invalid DADA2 settings")
  sep <- if (grepl("\t", readLines(inputfile, n = 1L))) "\t" else ","
  tab <- read.csv(inputfile, sep = sep, colClasses = "character", check.names = FALSE,
                  na.strings = character(), fill = FALSE)
  if (!all(c("Bioproject", "RunAccession", "Fastq1") %in% names(tab))) stop("Invalid manifest")
  rows <- tab[tab$Bioproject == biop, , drop = FALSE]
  ids <- rows$RunAccession
  if (!length(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Missing or duplicate runs")
  if (any(rows$SequencingType != "16S") || any(rows$Validated != "1")) stop("Expected validated 16S samples")
  paired <- "Fastq2" %in% names(rows) && all(nzchar(rows$Fastq2))
  if (use == "auto" && any(nzchar(rows$Fastq2)) && !paired) stop("Mixed layouts")
  if (use == "auto") use <- if (paired) "merge" else "forward"
  if (use != "forward" && !paired) stop("Reverse mates required")
  reverse <- use != "forward"
  files <- normalizePath(rows$Fastq1, mustWork = TRUE)
  mates <- if (reverse) normalizePath(rows$Fastq2, mustWork = TRUE) else NULL
  if (anyDuplicated(c(files, mates))) stop("Repeated read files")
  if (!requireNamespace("dada2", quietly = TRUE)) stop("Install Bioconductor dada2 first")
  targets <- file.path(outdir, paste0(biop, "_dada2_", c("counts_withchimeras", "counts", "taxa"), ".rds"))
  folder <- file.path(outdir, "filtered")
  if (any(file.exists(c(targets,file.path(outdir,c("counts.tsv","rank.tsv","tracking.tsv"))))) ||
      !dir.create(folder, recursive = TRUE, showWarnings = FALSE)) stop("Choose a fresh output directory")
  set.seed(seed)
  filt <- file.path(folder, paste0(seq_along(ids), "_F.fastq.gz"))
  rev <- if (reverse) file.path(folder, paste0(seq_along(ids), "_R.fastq.gz")) else NULL
  if (length(max_ee) > 1 && (!reverse || length(max_ee) != 2)) stop("Check max_ee against mate layout")
  lengths <- if (reverse) c(trunc, reverse_trunc) else trunc
  stats <- dada2::filterAndTrim(files, filt, rev = mates, filt.rev = rev, truncLen = lengths,
                                maxEE = max_ee, truncQ = 2, maxN = 0, rm.phix = TRUE,
                                multithread = threads, verbose = debug_mode)
  write.csv(data.frame(RunAccession = ids, stats), file.path(folder, "summary.csv"), row.names = FALSE)
  if (nrow(stats) != length(ids)) stop("Missing sample in filter summary")
  if (any(stats[, "reads.out"] < 1)) stop("Sample lost during filtering: ", paste(ids[stats[, "reads.out"] < 1], collapse = ", "))
  infer <- function(paths) {
    err <- dada2::learnErrors(paths, nbases = learn_bases, randomize = order == "random",
                              multithread = threads, verbose = debug_mode)
    derep <- lapply(paths, dada2::derepFastq)
    names(derep) <- ids
    pooling <- switch(pool, independent = FALSE, pooled = TRUE, pseudo = "pseudo", stop("Invalid pooling"))
    fit <- dada2::dada(derep, err = err, pool = pooling, multithread = threads, verbose = debug_mode)
    if (inherits(fit, "dada")) fit <- setNames(list(fit), ids)
    list(fit = fit, derep = derep)
  }
  f <- infer(filt)
  samples <- f$fit
  if (trace_reads == 1) {
    if (reverse || chimera != "none") stop("Read tracing requires forward input before chimera removal")
    assignments <- lapply(seq_along(ids), function(i) {
      fit <- f$fit[[i]]
      read_id <- as.character(ShortRead::id(ShortRead::readFastq(filt[i])))
      target <- fit$map[f$derep[[i]]$map]
      if (length(target) != length(read_id) || anyDuplicated(read_id)) stop("Invalid read map")
      keep <- !is.na(target) & target > 0
      data.frame(sample = ids[i], fragment = read_id[keep], target = fit$sequence[target[keep]])
    })
    write.table(do.call(rbind, assignments), file.path(outdir, "assignments.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
  if (reverse) {
    r <- infer(rev)
    samples <- Map(function(a,b,c,d) dada2::mergePairs(a,b,c,d, minOverlap = min_overlap,
                   maxMismatch = mismatches, justConcatenate = use == "join"),
                   f$fit, f$derep, r$fit, r$derep)
  }
  counts <- dada2::makeSequenceTable(samples)
  clean <- if (chimera == "none") counts else
    dada2::removeBimeraDenovo(counts, method = chimera, multithread = threads)
  if (!ncol(clean) || !identical(rownames(clean), ids)) stop("No retained variants or sample order changed")
  if (trace_reads == 2) {
    assignments <- lapply(seq_along(ids), function(i) {
      id <- as.character(ShortRead::id(ShortRead::readFastq(filt[i])))
      forward <- f$fit[[i]]$map[f$derep[[i]]$map]
      if (reverse) {
        backward <- r$fit[[i]]$map[r$derep[[i]]$map]
        merged <- samples[[i]]
        pos <- match(paste(forward, backward), paste(merged$forward, merged$reverse))
        target <- merged$sequence[pos]
      } else {
        target <- f$fit[[i]]$sequence[ifelse(forward > 0, forward, NA_integer_)]
      }
      keep <- !is.na(target) & target %in% colnames(clean)
      stopifnot(length(id) == length(target), !anyDuplicated(id), sum(keep) == sum(clean[i,]))
      data.frame(sample = rep(ids[i], sum(keep)), fragment = id[keep], target = target[keep])
    })
    write.table(do.call(rbind, assignments), file.path(outdir, "assignments.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
  write.table(data.frame(sample = ids, input = stats[,1], filtered = stats[,2],
              denoised = vapply(f$fit, function(v) sum(dada2::getUniques(v)), numeric(1)),
              combined = rowSums(counts), retained = rowSums(clean)),
              file.path(outdir, "tracking.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  matrix_out <- function(x, name) {
    write.table(data.frame(feature = rownames(x), x, check.names = FALSE),
                file.path(outdir, name), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  matrix_out(t(clean), "counts.tsv")
  saveRDS(counts, targets[1])
  saveRDS(clean, targets[2])
  if (taxonomy != "-") {
    tax <- dada2::assignTaxonomy(colnames(clean), normalizePath(taxonomy, mustWork = TRUE),
                                 minBoot = bootstrap, multithread = threads)
    if (!identical(rownames(tax), colnames(clean)) || !rank %in% colnames(tax)) stop("Check taxonomy rank and reference")
    groups <- tax[,rank]
    groups[is.na(groups) | !nzchar(groups)] <- "Unassigned"
    matrix_out(rowsum(t(clean), groups), "rank.tsv")
    write.table(data.frame(feature=colnames(clean),shared=groups),file.path(outdir,"feature_map.tsv"),
                sep="\t",quote=FALSE,row.names=FALSE)
    saveRDS(tax, targets[3])
  }
  invisible(targets)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  debug <- "--debug" %in% args
  args <- args[args != "--debug"]
  opts <- args[grepl("=",args,fixed=TRUE) & startsWith(args,"--")]
  args <- args[!args %in% opts]
  if (!length(args) %in% 4:5) stop("Usage: run_dada2.R project manifest threads outdir [taxonomy] [--key=value]")
  values <- list()
  for (arg in opts) {
    key <- sub("=.*", "", substring(arg,3))
    if (!key %in% names(formals(run_dada2))[-(1:6)]) stop("Unknown setting")
    value <- sub("^[^=]*=", "", arg)
    values[[key]] <- if (key == "max_ee") as.numeric(strsplit(value, ":", fixed = TRUE)[[1]]) else
      if (key %in% c("use","pool","chimera","order","rank")) value else as.numeric(value)
  }
  do.call(run_dada2, c(list(args[1], args[2], as.integer(args[3]), args[4], debug,
          if (length(args)==5) args[5] else Sys.getenv("RDP_DATABASE","rdp_19_toGenus_trainset.fa.gz")),values))
}
