### Nucleotide comoposition analysis ###
### Last modified by RLT 261203 ###

## Scripting was aided by Claude Sonnet 5.5 ### 

# Loop over every BUSCO alignment in a folder, compute codon-usage metrics for
# every taxon with the cubar package, and (optionally) compare a candidate HGT
# gene with its host's BUSCO distribution.
#
# Per taxon x BUSCO it reports: n_codons, GC3s (get_gc3s) and ENC (get_enc).
# Per taxon it also reports the same metrics on the POOLED codon counts.
#
# HOW GAPS ARE HANDLED  (gap_mode)
#   "ungap" (default): the gap characters are removed from each sequence, which gives
#       back the original CDS, and codons are read from its first base (offset = frame).
#       This is the right choice for UNTRIMMED alignments, because an untrimmed
#       alignment only adds "-" characters to the original sequences, whatever the
#       aligner did. It does NOT require gaps to fall on codon boundaries.
#       N and other ambiguity characters stay in place (so the frame is kept) and
#       any codon containing them is simply not counted.
#   "codon_columns": the alignment is read in triplets of columns and any triplet with
#       a gap/N is dropped. Only valid if the alignment is CODON-ALIGNED (every gap
#       run keeps the frame). On a nucleotide alignment with arbitrary gap lengths it
#       reads frame-shifted codons. Use diagnose=TRUE to see which applies to you.
#   START OF THE READING FRAME (start_mode, "ungap" mode only)
#       "first_atg" (default): after removing the gaps, the sequence is searched for its
#       first "ATG"; everything upstream of it is discarded and codons are read in frame
#       from that ATG to the end of the sequence (or, with stop_handling="truncate", up to
#       the first in-frame stop). The number of bases trimmed upstream of the ATG is kept
#       in the atg_offset column. Sequences with no ATG are reported as such.
#       CAUTION: the FIRST "ATG" is not always the real start codon (an ATG inside a 5' UTR
#       or in the wrong frame gives a shifted frame). Such sequences normally show up as
#       "internal stop codon(s)" in qc_failed.csv, so check the failure counts.
#       "fixed_frame": codons are read from base frame+1 (frame = 0, 1 or 2).
#   In both modes: a terminal stop codon is removed, check_cds() is run with
#   rm_start = FALSE and rm_stop = FALSE (its defaults would delete the first and last
#   codon of every sequence), and sequences from the same taxon in one alignment
#   (paralogs) are concatenated. Sequences that fail QC are NOT lost silently: they are
#   listed with the reason in qc_failed.csv ("length not a multiple of 3", "internal
#   stop codon(s)", ...). In "ungap" mode a sequence whose length is not a multiple of 3
#   is dropped, as check_cds() would (set require_len_mod3 = FALSE to keep it and ignore
#   the 1-2 trailing bases; internal stops still fail it).
#
# GENES (gene_file=): every candidate gene is analysed. A sequence whose length is not a multiple of
#   3 is read up to its last complete codon (the trailing 1-2 bases are ignored); a terminal stop
#   codon is dropped; internal stop codons and codons with N are not counted but are reported
#   (gene_internal_stops_removed, gene_ambiguous_codons_ignored). A gene whose host has no usable
#   BUSCOs is still reported (its own GC3s/ENC), with a note instead of a comparison.
# SPEED: only the host taxa of the genes are processed (only_hosts=TRUE), the cleaned host BUSCO
#   sequences are kept from that single pass (no second read of the alignments), and the QC is done
#   on codon counts instead of cubar::check_cds() (same result, ~4x faster).
# COMPARISONS (gene_file=): gene_vs_host.csv (GC3s/ENC vs the host's BUSCOs: full length and
#   length-matched); codon_diff_test=TRUE adds cubar::codon_diff() plus RSCU (gene, host, difference,
#   distance) with BUSCO-based calibration; with >= 2 genes, group_tests=TRUE compares the HGT genes
#   with the BUSCO sets in aggregate and within species (group_summary.csv, species_comparison.csv,
#   group_tests.csv, group_values.csv, gc3s_groups.pdf). group_tests.csv also holds the controls on the
#   length-matched reference itself (full-length vs length-matched BUSCOs, paired by BUSCO: effect on the
#   mean, effect on the spread, and whether the shorter BUSCOs left out differ); per-gene details are in
#   length_control_by_gene.csv.
# REPLOT: replot=TRUE redraws figures and redoes the group/age tests from results_cache.rds (written by a
#   normal run) without reading the alignments; add age_file=, plot_format=, heatmap_order= etc. freely.
#
# USAGE
#   In RStudio: edit the settings below and source the file. From a terminal, any
#   setting can be overridden:
#     Rscript cubar_busco_loop.R diagnose=TRUE aln_dir=./aln      # look at the alignments first
#     Rscript cubar_busco_loop.R aln_dir=./aln cores=8 \
#         taxon_regex='(?i)^([a-z]+_sp_[a-z0-9]+|[a-z]+_[a-z]+)' \
#         gene_file=hgt_cds.fasta gene_host=Colocasiomyia_alocasiae
#   Requires: Biostrings, cubar (install.packages("cubar")), parallel (base R).
#
# NOTE ON ENC: cubar's get_enc() uses the improved Nc of Sun, Yang & Xia (2013).
# Its values are NOT the same as Wright's (1990) Nc that CodonW reports (here ~3-4
# units higher on average, correlation ~0.7 on test data). Do not mix the two:
# compare the gene with the BUSCOs using the same method. GC3s is identical.
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(cubar)
  library(parallel)
})

## ------------------------------ settings ------------------------------------
cfg <- list(
  aln_dir     = "./aln",
  aln_pattern = "\\.(fa|fasta|fas|fna|aln|afa)(\\.gz)?$",   # which files to read
  taxon_regex = "^(\\S+)",   # ONE capture group = taxon name taken from the FASTA header
  frame       = 0,           # offset of the first codon in the alignments (0, 1 or 2)
  gcid        = "1",         # NCBI genetic code id, e.g. "1" standard, "5" invertebrate mito
  min_codons  = 100,         # a BUSCO needs this many usable codons to count
  cores       = 4,           # parallel workers (mclapply; use 1 on Windows)
  out_dir     = "cubar_results",
  gap_mode    = "ungap",     # "ungap" (default) or "codon_columns"; see the header
  start_mode  = "first_atg", # "first_atg": gaps removed, then each sequence is read in frame
  #   from its FIRST "ATG"; "fixed_frame": read from base frame+1
  stop_handling = "fail",    # "fail": internal stop codons fail the sequence (reported);
  # "truncate": read from the ATG up to the first in-frame stop
  require_len_mod3 = TRUE,   # ungap mode: drop sequences whose length is not a multiple of 3
  diagnose    = FALSE,       # TRUE: inspect the alignments, print a report, and stop
  diagnose_max_files = 200,  # files sampled by diagnose
  only_hosts  = TRUE,        # with gene_file: process only the host taxa of the genes (MUCH faster;
  #   TRUE also means taxon_summary.csv etc. cover the hosts only)
  host_map    = "",          # optional TSV  gene_name<TAB>host_taxon  (beats gene_host and the regex)
  rscu_level  = "amino_acid", # RSCU comparison level: "amino_acid" or "subfam" (cubar's default)
  rscu_pseudo = 1,           # pseudo-count used by cubar::est_rscu()
  group_tests = TRUE,        # compare HGT genes with BUSCO sets: aggregate and within species
  age_file    = "",          # TSV with a header: gene_name, age, [host_taxon], [transfer_event]  (see header)
  replot      = FALSE,       # TRUE: redraw figures / redo the group + age tests from results_cache.rds
  #   (written by a normal run) WITHOUT re-reading the alignments
  replot_from = "",          # directory holding results_cache.rds (default: out_dir)
  share_heatmap = TRUE,      # heatmap of within-family codon shares (HGT gene minus host BUSCOs)
  heatmap_order = "auto",    # row order: "age", "cluster", "input"  ("auto": age if given, else cluster)
  heatmap_min_family = 3,    # amino acids seen fewer times than this in a gene are greyed out
  boot_n      = 10000,       # bootstrap resamples (over species) for the mean paired difference
  length_match = TRUE,       # gene vs host: also compare GC3s/ENC with host BUSCOs subsampled to
  #   the gene's length (needs a second pass over the alignments)
  plot_format = "pdf",       # GC3s plots: "pdf" (one file, a page per gene), "png" (a file per gene)
  #   or "none"
  codon_diff_test = FALSE,   # TRUE: also run cubar::codon_diff() for each gene vs its host's BUSCOs
  codon_diff_null = 500,     # max host BUSCOs used to calibrate that test (random sample)
  seed        = 1,           # random seed (subsampling in the codon_diff calibration)
  gene_file   = "hgt_cds.fasta",          # optional: FASTA of candidate HGT CDS(s), in frame
  gene_host   = ""           # optional: host taxon for every gene in gene_file; if empty,
  #   the host is taken from each gene header with taxon_regex
)
for (a in commandArgs(trailingOnly = TRUE)) {      # key=value overrides from the terminal
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  if (length(kv) >= 2 && kv[1] %in% names(cfg))
    cfg[[kv[1]]] <- type.convert(paste(kv[-1], collapse = "="), as.is = TRUE)
}
cfg$gcid <- as.character(cfg$gcid)
cfg$frame <- as.integer(cfg$frame)
cfg$gene_file <- as.character(cfg$gene_file)
cfg$gene_host <- as.character(cfg$gene_host)
cfg$host_map  <- as.character(cfg$host_map)
cfg$age_file  <- as.character(cfg$age_file)
cfg$heatmap_order <- as.character(cfg$heatmap_order)
if (!cfg$heatmap_order %in% c("auto", "age", "cluster", "input")) stop('heatmap_order must be "auto", "age", "cluster" or "input"')
cfg$rscu_level <- as.character(cfg$rscu_level)
if (!cfg$rscu_level %in% c("amino_acid", "subfam")) stop('rscu_level must be "amino_acid" or "subfam"')
if (!cfg$gap_mode %in% c("ungap", "codon_columns")) stop('gap_mode must be "ungap" or "codon_columns"')
if (!cfg$start_mode %in% c("first_atg", "fixed_frame")) stop('start_mode must be "first_atg" or "fixed_frame"')
if (!cfg$stop_handling %in% c("fail", "truncate")) stop('stop_handling must be "fail" or "truncate"')
if (cfg$start_mode == "first_atg" && cfg$gap_mode == "codon_columns")
  stop('start_mode="first_atg" needs gap_mode="ungap" (the ATG is searched in the ungapped sequence)')
## ---------------------------------------------------------------------------

cache <- NULL; cache_path <- NULL
if (isTRUE(cfg$replot)) {                           # load the cache first: it fixes the genetic code
  cache_path <- file.path(if (nzchar(cfg$replot_from)) cfg$replot_from else cfg$out_dir, "results_cache.rds")
  if (!file.exists(cache_path))
    stop("replot=TRUE needs ", cache_path, ", which a normal run with gene_file= writes. Run the script once first.")
  cache <- readRDS(cache_path)
  cfg$gcid <- as.character(cache$cfg$gcid)
}
ct    <- get_codon_table(gcid = cfg$gcid)
stops <- ct$codon[ct$aa_code == "*"]

norm_name <- function(x) {          # match names ignoring case and space/underscore differences
  tolower(gsub("^_+|_+$", "", gsub("[[:space:]_]+", "_", trimws(x))))
}

get_taxon <- function(hdr) {
  m <- regmatches(hdr, regexec(cfg$taxon_regex, hdr, perl = TRUE))
  vapply(seq_along(hdr), function(i) {
    if (length(m[[i]]) >= 2 && nzchar(m[[i]][2])) m[[i]][2]
    else strsplit(trimws(hdr[i]), "[[:space:]|]")[[1]][1]
  }, character(1))
}

codons_from <- function(s, frame = 0L) {            # all in-frame triplets of one string
  n <- nchar(s)
  if (n - frame < 3) return(character(0))
  st <- seq(1 + frame, n - 2, by = 3)
  toupper(substring(s, st, st + 2))
}
strip_terminal_stop <- function(cod) if (length(cod) && cod[length(cod)] %in% stops) cod[-length(cod)] else cod
acgt_only <- function(cod) cod[grepl("^[ACGT]{3}$", cod)]

# one aligned sequence -> clean in-frame codons (or the reason it cannot be used)
prep_sequence <- function(s, frame = cfg$frame, mode = cfg$gap_mode, start = cfg$start_mode) {
  s <- toupper(chartr("Uu", "Tt", s))
  fail <- function(reason, n = 0L, off = NA_integer_)
    list(cod = character(0), reason = reason, n_codons = as.integer(n), atg_offset = off)
  if (mode == "ungap") {
    s <- gsub("[-.]", "", s)                           # back to the original, ungapped sequence
    offset <- NA_integer_
    if (start == "first_atg") {
      a <- regexpr("ATG", s, fixed = TRUE)[1]
      if (a < 0) return(fail("no ATG found"))
      offset <- a - 1L
      s <- substring(s, a)
      frame <- 0L
    }
    n <- nchar(s) - frame
    if (n < 3) return(fail("too short", off = offset))
    cod <- codons_from(s, frame)                       # raw triplets (may contain N)
    if (cfg$stop_handling == "truncate") {
      i <- which(cod %in% stops)[1]
      if (!is.na(i)) cod <- cod[seq_len(i - 1)]        # ORF: ATG up to the first in-frame stop
    } else {
      if (cfg$require_len_mod3 && n %% 3 != 0)
        return(fail("length not a multiple of 3", n %/% 3L, offset))
      cod <- strip_terminal_stop(cod)
    }
    cod <- acgt_only(cod)
  } else {
    offset <- NA_integer_
    cod <- strip_terminal_stop(acgt_only(codons_from(s, frame)))
  }
  list(cod = cod, reason = NA_character_, n_codons = length(cod), atg_offset = offset)
}

# QC + metrics for a named vector of clean in-frame sequences. The QC is done on the codon
# counts: a sequence passes if it has no stop codon (terminal stops were already removed).
# This is equivalent to cubar::check_cds(check_start = FALSE, check_stop = FALSE, rm_start = FALSE,
# rm_stop = FALSE) on these sequences (their length is a multiple of 3 by construction) but
# check_cds() alone took ~70% of the run time.
run_cubar <- function(seqs_chr) {
  cf0    <- count_codons(DNAStringSet(seqs_chr))
  n_stop <- rowSums(cf0[, stops, drop = FALSE])
  pass   <- n_stop == 0 & rowSums(cf0) > 0
  out <- list(info = data.frame(taxon = rownames(cf0), n_codons = as.integer(rowSums(cf0)),
                                n_internal_stops = as.integer(n_stop), qc_pass = unname(pass),
                                stringsAsFactors = FALSE),
              cf = NULL, gc3s = NULL, enc = NULL)
  if (any(pass)) {
    cf <- cf0[pass, , drop = FALSE]
    out$cf   <- cf
    out$gc3s <- setNames(as.numeric(get_gc3s(cf, codon_table = ct)), rownames(cf))   # explicit names: for a
    out$enc  <- setNames(as.numeric(get_enc(cf, codon_table = ct)), rownames(cf))    # 1-row matrix cubar returns none
  }
  out
}

busco_id <- function(path) sub("(\\.(aln|fa|fasta|fas|fna|afa))+(\\.gz)?$", "", basename(path))

# HOST_SET / ONLY_HOSTS are set before the loop: HOST_SET = normalised host names of the genes
# (NULL without a gene file); with ONLY_HOSTS only those taxa are processed. Cleaned sequences of
# the host taxa are always returned ($hostseq) so that no second pass over the files is needed.
HOST_SET <- NULL; ONLY_HOSTS <- FALSE

process_file <- function(path) {
  # read without alphabet validation (readDNAStringSet silently strips non-DNA letters,
  # which would turn a protein alignment into meaningless nucleotides), then check it
  x <- tryCatch(readBStringSet(path), error = function(e) e)
  if (inherits(x, "error"))
    return(list(issue = data.frame(file = basename(path), problem = conditionMessage(x))))
  seqs <- as.character(x)
  if (!length(seqs) || any(nchar(seqs[seq_len(min(3, length(seqs)))]) == 0) ||
      mean(nchar(gsub("[^ACGTUNacgtun?-]", "", seqs[1])) / nchar(seqs[1])) < 0.9)
    return(list(issue = data.frame(file = basename(path),
                                   problem = "not a nucleotide alignment (or empty)")))
  taxon <- get_taxon(names(x))
  if (ONLY_HOSTS) {                               # skip every non-host taxon before any work
    keep <- norm_name(taxon) %in% HOST_SET
    if (!any(keep)) return(list(skip = TRUE))
    seqs <- seqs[keep]; taxon <- taxon[keep]
  }
  prep   <- lapply(seqs, prep_sequence)
  reason <- vapply(prep, function(p) p$reason, character(1))
  ok     <- is.na(reason)
  id     <- busco_id(path)
  off    <- vapply(prep, function(p) as.integer(p$atg_offset), integer(1))
  cols   <- c("busco", "taxon", "n_codons", "n_internal_stops", "qc_pass", "usable",
              "gc3s", "enc", "reason", "atg_offset")
  
  early <- NULL                      # taxa lost before cubar (length / too short / no codons)
  if (any(!ok)) {
    early <- data.frame(taxon = taxon[!ok], reason = reason[!ok],
                        n_codons = vapply(prep[!ok], function(p) as.integer(p$n_codons), 1L),
                        atg_offset = off[!ok], stringsAsFactors = FALSE)
    early <- early[!(early$taxon %in% taxon[ok]) & !duplicated(early$taxon), , drop = FALSE]
  }
  info <- NULL; pooled <- NULL; hostseq <- NULL
  if (any(ok)) {
    merged <- vapply(split(lapply(prep[ok], function(p) p$cod), taxon[ok]),
                     function(l) paste(unlist(l), collapse = ""), character(1))
    lost <- setdiff(unique(taxon[ok]), names(merged)[nchar(merged) >= 3])
    if (length(lost))
      early <- rbind(early, data.frame(taxon = lost, reason = "no usable codons (all contain gaps/N)",
                                       n_codons = 0L, atg_offset = NA_integer_,
                                       stringsAsFactors = FALSE))
    merged <- merged[nchar(merged) >= 3]
    if (length(merged)) {
      r <- run_cubar(merged)
      info <- r$info
      info$busco <- id
      info$gc3s <- NA_real_
      info$enc  <- NA_real_
      if (!is.null(r$cf)) {
        i <- match(rownames(r$cf), info$taxon)
        info$gc3s[i] <- r$gc3s[rownames(r$cf)]
        info$enc[i]  <- r$enc[rownames(r$cf)]
      }
      info$atg_offset <- off[ok][match(info$taxon, taxon[ok])]
      info$usable <- info$qc_pass & info$n_codons >= cfg$min_codons
      info$reason <- ifelse(info$qc_pass, NA_character_,
                            ifelse(info$n_internal_stops > 0, "internal stop codon(s)", "failed QC"))
      if (!is.null(r$cf) && any(info$usable)) {   # codon counts of usable sequences, for pooling
        ok_t <- rownames(r$cf)[rownames(r$cf) %in% info$taxon[info$usable]]
        pooled <- r$cf[ok_t, , drop = FALSE]
      }
      if (!is.null(HOST_SET)) {                   # keep the cleaned sequences of the host taxa
        hs <- info$taxon[info$usable & norm_name(info$taxon) %in% HOST_SET]
        if (length(hs))
          hostseq <- data.frame(busco = id, taxon_norm = norm_name(hs), seq = unname(merged[hs]),
                                stringsAsFactors = FALSE)
      }
      info <- info[, cols]
    }
  }
  if (!is.null(early) && nrow(early)) {
    e <- data.frame(busco = id, taxon = early$taxon, n_codons = early$n_codons,
                    n_internal_stops = NA_integer_, qc_pass = FALSE, usable = FALSE,
                    gc3s = NA_real_, enc = NA_real_, reason = early$reason,
                    atg_offset = early$atg_offset, stringsAsFactors = FALSE)
    info <- if (is.null(info)) e else rbind(info, e)
  }
  if (is.null(info))
    return(list(issue = data.frame(file = basename(path), problem = "no usable sequences")))
  list(info = info, pooled = pooled, hostseq = hostseq)
}

process_chunk <- function(paths) {  # several files, with per-taxon codon counts summed
  res <- lapply(paths, process_file)
  info   <- do.call(rbind, lapply(res, `[[`, "info"))
  issues <- do.call(rbind, lapply(res, `[[`, "issue"))
  hostseq <- do.call(rbind, lapply(res, `[[`, "hostseq"))
  pl <- Filter(Negate(is.null), lapply(res, `[[`, "pooled"))
  pooled <- if (length(pl)) {
    m <- do.call(rbind, pl); rowsum(m, group = rownames(m))
  } else NULL
  list(info = info, issues = issues, pooled = pooled, hostseq = hostseq)
}

two_sided_p <- function(obs, null) {
  n <- length(null)
  min(1, 2 * min((1 + sum(null <= obs)) / (1 + n), (1 + sum(null >= obs)) / (1 + n)))
}

# ============================ diagnose the alignments ==========================
# Answers: are the gaps codon-aligned? is the frame right? which gap_mode is safe?
diagnose_alignments <- function() {
  files <- sort(list.files(cfg$aln_dir, pattern = cfg$aln_pattern, full.names = TRUE))
  if (!length(files)) stop("No alignment files found in ", cfg$aln_dir)
  set.seed(1)
  if (length(files) > cfg$diagnose_max_files)
    files <- sort(sample(files, cfg$diagnose_max_files))
  f <- cfg$frame
  internal_stop <- function(cod) any(strip_terminal_stop(cod) %in% stops)
  # does every gap run before the last base keep the reading frame? (cumulative gaps == frame mod 3)
  in_register <- function(s) {
    s2 <- sub("-+$", "", s)
    m  <- gregexpr("-+", s2)[[1]]
    if (m[1] == -1) return(f == 0)
    all(cumsum(attr(m, "match.length")) %% 3 == f)
  }
  rows <- lapply(files, function(p) {
    x <- tryCatch(readBStringSet(p), error = function(e) NULL)
    if (is.null(x)) return(NULL)
    s <- toupper(chartr("Uu", "Tt", as.character(x)))
    if (!length(s) || mean(nchar(gsub("[^ACGTN?-]", "", s[1])) / nchar(s[1])) < 0.9) return(NULL)
    do.call(rbind, lapply(s, function(z) {
      u <- gsub("[-.]", "", z)
      a <- regexpr("ATG", u, fixed = TRUE)[1]               # first ATG of the ungapped sequence
      ua <- if (a > 0) substring(u, a) else ""
      data.frame(
        has_atg       = a > 0,
        atg_offset    = if (a > 0) a - 1L else NA_integer_,
        atg_len_ok    = a > 0 && nchar(ua) %% 3 == 0,
        atg_stop      = a > 0 && internal_stop(codons_from(ua, 0L)),
        has_gap       = grepl("-", z, fixed = TRUE),
        has_N         = grepl("[^ACGT-]", z),
        in_register   = in_register(z),
        ungap_len_ok  = (nchar(u) - f) %% 3 == 0,
        ungap_stop_f0 = internal_stop(codons_from(u, 0L)),
        ungap_stop_f1 = internal_stop(codons_from(u, 1L)),
        ungap_stop_f2 = internal_stop(codons_from(u, 2L)),
        colcol_stop   = internal_stop(acgt_only(codons_from(z, f))))
    }))
  })
  d <- do.call(rbind, rows)
  if (is.null(d) || !nrow(d)) stop("No readable nucleotide alignments found.")
  pc <- function(v) round(100 * mean(v), 1)
  rep <- data.frame(
    check = c("sequences examined",
              "sequences containing gaps (%)",
              "sequences containing N / other ambiguity codes (%)",
              sprintf("gap runs keep the frame (codon-aligned) with frame=%d (%%)", f),
              sprintf("ungap mode: length is a multiple of 3 after offset %d (%%)", f),
              "ungap mode: >= 1 internal stop codon, frame 0 (%)",
              "ungap mode: >= 1 internal stop codon, frame 1 (%)",
              "ungap mode: >= 1 internal stop codon, frame 2 (%)",
              sprintf("codon_columns mode: >= 1 internal stop codon, frame=%d (%%)", f),
              "first-ATG start: sequences containing an ATG (%)",
              "first-ATG start: first ATG is the first base (%)",
              "first-ATG start: median bases upstream of the ATG (when > 0)",
              "first-ATG start: length from the ATG is a multiple of 3 (%)",
              "first-ATG start: >= 1 internal stop codon, in frame from the ATG (%)"),
    value = c(nrow(d), pc(d$has_gap), pc(d$has_N), pc(d$in_register), pc(d$ungap_len_ok),
              pc(d$ungap_stop_f0), pc(d$ungap_stop_f1), pc(d$ungap_stop_f2), pc(d$colcol_stop),
              pc(d$has_atg), pc(d$has_atg & d$atg_offset %in% 0L),
              if (any(d$atg_offset > 0, na.rm = TRUE)) median(d$atg_offset[d$atg_offset > 0], na.rm = TRUE) else 0,
              pc(d$atg_len_ok[d$has_atg]), pc(d$atg_stop[d$has_atg])))
  cat(sprintf("\n[diagnose] %d alignment file(s) sampled, genetic code %s\n\n", length(files), cfg$gcid))
  print(rep, row.names = FALSE, right = FALSE)
  dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
  write.csv(rep, file.path(cfg$out_dir, "diagnose_summary.csv"), row.names = FALSE)
  cat("\nInterpretation:\n")
  reg <- mean(d$in_register)
  if (reg >= 0.99) {
    cat("  * Gaps keep the frame: the alignments look codon-aligned. Both gap modes should agree;\n",
        "    'ungap' is still the safe default.\n", sep = "")
  } else {
    cat(sprintf(paste0("  * Only %.0f%% of sequences keep the frame across their gaps: the alignments are not\n",
                       "    codon-aligned. Use gap_mode=\"ungap\". 'codon_columns' would read frame-shifted codons.\n"),
                100 * reg))
  }
  st <- c(mean(d$ungap_stop_f0), mean(d$ungap_stop_f1), mean(d$ungap_stop_f2))
  best <- which.min(st) - 1L
  if (best != f && st[best + 1] < 0.5 * st[f + 1])
    cat(sprintf("  * Frame %d has far fewer internal stops than frame %d: try frame=%d.\n", best, f, best))
  if (min(st) > 0.2)
    cat("  * Over 20% of sequences have an internal stop in every frame: some sequences may not be\n",
        "    in-frame CDS, or the genetic code (gcid) may be wrong.\n", sep = "")
  if (any(d$has_atg)) {
    stp <- mean(d$atg_stop[d$has_atg])
    if (stp > 0.10)
      cat(sprintf(paste0("  * %.0f%% of sequences have an internal stop when read in frame from their first ATG.\n",
                         "    Either the first ATG is often not the real start (wrong frame / 5' UTR), or the\n",
                         "    sequence continues past its stop codon: in that case try stop_handling=\"truncate\".\n"),
                  100 * stp))
    if (mean(!d$has_atg) > 0.05)
      cat(sprintf("  * %.0f%% of sequences contain no ATG at all (start_mode=\"first_atg\" cannot use them).\n",
                  100 * mean(!d$has_atg)))
  }
  if (mean(d$ungap_len_ok) < 0.9)
    cat(sprintf(paste0("  * %.0f%% of ungapped sequences are not a multiple of 3 long; with require_len_mod3=TRUE\n",
                       "    they are dropped. Set require_len_mod3=FALSE to keep them (trailing bases ignored).\n"),
                100 * (1 - mean(d$ungap_len_ok))))
  invisible(rep)
}

# ---------------------------------------------------------------------------------------
# Reads a tab-separated file with an optional header row. Columns are recognised by their header
# (age / host or taxon or species / event or transfer or clade); without a header the order is
# name, age-or-host, [transfer_event].
read_cols <- function(path) {
  if (!file.exists(path)) stop("file not found: ", path)
  d <- read.delim(path, header = FALSE, sep = "\t", quote = "", comment.char = "#",
                  stringsAsFactors = FALSE, fill = TRUE, colClasses = "character")
  d[] <- lapply(d, trimws)
  d
}
header_info <- function(d) {                        # -> list(has_header, names) ; column 1 is never searched
  cn <- tolower(unlist(d[1, ])); cn[1] <- ""
  has <- any(grepl("^(age|host|taxon|species|event|transfer|clade|mya|time)", cn[-1]))
  list(has_header = has, names = if (has) cn else rep("", length(cn)))
}
find_col <- function(cn, pat, default = NA_integer_) { i <- grep(pat, cn, perl = TRUE); if (length(i)) i[1] else default }

# ---------------------------------------------------------------------------------------
# helper: which host taxon does each gene belong to?
#   host_map > gene_host > the 'host' column of age_file > taxon_regex on the header
#   (leading underscores/spaces are removed from a gene header before the regex is applied)
ages_tbl <- NULL                                     # set when age_file is given (see read_ages)
resolve_hosts <- function(hdr) {
  hm <- NULL
  if (nzchar(cfg$host_map)) {
    d <- read_cols(cfg$host_map)
    if (ncol(d) < 2) stop("host_map needs at least two tab-separated columns: gene_name<TAB>host_taxon")
    hi <- header_info(d)
    hc <- find_col(hi$names, "host|species|taxon", 2L)
    if (hi$has_header) d <- d[-1, , drop = FALSE]
    hm <- setNames(d[[hc]], norm_name(d[[1]]))
  }
  ah <- NULL
  if (is.null(hm) && !nzchar(cfg$gene_host) && !is.null(ages_tbl) && any(!is.na(ages_tbl$host)))
    ah <- setNames(ages_tbl$host[!is.na(ages_tbl$host)], ages_tbl$key[!is.na(ages_tbl$host)])
  vapply(hdr, function(h) {
    k <- c(norm_name(h), norm_name(strsplit(trimws(h), "[[:space:]]")[[1]][1]))
    if (!is.null(hm)) { kk <- k[k %in% names(hm)]; if (length(kk)) return(unname(hm[kk[1]])) }
    if (nzchar(cfg$gene_host)) return(cfg$gene_host)
    if (!is.null(ah)) { kk <- k[k %in% names(ah)]; if (length(kk)) return(unname(ah[kk[1]])) }
    get_taxon(sub("^[_[:space:]]+", "", h))
  }, character(1), USE.NAMES = FALSE)
}

# A candidate gene is ALWAYS analysed: read from its first base, only complete codons are used
# (a trailing 1-2 bases are ignored), a terminal stop is dropped, internal stop codons and codons
# with N are not counted but are reported.
prep_gene <- function(s) {
  s <- gsub("[-.[:space:]]", "", toupper(chartr("Uu", "Tt", s)))
  cod <- codons_from(s, 0L)
  if (length(cod) && cod[length(cod)] %in% stops) cod <- cod[-length(cod)]
  clean <- grepl("^[ACGT]{3}$", cod)
  isstop <- cod %in% stops
  keep <- cod[clean & !isstop]
  list(seq = paste(keep, collapse = ""), n_codons = length(keep), length_nt = nchar(s),
       trailing = nchar(s) %% 3L, n_internal_stops = sum(isstop & clean),
       n_ambiguous = sum(!clean))
}

if (isTRUE(cfg$diagnose)) {
  diagnose_alignments()
} else {
  # ============== host BUSCO sequences, subsampling, summary helpers ================
  syn_aa     <- names(which(table(ct$aa_code[ct$aa_code != "*"]) > 1))
  syn_codons <- ct$codon[ct$aa_code %in% syn_aa]      # codons of amino acids with > 1 codon (GC3s set)
  
  wilson <- function(k, n, z = 1.96) {                # 95% Wilson interval for a proportion
    if (n == 0) return(c(NA_real_, NA_real_))
    p <- k / n; d <- 1 + z^2 / n
    ctr <- (p + z^2 / (2 * n)) / d
    h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
    c(ctr - h, ctr + h)
  }
  
  summarise_null <- function(obs, null, prefix) {
    null <- null[is.finite(null)]
    keys <- c("mean", "sd", "z", "pctile", "p")
    if (length(null) < 10 || !is.finite(obs)) {
      out <- as.list(rep(NA_real_, length(keys))); names(out) <- paste0(prefix, "_", keys)
      return(out)
    }
    out <- list(mean(null), sd(null), (obs - mean(null)) / sd(null), 100 * mean(null <= obs),
                two_sided_p(obs, null))
    names(out) <- paste0(prefix, "_", keys)
    out
  }
  
  host_sequences <- function(host) {                  # cleaned CDS of the host's usable BUSCOs (from the first pass)
    if (is.null(host_seq_tbl)) return(character(0))
    t <- host_seq_tbl[host_seq_tbl$taxon_norm == norm_name(host), ]
    setNames(t$seq, t$busco)
  }
  host_cf_cache <- new.env()
  host_counts <- function(host) {                     # per-BUSCO codon counts (rows) of the host
    key <- norm_name(host)
    if (is.null(host_cf_cache[[key]])) host_cf_cache[[key]] <- count_codons(DNAStringSet(host_sequences(host)))
    host_cf_cache[[key]]
  }
  
  # n random codons of a CDS (without replacement), order preserved
  subsample_codons <- function(s, n) {
    st <- seq(1, nchar(s) - 2, by = 3)
    pick <- st[sort(sample.int(length(st), n))]
    paste0(substring(s, pick, pick + 2), collapse = "")
  }
  
  # GC3s and ENC of host BUSCOs subsampled to the gene's number of codons
  lm_metrics <- function(N, host_name) {
    hs <- host_sequences(host_name)
    elig <- names(hs)[nchar(hs) %/% 3 >= N]
    if (length(elig) < 10) return(list(n = length(elig), N = N, gc3s = numeric(0), enc = numeric(0)))
    subs <- vapply(hs[elig], subsample_codons, character(1), n = N)
    cf <- count_codons(DNAStringSet(subs))
    list(n = length(elig), N = N, gc3s = unname(get_gc3s(cf, codon_table = ct)),
         enc = unname(get_enc(cf, codon_table = ct)), cf = cf)   # cf: rows = subsampled BUSCOs
  }
  
  # ============ within-family codon shares, share distance, heatmap, age analysis ==========
  # share = the percentage of an amino acid's codons that use a given codon (what RSCU re-expresses,
  # without its pseudo-count or family-size scaling). Only amino acids with > 1 codon are used.
  fam_syn <- ct$aa_code[match(syn_codons, ct$codon)]
  aa_name <- ct$amino_acid[match(syn_codons, ct$codon)]
  Fmat    <- vapply(unique(fam_syn), function(a) as.numeric(fam_syn == a), numeric(length(syn_codons)))
  
  fam_totals <- function(cnt) {                       # rows x syn_codons: codons of the same amino acid
    x <- cnt[, syn_codons, drop = FALSE]
    (x %*% Fmat) %*% t(Fmat)
  }
  shares_from_counts <- function(cnt) {               # rows x syn_codons shares (NA: amino acid absent)
    tot <- fam_totals(cnt)
    s <- cnt[, syn_codons, drop = FALSE] / tot
    s[tot == 0] <- NA_real_
    s
  }
  # Share distance: the average (over the codons of set 1, i.e. weighted by its amino-acid counts) of
  # 0.5 * sum |share1 - share2| within each amino acid = the fraction of codons that would have to be
  # swapped for synonymous ones to turn set 1 into set 2's usage. 0 = identical synonymous usage.
  share_distance <- function(cnt1, cnt2) {
    d <- abs(shares_from_counts(cnt1) - shares_from_counts(cnt2)); d[is.na(d)] <- 0
    rowSums(0.5 * d * fam_totals(cnt1)) / rowSums(cnt1[, syn_codons, drop = FALSE])
  }
  qcol <- function(m, p) apply(m, 2, function(v) {
    v <- v[!is.na(v)]; if (length(v) >= 10) unname(quantile(v, p)) else NA_real_ })
  
  # ---- heatmap: rows = HGT genes, columns = codons grouped by amino acid ----------------------
  share_heatmap <- function(pd) {
    n <- length(pd); k <- length(syn_codons)
    co <- order(aa_name, syn_codons)                              # column order
    gene_m <- t(vapply(pd, function(d) d$share_gene, numeric(k)))[, co, drop = FALSE]
    host_m <- t(vapply(pd, function(d) d$share_host, numeric(k)))[, co, drop = FALSE]
    lo_m   <- t(vapply(pd, function(d) d$share_lo,   numeric(k)))[, co, drop = FALSE]
    hi_m   <- t(vapply(pd, function(d) d$share_hi,   numeric(k)))[, co, drop = FALSE]
    fam_m  <- t(vapply(pd, function(d) d$fam_n,      numeric(k)))[, co, drop = FALSE]
    delta  <- gene_m - host_m
    delta[fam_m < cfg$heatmap_min_family] <- NA                    # too few codons of that amino acid
    outside <- (gene_m < lo_m | gene_m > hi_m) & !is.na(delta); outside[is.na(outside)] <- FALSE
    ages <- vapply(pd, function(d) if (is.null(d$age)) NA_real_ else d$age, numeric(1))
    mode <- cfg$heatmap_order
    if (mode == "auto") mode <- if (sum(is.finite(ages)) >= 2) "age" else if (n >= 3) "cluster" else "input"
    ord <- seq_len(n)
    if (mode == "age") ord <- order(ages, na.last = TRUE)
    if (mode == "cluster" && n >= 3) { m0 <- delta; m0[is.na(m0)] <- 0; ord <- hclust(dist(m0))$order }
    hosts <- vapply(pd, function(d) d$host, ""); genes <- vapply(pd, function(d) d$gene, "")
    lab <- ifelse(duplicated(hosts) | duplicated(hosts, fromLast = TRUE), paste(hosts, genes), hosts)
    if (any(is.finite(ages))) lab <- ifelse(is.finite(ages), sprintf("%s  [%s]", lab, format(ages, digits = 3, trim = TRUE)), lab)
    mm <- delta[ord, , drop = FALSE]; oo <- outside[ord, , drop = FALSE]; lab <- lab[ord]
    aa_o <- aa_name[co]; cod_o <- syn_codons[co]; third <- substr(cod_o, 3, 3)
    
    zmax <- max(0.15, as.numeric(quantile(abs(mm), 0.99, na.rm = TRUE)))
    pal <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
    cex_row <- max(0.35, min(0.9, 28 / n))
    op <- par(mar = c(6.5, max(6, 0.5 * max(nchar(lab)) * cex_row), 3.5, 7)); on.exit(par(op))
    z <- pmax(pmin(t(mm[n:1, , drop = FALSE]), zmax), -zmax)
    image(1:k, 1:n, z, col = pal, zlim = c(-zmax, zmax), axes = FALSE, xlab = "", ylab = "")
    na <- which(is.na(t(mm[n:1, , drop = FALSE])), arr.ind = TRUE)
    if (nrow(na)) rect(na[, 1] - 0.5, na[, 2] - 0.5, na[, 1] + 0.5, na[, 2] + 0.5, col = "grey85", border = NA)
    dd <- which(t(oo[n:1, , drop = FALSE]), arr.ind = TRUE)
    if (nrow(dd)) points(dd[, 1], dd[, 2], pch = 19, cex = max(0.3, min(0.9, 12 / n)))
    blk <- table(factor(aa_o, levels = unique(aa_o))); b <- cumsum(blk)
    abline(v = b[-length(b)] + 0.5, col = "grey35", lwd = 0.6)
    box()
    usr <- par("usr"); pin <- par("pin")
    iy <- function(inch) inch * (usr[4] - usr[3]) / pin[2]
    ix <- function(inch) inch * (usr[2] - usr[1]) / pin[1]
    par(xpd = NA)
    text(b - blk / 2 + 0.5, usr[4] + iy(0.09), labels = names(blk), cex = 0.7)
    bcol <- c(A = "#1B9E77", C = "#377EB8", G = "#E6AB02", T = "#D95F02")
    rect(1:k - 0.5, usr[3] - iy(0.16), 1:k + 0.5, usr[3] - iy(0.06), col = bcol[third], border = "white", lwd = 0.5)
    text(1:k, usr[3] - iy(0.2), labels = cod_o, srt = 90, adj = c(1, 0.5), cex = 0.55)
    axis(2, at = n:1, labels = lab, las = 1, cex.axis = cex_row, tick = FALSE, line = -0.5)
    # colour key and legends (right margin)
    kx <- usr[2] + ix(0.25)
    rasterImage(as.raster(matrix(rev(pal), ncol = 1)), kx, usr[4] - iy(1.6), kx + ix(0.18), usr[4] - iy(0.3))
    text(kx + ix(0.24), usr[4] - iy(c(0.3, 0.95, 1.6)), labels = sprintf("%+.2f", c(zmax, 0, -zmax)), adj = 0, cex = 0.65)
    text(kx, usr[4] - iy(0.12), "gene share minus\nBUSCO share", adj = c(0, 0), cex = 0.65)
    legend(kx, usr[4] - iy(2.0), legend = names(bcol), fill = bcol, title = "3rd base", bty = "n", cex = 0.65, xjust = 0)
    points(kx + ix(0.05), usr[4] - iy(3.3), pch = 19, cex = 0.6); text(kx + ix(0.12), usr[4] - iy(3.3), "outside 95% range\nof length-matched\nsingle BUSCOs", adj = c(0, 0.5), cex = 0.55)
    rect(kx, usr[4] - iy(4.2), kx + ix(0.08), usr[4] - iy(4.0), col = "grey85", border = NA)
    text(kx + ix(0.12), usr[4] - iy(4.1), sprintf("amino acid seen\n< %d times in gene", cfg$heatmap_min_family), adj = c(0, 0.5), cex = 0.55)
    title(main = "Within-family codon share: HGT gene minus host BUSCOs", line = 2.3, cex.main = 0.95)
    par(xpd = FALSE)
    long <- do.call(rbind, lapply(seq_len(n), function(i) data.frame(
      gene = genes[ord][i], host = hosts[ord][i], age = ages[ord][i], codon = cod_o, amino_acid = aa_o,
      gene_share = gene_m[ord[i], ], host_share = host_m[ord[i], ], delta_share = delta[ord[i], ],
      null_low = lo_m[ord[i], ], null_high = hi_m[ord[i], ], outside_range = outside[ord[i], ],
      gene_family_codons = fam_m[ord[i], ], stringsAsFactors = FALSE)))
    invisible(long)
  }
  
  # ---- ages: TSV  gene_or_species <TAB> age [<TAB> transfer_event] ---------------------------------
  read_ages <- function(path) {
    d <- read_cols(path)
    if (ncol(d) < 2) stop("age_file needs at least two tab-separated columns: gene_name<TAB>age")
    hi <- header_info(d); cn <- hi$names
    c_age   <- find_col(cn, "age|mya|^ma$|time", 2L)
    c_host  <- find_col(cn, "host|species|taxon")
    c_event <- find_col(cn, "event|clade|group|transfer(?!.*age)", if (!hi$has_header && ncol(d) >= 3) 3L else NA_integer_)
    if (hi$has_header) d <- d[-1, , drop = FALSE]
    age <- suppressWarnings(as.numeric(d[[c_age]])); keep <- is.finite(age)
    col_or_na <- function(i) { v <- if (is.na(i)) rep(NA_character_, nrow(d)) else d[[i]]; v[!nzchar(v)] <- NA_character_; v }
    out <- data.frame(name = d[[1]][keep], key = norm_name(d[[1]][keep]), age = age[keep],
                      host = col_or_na(c_host)[keep], event = col_or_na(c_event)[keep], stringsAsFactors = FALSE)
    cat(sprintf("[info] age_file: %d aged entr%s; columns used: age = %s%s%s\n", nrow(out), if (nrow(out) == 1) "y" else "ies",
                if (hi$has_header) cn[c_age] else "column 2",
                if (!is.na(c_host)) paste0(", host = ", cn[c_host]) else "",
                if (!is.na(c_event)) paste0(", transfer event = ", if (hi$has_header) cn[c_event] else "column 3") else ""))
    out
  }
  match_age <- function(gene, host, ages_tbl) {
    none <- list(age = NA_real_, event = NA_character_, key = NA_character_)
    if (is.null(ages_tbl)) return(none)
    k <- c(norm_name(gene), norm_name(strsplit(trimws(gene), "[[:space:]]")[[1]][1]), norm_name(host))
    i <- match(k, ages_tbl$key); i <- i[!is.na(i)]
    if (!length(i)) return(none)
    list(age = ages_tbl$age[i[1]], event = ages_tbl$event[i[1]], key = ages_tbl$key[i[1]])
  }
  
  # metrics of divergence from the host, per gene (length-matched where available)
  age_metric_table <- function(gv) {
    pick <- function(a, b) { if (is.null(a)) return(b); ifelse(is.finite(a), a, b) }
    col  <- function(nm) if (nm %in% names(gv)) gv[[nm]] else rep(NA_real_, nrow(gv))
    gc3_ref <- pick(col("lm_gc3s_mean"), col("gc3s_host_mean")); gc3_z <- pick(col("lm_gc3s_z"), col("gc3s_z"))
    enc_ref <- pick(col("lm_enc_mean"),  col("enc_host_mean"));  enc_z <- pick(col("lm_enc_z"),  col("enc_z"))
    data.frame(gene = gv$gene, host = gv$host, age = col("age"), event = if ("transfer_event" %in% names(gv)) gv$transfer_event else NA_character_,
               gc3s_delta = gv$gc3s_gene - gc3_ref, gc3s_abs_delta = abs(gv$gc3s_gene - gc3_ref), gc3s_abs_z = abs(gc3_z),
               enc_abs_delta = abs(gv$enc_gene - enc_ref), enc_abs_z = abs(enc_z),
               share_distance_excess = col("share_distance_excess"), share_distance_z = col("share_distance_z"),
               stringsAsFactors = FALSE)
  }
  
  age_test <- function(d, metric) {
    ok <- is.finite(d$age) & is.finite(d[[metric]]); x <- d$age[ok]; y <- d[[metric]][ok]; n <- length(x)
    o <- data.frame(metric = metric, n = n, spearman_rho = NA_real_, spearman_p = NA_real_,
                    slope_per_age_unit = NA_real_, slope_ci_low = NA_real_, slope_ci_high = NA_real_, slope_p = NA_real_,
                    value_at_age0 = NA_real_, value_at_age0_ci_low = NA_real_, value_at_age0_ci_high = NA_real_)
    if (n >= 4 && length(unique(x)) >= 3 && length(unique(y)) >= 3) {
      s <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
      o$spearman_rho <- unname(s$estimate); o$spearman_p <- s$p.value
      f <- lm(y ~ x); sm <- summary(f)$coefficients; ci <- confint(f)
      o[c("slope_per_age_unit", "slope_ci_low", "slope_ci_high", "slope_p")] <- c(sm[2, 1], ci[2, 1], ci[2, 2], sm[2, 4])
      o[c("value_at_age0", "value_at_age0_ci_low", "value_at_age0_ci_high")] <- c(sm[1, 1], ci[1, 1], ci[1, 2])
    }
    o
  }
  
  age_analysis <- function(gv) {
    d <- age_metric_table(gv)
    d <- d[is.finite(d$age), , drop = FALSE]
    if (nrow(d) < 4) {
      cat(sprintf("[note] age analysis needs >= 4 genes with an age and a host baseline (found %d); skipped\n", nrow(d)))
      return(invisible(NULL))
    }
    unit <- "gene"
    if (any(!is.na(d$event))) {                        # genes sharing a transfer event are not independent
      ev <- ifelse(is.na(d$event), paste0("single_", seq_len(nrow(d))), d$event)
      num <- setdiff(names(d), c("gene", "host", "event"))
      agg <- aggregate(d[num], by = list(event = ev), FUN = function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE))
      agg$n_genes <- as.integer(table(ev)[agg$event])
      write.csv(d, file.path(cfg$out_dir, "age_data_genes.csv"), row.names = FALSE)
      d <- agg; unit <- "transfer event (metrics averaged over its genes)"
    }
    write.csv(d, file.path(cfg$out_dir, "age_data.csv"), row.names = FALSE)
    mets <- c("gc3s_abs_delta", "gc3s_abs_z", "enc_abs_delta", "share_distance_excess", "share_distance_z", "gc3s_delta")
    tests <- do.call(rbind, lapply(mets, function(m) age_test(d, m)))
    tests$unit <- unit
    tests$expected_if_ameliorating <- ifelse(tests$metric == "gc3s_delta", "toward 0 (sign depends on the initial bias)", "negative")
    write.csv(tests, file.path(cfg$out_dir, "age_tests.csv"), row.names = FALSE)
    cat(sprintf("\nAge vs divergence from the host (unit = %s, n = %d):\n", unit, nrow(d)))
    print(tests[, c("metric", "n", "spearman_rho", "spearman_p", "slope_per_age_unit", "slope_ci_low", "slope_ci_high", "value_at_age0")],
          row.names = FALSE, digits = 3)
    cat("(Amelioration predicts NEGATIVE correlations for the absolute / distance metrics. 'value_at_age0' is the fitted\n divergence at age 0, i.e. at the time of transfer.)\n")
    if (cfg$plot_format %in% c("pdf", "png")) {
      draw <- function() {
        par(mfrow = c(2, 2), mar = c(4.2, 4.5, 3, 1))
        for (m in c("gc3s_abs_delta", "enc_abs_delta", "share_distance_excess", "gc3s_delta")) {
          ok <- is.finite(d$age) & is.finite(d[[m]])
          if (!any(ok)) {                                  # e.g. share distance needs length_match=TRUE
            plot.new(); title(main = m, cex.main = 0.9); text(0.5, 0.5, "not available (needs length_match=TRUE)", cex = 0.8)
            next
          }
          plot(d$age[ok], d[[m]][ok], pch = 19, col = "firebrick", xlab = "age of transfer", ylab = m, main = m, cex.main = 0.9)
          t <- tests[tests$metric == m, ]
          if (is.finite(t$slope_per_age_unit)) abline(a = t$value_at_age0, b = t$slope_per_age_unit, col = "grey40", lty = 2)
          if (m != "gc3s_delta") abline(h = 0, col = "grey80")
          mtext(sprintf("n=%d  Spearman rho=%.2f, p=%.3g", t$n, t$spearman_rho, t$spearman_p), side = 3, line = 0, cex = 0.6)
        }
      }
      if (cfg$plot_format == "pdf") { pdf(file.path(cfg$out_dir, "age_vs_divergence.pdf"), width = 8, height = 7); draw(); invisible(dev.off()) }
      else { png(file.path(cfg$out_dir, "age_vs_divergence.png"), width = 1600, height = 1400, res = 200); draw(); invisible(dev.off()) }
    }
    invisible(tests)
  }
  
  plot_gc3s <- function(pd) {
    xr <- range(c(pd$full, pd$lm, pd$ci, pd$obs), na.rm = TRUE) + c(-0.02, 0.02)
    h  <- hist(pd$full, breaks = 25, plot = FALSE)
    ymax <- max(h$density, if (length(pd$lm) > 1) max(density(pd$lm)$y) else 0) * 1.2
    hist(pd$full, breaks = 25, freq = FALSE, col = "grey80", border = "grey55", xlim = xr,
         ylim = c(0, ymax), main = sprintf("%s  vs  %s BUSCOs", pd$gene, pd$host), xlab = "GC3s")
    if (length(pd$lm) > 1) lines(density(pd$lm), col = "steelblue", lwd = 2)
    abline(v = pd$obs, col = "red", lwd = 2)
    arrows(pd$ci[1], ymax * 0.93, pd$ci[2], ymax * 0.93, code = 3, angle = 90, length = 0.04, col = "red")
    legend("topright", bty = "n", cex = 0.8, lwd = c(NA, 2, 2), pch = c(15, NA, NA),
           col = c("grey80", "steelblue", "red"),
           legend = c(sprintf("host BUSCOs, full length (n=%d)", length(pd$full)),
                      sprintf("host BUSCOs subsampled to %d codons (n=%d)", pd$N, length(pd$lm)),
                      "gene (95% CI)"))
  }
  
  # ======================= codon_diff + RSCU: gene vs host BUSCOs ==================
  # cubar::codon_diff(seqs1, seqs2) tests every codon for a difference in usage between two sets
  # of CDSs: against all other codons (global_*), against the synonymous codons of the same amino
  # acid (fam_*), and against synonymous codons sharing the first two bases (subfam_*); odds ratio
  # > 1 = codon used MORE in the gene than in the host BUSCOs. It does not output RSCU, but the
  # fam_* test compares the same quantity (a codon's share among its synonymous codons; RSCU =
  # share x number of synonymous codons). RSCU of the gene and of the pooled host BUSCOs, and their
  # difference, are therefore added here. The p-values of codon_diff treat all codons as independent
  # draws and ignore BUSCO-to-BUSCO variation, so they are optimistic for a single gene; the
  # calibration repeats the comparison for host BUSCOs (each subsampled to the gene's length and
  # compared with the remaining BUSCOs) to show what ordinary variation looks like.
  rscu_vec <- function(counts) {                      # named count vector -> named RSCU vector (cubar)
    r <- est_rscu(matrix(counts, nrow = 1, dimnames = list("x", names(counts))),
                  pseudo_cnt = cfg$rscu_pseudo, codon_table = ct, level = cfg$rscu_level)
    setNames(r$rscu, r$codon)
  }
  
  run_codon_diff <- function(gene_name, gene_seq, host_name) {
    hs <- host_sequences(host_name); cf_full <- host_counts(host_name)
    pool <- colSums(cf_full)
    N  <- nchar(gene_seq) %/% 3
    obs <- codon_diff(DNAStringSet(setNames(gene_seq, gene_name)), DNAStringSet(hs), ct)
    cods <- as.character(obs$codon)
    gene_counts <- count_codons(DNAStringSet(setNames(gene_seq, gene_name)))[1, ]
    r_gene <- rscu_vec(gene_counts)[cods]; r_host <- rscu_vec(pool)[cods]
    d_obs  <- r_gene - r_host
    dist   <- function(d) sqrt(sum(d[names(d) %in% syn_codons]^2, na.rm = TRUE))
    fam_stat <- function(d) {                          # signed -log10 p of the within-family test
      dir <- sign(d$cnt1 / (d$cnt1 + d$fam_other1) - d$cnt2 / (d$cnt2 + d$fam_other2))
      dir * -log10(pmax(d$fam_p, 1e-300))
    }
    nsig <- function(d) sum(d$fam_padj < 0.05, na.rm = TRUE)
    obs_stat <- fam_stat(obs)
    elig <- names(hs)[nchar(hs) %/% 3 >= N]            # BUSCOs at least as long as the gene
    if (length(elig) > cfg$codon_diff_null) elig <- sample(elig, cfg$codon_diff_null)
    null_stat <- matrix(NA_real_, length(elig), nrow(obs))
    null_d    <- matrix(NA_real_, length(elig), nrow(obs), dimnames = list(NULL, cods))
    null_nsig <- rep(NA_real_, length(elig)); null_dist <- rep(NA_real_, length(elig))
    if (length(elig) >= 10) {
      for (k in seq_along(elig)) {
        b   <- elig[k]
        sub <- subsample_codons(hs[[b]], N)
        sset <- DNAStringSet(setNames(sub, b))
        d <- codon_diff(sset, DNAStringSet(hs[names(hs) != b]), ct)
        null_stat[k, ] <- fam_stat(d)
        null_nsig[k]   <- nsig(d)
        dd <- rscu_vec(count_codons(sset)[1, ])[cods] - rscu_vec(pool - cf_full[b, ])[cods]
        null_d[k, ] <- dd
        null_dist[k] <- dist(dd)
      }
    } else {
      cat(sprintf("[warn] %s: only %d host BUSCOs have >= %d codons; calibration skipped\n",
                  gene_name, length(elig), N))
    }
    emp_p <- function(x, null) {
      nn <- null[!is.na(null)]
      if (is.na(x) || length(nn) < 10) NA_real_ else (1 + sum(abs(nn) >= abs(x))) / (1 + length(nn))
    }
    is_syn <- cods %in% syn_codons
    tab <- data.frame(gene = gene_name, host = host_name, as.data.frame(obs),
                      fam_signed_stat = obs_stat,
                      fam_busco_calibrated_p = vapply(seq_along(cods), function(j) emp_p(obs_stat[j], null_stat[, j]), 0),
                      gene_rscu = unname(r_gene), host_rscu = unname(r_host), delta_rscu = unname(d_obs),
                      delta_rscu_null_sd = apply(null_d, 2, function(v) if (sum(!is.na(v)) > 1) sd(v, na.rm = TRUE) else NA_real_),
                      delta_rscu_calibrated_p = vapply(seq_along(cods), function(j)
                        if (is_syn[j]) emp_p(d_obs[j], null_d[, j]) else NA_real_, 0),
                      stringsAsFactors = FALSE)
    tab <- tab[tab$aa_code != "*", ]                    # stop codons have no usage to compare
    nn <- null_nsig[!is.na(null_nsig)]; nd <- null_dist[!is.na(null_dist)]
    summ <- data.frame(gene = gene_name, host = host_name, gene_codons = N,
                       n_host_buscos = length(hs), n_calibration_buscos = length(nn),
                       n_codons_fam_padj_lt_0.05_gene = nsig(obs),
                       calibration_median = if (length(nn)) median(nn) else NA_real_,
                       calibration_q95 = if (length(nn)) unname(quantile(nn, 0.95)) else NA_real_,
                       calibration_p = if (length(nn) >= 10) (1 + sum(nn >= nsig(obs))) / (1 + length(nn)) else NA_real_,
                       rscu_distance = dist(d_obs),
                       rscu_distance_null_median = if (length(nd)) median(nd) else NA_real_,
                       rscu_distance_null_q95 = if (length(nd)) unname(quantile(nd, 0.95)) else NA_real_,
                       rscu_distance_calibration_p = if (length(nd) >= 10) (1 + sum(nd >= dist(d_obs))) / (1 + length(nd)) else NA_real_,
                       stringsAsFactors = FALSE)
    list(table = tab, summary = summ)
  }
  
  # ================ HGT genes vs BUSCO sets: aggregate groups and within species ===========
  # Groups: HGT (the genes), BUSCO_host_full (all usable BUSCOs of the host species) and
  # BUSCO_length_matched (the same BUSCOs subsampled to each gene's length). Within each species the
  # paired difference is  HGT value - mean BUSCO value (full length, and length-matched).
  paired_summary <- function(delta, z, label, metric,
                             quantity = "HGT minus the mean of its host's BUSCOs (metric units)", unit = "species") {
    ok <- is.finite(delta); delta <- delta[ok]; z <- z[ok]; n <- length(delta)
    na <- NA_real_
    o <- data.frame(metric = metric, comparison = label, quantity = quantity, unit = unit, n_units = n,
                    mean_delta = if (n) mean(delta) else na, median_delta = if (n) median(delta) else na,
                    n_hgt_higher = sum(delta > 0), n_hgt_lower = sum(delta < 0),
                    boot_ci_low = na, boot_ci_high = na, wilcoxon_p = na,
                    t_test_p = na, sign_test_p = na, stouffer_z = na, stouffer_p = na)
    if (n >= 2) {
      o$wilcoxon_p <- suppressWarnings(wilcox.test(delta, mu = 0)$p.value)
      if (sd(delta) > 0) o$t_test_p <- t.test(delta)$p.value
    }
    if (sum(delta != 0) >= 1) o$sign_test_p <- binom.test(sum(delta > 0), sum(delta != 0))$p.value
    if (n >= 3) {
      bs <- replicate(cfg$boot_n, mean(sample(delta, n, replace = TRUE)))
      o$boot_ci_low <- unname(quantile(bs, 0.025)); o$boot_ci_high <- unname(quantile(bs, 0.975))
    }
    if (sum(is.finite(z)) >= 2) {
      zz <- sum(z[is.finite(z)]) / sqrt(sum(is.finite(z)))
      o$stouffer_z <- zz; o$stouffer_p <- 2 * pnorm(-abs(zz))
    }
    o
  }
  
  plot_groups <- function(vals, label) {                # aggregate comparison, one box per group
    cols <- c(HGT = "firebrick", BUSCO_host_full = "grey70", BUSCO_eligible_full = "#d9a441",
              BUSCO_length_matched = "steelblue", BUSCO_all_taxa = "grey90")
    vals <- vals[vapply(vals, length, 1L) > 0]
    boxplot(vals, outline = FALSE, col = adjustcolor(cols[names(vals)], 0.5), ylab = label,
            names = sub("BUSCO_", "BUSCO\n", names(vals)),            # two-line labels so none is dropped
            main = sprintf("%s: HGT genes vs BUSCO sets (aggregate)", label), las = 1, cex.axis = 0.75)
    if ("HGT" %in% names(vals)) {
      i <- match("HGT", names(vals))
      points(jitter(rep(i, length(vals$HGT)), amount = 0.15), vals$HGT, pch = 19, col = cols["HGT"])
    }
    mtext(paste(sprintf("%s n=%d", names(vals), vapply(vals, length, 1L)), collapse = "   "),
          side = 3, line = 0, cex = 0.7)
  }
  
  plot_species_delta <- function(sp, overall, label) {  # forest plot of per-species differences
    key <- if (any(is.finite(sp$delta_lm))) "delta_lm" else "delta_full"
    o <- order(sp[[key]]); sp <- sp[o, ]
    n <- nrow(sp)
    base <- if (key == "delta_lm") sp$busco_lm_mean else sp$busco_full_mean
    lo <- sp$hgt_ci_low - base; hi <- sp$hgt_ci_high - base
    xr <- range(c(lo, hi, sp$delta_full, sp[[key]], 0, overall$boot_ci_low, overall$boot_ci_high), na.rm = TRUE)
    xr <- xr + c(-1, 1) * 0.05 * diff(xr)
    op <- par(mar = c(4.5, max(9, 0.55 * max(nchar(c(sp$species, "mean (95% CI)")))), 3, 1)); on.exit(par(op))
    plot(NA, xlim = xr, ylim = c(0.5, n + 1.5), yaxt = "n", ylab = "", xlab = sprintf("%s: HGT - mean of BUSCOs", label),
         main = sprintf("%s: within-species difference (HGT minus its host's BUSCOs)", label), cex.main = 0.9)
    abline(v = 0, lty = 2, col = "grey50")
    segments(lo, seq_len(n), hi, seq_len(n), col = "firebrick")
    points(sp[[key]], seq_len(n), pch = 19, col = "firebrick")
    if (key == "delta_lm") points(sp$delta_full, seq_len(n), pch = 1, col = "grey40")
    axis(2, at = seq_len(n), labels = sp$species, las = 1, cex.axis = 0.8)
    if (is.finite(overall$mean_delta)) {
      y <- n + 1
      if (is.finite(overall$boot_ci_low)) segments(overall$boot_ci_low, y, overall$boot_ci_high, y, lwd = 2)
      points(overall$mean_delta, y, pch = 18, cex = 1.6)
      axis(2, at = y, labels = "mean (95% CI)", las = 1, cex.axis = 0.8, font = 2)
    }
    if (key == "delta_lm")
      legend("bottomright", bty = "n", cex = 0.75, pch = c(19, 1), col = c("firebrick", "grey40"),
             legend = c("vs length-matched BUSCOs (95% CI of the gene)", "vs full-length BUSCOs"))
    else
      legend("bottomright", bty = "n", cex = 0.75, pch = 19, col = "firebrick",
             legend = "vs full-length BUSCOs (95% CI of the gene)")
  }
  
  # Control on the length-matched reference itself. The length-matched BUSCOs are subsamples of the SAME
  # BUSCOs (those at least as long as the gene), so full-length and length-matched values are PAIRED by
  # BUSCO. Three things are separated for every gene and metric:
  #  (1) subsampling effect on the mean : mean(length-matched - full-length), paired Wilcoxon  (0 = unbiased)
  #  (2) subsampling effect on the spread: SD ratio length-matched / full-length, Pitman-Morgan test for
  #      equal variances of paired samples (> 1 = the full-length null is too narrow for a gene this short)
  #  (3) selection effect: full-length values of the BUSCOs long enough to be used vs the shorter ones that
  #      were left out (rank-sum): do the excluded BUSCOs differ systematically?
  length_control_gene <- function(pd) {
    rows <- list()
    for (d in pd) {
      if (is.null(d$lm_ids) || !length(d$lm_ids) || is.null(d$full_ids)) next
      for (m in c("gc3s", "enc")) {
        full <- if (m == "gc3s") d$full else d$full_enc; lm <- if (m == "gc3s") d$lm else d$lm_enc
        x <- full[match(d$lm_ids, d$full_ids)]; y <- lm
        ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; n <- length(x)
        if (n < 4) next
        short <- full[!(d$full_ids %in% d$lm_ids)]; short <- short[is.finite(short)]
        pm <- if (sd(x) > 0 && sd(y) > 0) suppressWarnings(cor.test(x + y, x - y)$p.value) else NA_real_
        rows[[length(rows) + 1]] <- data.frame(
          gene = d$gene, host = d$host, metric = m, gene_codons = d$N, n_paired_buscos = n,
          mean_full_length = mean(x), mean_length_matched = mean(y), mean_diff_lm_minus_full = mean(y - x),
          wilcoxon_paired_p = suppressWarnings(wilcox.test(y, x, paired = TRUE, exact = FALSE)$p.value),
          spearman_rho_full_vs_lm = suppressWarnings(cor(x, y, method = "spearman")),
          sd_full_length = sd(x), sd_length_matched = sd(y), sd_ratio_lm_over_full = sd(y) / sd(x),
          pitman_morgan_variance_p = pm,
          n_shorter_buscos = length(short),
          mean_shorter_buscos_full_length = if (length(short)) mean(short) else NA_real_,
          eligible_minus_shorter = if (length(short)) mean(x) - mean(short) else NA_real_,
          eligible_vs_shorter_p = if (length(short) >= 5) suppressWarnings(wilcox.test(x, short, exact = FALSE)$p.value) else NA_real_,
          stringsAsFactors = FALSE)
      }
    }
    if (length(rows)) do.call(rbind, rows) else NULL
  }
  
  group_compare <- function(pd) {
    set.seed(cfg$seed)          # the bootstrap gives the same numbers in a normal run and in replot=TRUE
    sp_key <- vapply(pd, function(d) norm_name(d$host), "")
    tests <- list(); spt <- list(); gsum <- list(); gval <- list(); sps_plot <- list()
    lc <- length_control_gene(pd)
    if (is.null(lc)) cat("[note] length-matching controls need the BUSCO ids stored by a normal run (rerun once; a cache from an older run lacks them)\n")
    for (m in c("gc3s", "enc")) {
      obs_k <- if (m == "gc3s") "obs" else "obs_enc"; full_k <- if (m == "gc3s") "full" else "full_enc"
      lm_k  <- if (m == "gc3s") "lm" else "lm_enc"
      sp <- do.call(rbind, lapply(unique(sp_key), function(k) {
        h <- pd[sp_key == k]
        full <- h[[1]][[full_k]]
        lmm <- vapply(h, function(d) if (length(d[[lm_k]])) mean(d[[lm_k]]) else NA_real_, 0)
        lms <- vapply(h, function(d) if (length(d[[lm_k]]) > 1) sd(d[[lm_k]]) else NA_real_, 0)
        data.frame(metric = m, species = h[[1]]$host, n_hgt_genes = length(h),
                   hgt = mean(vapply(h, function(d) d[[obs_k]], 0)),
                   hgt_ci_low = mean(vapply(h, function(d) d$ci[1], 0)),
                   hgt_ci_high = mean(vapply(h, function(d) d$ci[2], 0)),
                   n_busco_full = length(full), busco_full_mean = mean(full), busco_full_sd = sd(full),
                   n_busco_lm = sum(vapply(h, function(d) length(d[[lm_k]]), 1L)),
                   busco_lm_mean = if (all(is.na(lmm))) NA_real_ else mean(lmm, na.rm = TRUE),
                   busco_lm_sd = if (all(is.na(lms))) NA_real_ else mean(lms, na.rm = TRUE),
                   stringsAsFactors = FALSE)
      }))
      sp$delta_full <- sp$hgt - sp$busco_full_mean
      sp$z_full     <- sp$delta_full / sp$busco_full_sd
      sp$delta_lm   <- sp$hgt - sp$busco_lm_mean
      sp$z_lm       <- sp$delta_lm / sp$busco_lm_sd
      spt[[m]] <- sp
      tests[[length(tests) + 1]] <- paired_summary(sp$delta_full, sp$z_full, "HGT vs host BUSCOs (full length), paired by species", m)
      if (any(is.finite(sp$delta_lm)))
        tests[[length(tests) + 1]] <- paired_summary(sp$delta_lm, sp$z_lm, "HGT vs host BUSCOs (length-matched), paired by species", m)
      
      # controls on the BUSCOs: does length-matching itself change the reference? (paired on the BUSCO)
      lcm <- if (!is.null(lc)) lc[lc$metric == m, ] else NULL
      if (!is.null(lcm) && nrow(lcm) >= 1) {
        nz <- rep(NA_real_, nrow(lcm))
        tests[[length(tests) + 1]] <- paired_summary(lcm$mean_diff_lm_minus_full, nz, "BUSCO subsampling effect on the mean: length-matched minus full-length, same BUSCOs", m,
                                                     quantity = "length-matched minus full-length BUSCO mean (metric units; 0 = unbiased)", unit = "gene")
        tests[[length(tests) + 1]] <- paired_summary(log2(lcm$sd_ratio_lm_over_full), nz, "BUSCO spread: log2(SD length-matched / SD full-length), same BUSCOs", m,
                                                     quantity = "log2 SD ratio (0 = same spread; > 0 = subsampling adds noise)", unit = "gene")
        ls <- lcm[is.finite(lcm$eligible_minus_shorter), ]
        if (nrow(ls))
          tests[[length(tests) + 1]] <- paired_summary(ls$eligible_minus_shorter, rep(NA_real_, nrow(ls)), "BUSCO selection effect: BUSCOs as long as the gene minus shorter BUSCOs, full-length values", m,
                                                       quantity = "mean of eligible minus mean of shorter BUSCOs (metric units; 0 = no selection bias)", unit = "gene")
      }
      
      # aggregate groups (all species pooled)
      hgt <- vapply(pd, function(d) d[[obs_k]], 0)
      seen <- !duplicated(sp_key)
      vals <- list(HGT = hgt,
                   BUSCO_host_full = unlist(lapply(pd[seen], function(d) d[[full_k]])),
                   BUSCO_eligible_full = unlist(lapply(pd, function(d)           # full-length values of the BUSCOs that
                     if (!is.null(d$lm_ids)) d[[full_k]][match(d$lm_ids, d$full_ids)])),   # were long enough to be subsampled
                   BUSCO_length_matched = unlist(lapply(pd, function(d) d[[lm_k]])))
      if (!ONLY_HOSTS && nrow(use)) vals$BUSCO_all_taxa <- use[[m]]
      vals <- vals[vapply(vals, length, 1L) > 0]          # e.g. no length-matched set when length_match=FALSE
      gsum[[m]] <- do.call(rbind, lapply(names(vals), function(g) {
        v <- vals[[g]][is.finite(vals[[g]])]
        data.frame(metric = m, group = g, n = length(v), mean = if (length(v)) mean(v) else NA_real_,
                   median = if (length(v)) median(v) else NA_real_, sd = if (length(v) > 1) sd(v) else NA_real_,
                   q05 = if (length(v)) unname(quantile(v, 0.05)) else NA_real_,
                   q95 = if (length(v)) unname(quantile(v, 0.95)) else NA_real_)
      }))
      wp <- function(x, y) if (length(x) >= 1 && length(y) >= 2) suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value) else NA_real_
      for (g in setdiff(names(vals), "HGT"))
        tests[[length(tests) + 1]] <- data.frame(metric = m,
                                                 comparison = sprintf("HGT vs %s, all values pooled (unpaired Wilcoxon rank-sum; ignores species)", g),
                                                 quantity = "difference of means: HGT minus BUSCO group (metric units)", unit = "values pooled (ignores species)",
                                                 n_units = length(hgt), mean_delta = mean(hgt) - mean(vals[[g]], na.rm = TRUE),
                                                 median_delta = median(hgt) - median(vals[[g]], na.rm = TRUE), n_hgt_higher = NA_integer_, n_hgt_lower = NA_integer_,
                                                 boot_ci_low = NA_real_, boot_ci_high = NA_real_, wilcoxon_p = wp(hgt, vals[[g]]),
                                                 t_test_p = NA_real_, sign_test_p = NA_real_, stouffer_z = NA_real_, stouffer_p = NA_real_)
      gval[[m]] <- do.call(rbind, c(
        list(data.frame(metric = m, group = "HGT", species = vapply(pd, function(d) d$host, ""),
                        id = vapply(pd, function(d) d$gene, ""), value = hgt)),
        lapply(pd[seen], function(d) data.frame(metric = m, group = "BUSCO_host_full", species = d$host,
                                                id = seq_along(d[[full_k]]), value = d[[full_k]])),
        lapply(pd, function(d) if (!is.null(d$lm_ids)) data.frame(metric = m, group = "BUSCO_eligible_full", species = d$host,
                                                                  id = d$lm_ids, value = d[[full_k]][match(d$lm_ids, d$full_ids)])),
        lapply(pd, function(d) if (length(d[[lm_k]])) data.frame(metric = m, group = "BUSCO_length_matched",
                                                                 species = d$host, id = d$gene, value = d[[lm_k]]))))
      if (m == "gc3s") sps_plot <- list(sp = sp, vals = vals)
    }
    tests_df <- do.call(rbind, tests)
    write.csv(do.call(rbind, gsum), file.path(cfg$out_dir, "group_summary.csv"), row.names = FALSE)
    write.csv(do.call(rbind, spt), file.path(cfg$out_dir, "species_comparison.csv"), row.names = FALSE)
    write.csv(tests_df, file.path(cfg$out_dir, "group_tests.csv"), row.names = FALSE)
    write.csv(do.call(rbind, gval), file.path(cfg$out_dir, "group_values.csv"), row.names = FALSE)
    if (cfg$plot_format %in% c("pdf", "png") && length(sps_plot)) {
      ov <- tests_df[tests_df$metric == "gc3s" & grepl("paired by species", tests_df$comparison), ]
      ov <- ov[nrow(ov), ]                              # length-matched if available, else full length
      if (cfg$plot_format == "pdf") {
        pdf(file.path(cfg$out_dir, "gc3s_groups.pdf"), width = 7.5, height = max(4.5, 1.5 + 0.3 * nrow(sps_plot$sp)))
        plot_groups(sps_plot$vals, "GC3s"); plot_species_delta(sps_plot$sp, ov, "GC3s"); invisible(dev.off())
      } else {
        png(file.path(cfg$out_dir, "gc3s_groups_aggregate.png"), width = 1400, height = 1000, res = 200)
        plot_groups(sps_plot$vals, "GC3s"); invisible(dev.off())
        png(file.path(cfg$out_dir, "gc3s_groups_by_species.png"), width = 1500, height = max(900, 400 + 110 * nrow(sps_plot$sp)), res = 200)
        plot_species_delta(sps_plot$sp, ov, "GC3s"); invisible(dev.off())
      }
    }
    cat("\nHGT vs BUSCO groups (aggregate over species):\n")
    print(do.call(rbind, gsum), row.names = FALSE, digits = 3)
    cat("\nWithin-species paired tests (unit = species; delta = HGT - mean of its host's BUSCOs):\n")
    pt <- tests_df[grepl("paired by species", tests_df$comparison), ]
    pt$vs <- ifelse(grepl("length-matched", pt$comparison), "length-matched BUSCOs", "full-length BUSCOs")
    print(pt[, c("metric", "vs", "n_units", "mean_delta", "boot_ci_low", "boot_ci_high",
                 "wilcoxon_p", "sign_test_p", "stouffer_p")], row.names = FALSE, digits = 3)
    cc <- tests_df[grepl("^BUSCO (subsampling|spread|selection)", tests_df$comparison), ]
    if (nrow(cc)) {
      cc$control <- ifelse(grepl("subsampling", cc$comparison), "subsampling shifts the mean (LM - full)",
                           ifelse(grepl("spread", cc$comparison), "subsampling widens the spread (log2 SD ratio)",
                                  "short BUSCOs differ from long ones (eligible - shorter)"))
      cat("\nLength-matching controls on the BUSCOs themselves (same BUSCOs, full length vs subsampled; unit = gene):\n")
      print(cc[, c("metric", "control", "n_units", "mean_delta", "boot_ci_low", "boot_ci_high", "wilcoxon_p")], row.names = FALSE, digits = 3)
      cat("(per-gene BUSCO-level tests are in length_control_by_gene.csv)\n")
    }
    cat("(unpaired pooled comparisons, which ignore species, are in group_tests.csv)\n")
    cat("[info] group_summary.csv, species_comparison.csv, group_tests.csv, group_values.csv written\n")
    invisible(tests_df)
  }
  
  
  # ---- everything that is drawn or tested from the cached per-gene results ----------------------
  make_outputs <- function(plot_data, gv = NULL) {
    if (length(plot_data) && cfg$plot_format %in% c("pdf", "png")) {          # per-gene GC3s plots
      if (cfg$plot_format == "pdf") {
        pdf(file.path(cfg$out_dir, "gc3s_gene_vs_host.pdf"), width = 7, height = 4.5)
        for (pd in plot_data) plot_gc3s(pd)
        invisible(dev.off())
      } else {
        for (pd in plot_data) {
          png(file.path(cfg$out_dir, sprintf("gc3s_%s.png", make.names(pd$gene))), width = 1400, height = 900, res = 200)
          plot_gc3s(pd); invisible(dev.off())
        }
      }
    }
    if (isTRUE(cfg$share_heatmap) && length(plot_data) >= 1) {                 # within-family share heatmap
      draw_hm <- function() invisible(share_heatmap(plot_data))
      hh <- max(5, 3.2 + 0.17 * length(plot_data))
      if (cfg$plot_format == "pdf") {
        pdf(file.path(cfg$out_dir, "share_heatmap.pdf"), width = 15, height = hh); hm <- draw_hm(); invisible(dev.off())
      } else if (cfg$plot_format == "png") {
        png(file.path(cfg$out_dir, "share_heatmap.png"), width = 15 * 150, height = hh * 150, res = 150); hm <- draw_hm(); invisible(dev.off())
      } else {
        pdf(NULL); hm <- draw_hm(); invisible(dev.off())
      }
      write.csv(hm, file.path(cfg$out_dir, "share_heatmap_data.csv"), row.names = FALSE)
      cat("[info] within-family share heatmap: share_heatmap.", if (cfg$plot_format == "none") "(no plot; data only) " else cfg$plot_format,
          "  data: share_heatmap_data.csv\n", sep = "")
    }
    if (!is.null(gv) && "age" %in% names(gv) && any(is.finite(gv$age))) age_analysis(gv)
    lcg <- if (length(plot_data)) length_control_gene(plot_data) else NULL
    if (!is.null(lcg)) {
      write.csv(lcg, file.path(cfg$out_dir, "length_control_by_gene.csv"), row.names = FALSE)
      cat("[info] length_control_by_gene.csv written (full-length vs length-matched BUSCOs, paired by BUSCO)\n")
    }
    if (isTRUE(cfg$group_tests) && length(plot_data) >= 2) group_compare(plot_data)
    else if (isTRUE(cfg$group_tests))
      cat("[note] group comparisons need at least 2 HGT genes with a host baseline; skipped\n")
    invisible(NULL)
  }
  
  # (re)attach ages to the cached per-gene results (used by replot with a new age_file)
  apply_ages <- function(plot_data, gv, ages_tbl) {
    a <- lapply(seq_len(nrow(gv)), function(i) match_age(gv$gene[i], gv$host[i], ages_tbl))
    gv$age <- vapply(a, function(x) x$age, numeric(1))
    gv$transfer_event <- vapply(a, function(x) x$event, character(1))
    for (j in seq_along(plot_data)) plot_data[[j]]$age <- gv$age[match(plot_data[[j]]$gene, gv$gene)]
    no_age <- gv$gene[is.na(gv$age)]
    if (length(no_age))
      cat(sprintf("[warn] %d gene(s) have no age in age_file (excluded from the age tests): %s%s\n", length(no_age),
                  paste(head(no_age, 4), collapse = ", "), if (length(no_age) > 4) ", ..." else ""))
    used <- vapply(a, function(x) x$key, character(1))
    unused <- setdiff(ages_tbl$key, used[!is.na(used)])
    if (length(unused)) cat(sprintf("[warn] %d age_file entr%s matched no gene or host: %s\n", length(unused),
                                    if (length(unused) == 1) "y" else "ies", paste(head(ages_tbl$name[ages_tbl$key %in% unused], 5), collapse = ", ")))
    list(plot_data = plot_data, gv = gv)
  }
  
  # =============== replot: redraw figures / redo group + age tests from the cache ===============
  if (!is.null(cache)) {
    dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
    plot_data <- cache$plot_data; gv <- cache$gv; use <- cache$use; ONLY_HOSTS <- cache$only_hosts
    set.seed(cfg$seed)
    cat(sprintf("[info] replot: %d gene(s) loaded from %s (the alignments are not read again)\n", length(plot_data), cache_path))
    if (nzchar(cfg$age_file)) {
      ap <- apply_ages(plot_data, gv, read_ages(cfg$age_file)); plot_data <- ap$plot_data; gv <- ap$gv
      write.csv(gv, file.path(cfg$out_dir, "gene_vs_host.csv"), row.names = FALSE)
      cat("[info] gene_vs_host.csv updated with the new ages\n")
    }
    make_outputs(plot_data, gv)
    saveRDS(list(plot_data = plot_data, gv = gv, use = use, only_hosts = ONLY_HOSTS, cfg = cache$cfg),
            file.path(cfg$out_dir, "results_cache.rds"))
    cat("[done] figures and tests regenerated in ", cfg$out_dir, "/\n", sep = "")
    quit_replot <- TRUE
  }
  if (is.null(cache)) {
    # =============================== genes and hosts ==============================
    dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
    files <- sort(list.files(cfg$aln_dir, pattern = cfg$aln_pattern, full.names = TRUE))
    if (!length(files)) stop("No alignment files found in ", cfg$aln_dir, " matching ", cfg$aln_pattern)
    cat(sprintf("[info] %d alignment files; %d core(s); genetic code %s\n",
                length(files), cfg$cores, cfg$gcid))
    
    have_genes <- nzchar(cfg$gene_file)
    if (have_genes) {                      # read the genes first: their hosts decide what to process
      if (!file.exists(cfg$gene_file)) stop("gene_file not found: ", cfg$gene_file)
      gx    <- readBStringSet(cfg$gene_file)
      gname <- names(gx); gseq <- as.character(gx)
      if (nzchar(cfg$age_file)) ages_tbl <- read_ages(cfg$age_file)
      ghost <- resolve_hosts(gname)
      if (!is.null(ages_tbl) && !nzchar(cfg$host_map) && !nzchar(cfg$gene_host) && any(!is.na(ages_tbl$host))) {
        n_ah <- sum(c(vapply(gname, function(h) norm_name(h), "")) %in% ages_tbl$key[!is.na(ages_tbl$host)])
        cat(sprintf("[info] hosts taken from the host column of age_file for %d of %d gene(s)\n", n_ah, length(gname)))
      }
      HOST_SET   <- unique(norm_name(ghost))
      ONLY_HOSTS <- isTRUE(cfg$only_hosts)
      cat(sprintf("[info] %d gene(s); host(s): %s\n", length(gx), paste(unique(ghost), collapse = ", ")))
      if (ONLY_HOSTS)
        cat("[info] only_hosts=TRUE: only the host taxa are processed (set only_hosts=FALSE for all taxa)\n")
    }
    
    # =============================== run the loop =================================
    n_chunks <- min(length(files), max(1, cfg$cores * 4))
    chunks   <- split(files, cut(seq_along(files), n_chunks, labels = FALSE))
    res <- mclapply(chunks, process_chunk, mc.cores = cfg$cores)
    bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), logical(1))
    if (any(bad)) stop("A worker failed; rerun with cores=1 to see the error message.")
    
    metrics <- do.call(rbind, lapply(res, `[[`, "info"))
    if (is.null(metrics) || !nrow(metrics))
      stop("No sequences were processed. If only_hosts=TRUE, check that the host name(s) match the ",
           "taxon names that taxon_regex extracts from the alignment headers (try diagnose=TRUE).")
    issues  <- do.call(rbind, lapply(res, `[[`, "issues"))
    host_seq_tbl <- do.call(rbind, lapply(res, `[[`, "hostseq"))
    pl      <- Filter(Negate(is.null), lapply(res, `[[`, "pooled"))
    pooled  <- if (length(pl)) { m <- do.call(rbind, pl); rowsum(m, group = rownames(m)) } else NULL
    rownames(metrics) <- NULL
    
    write.csv(metrics[metrics$qc_pass, ], file.path(cfg$out_dir, "busco_metrics.csv"), row.names = FALSE)
    failed <- metrics[!metrics$qc_pass, c("busco", "taxon", "n_codons", "n_internal_stops", "reason")]
    write.csv(failed, file.path(cfg$out_dir, "qc_failed.csv"), row.names = FALSE)
    if (!is.null(issues) && nrow(issues))
      write.csv(issues, file.path(cfg$out_dir, "file_issues.csv"), row.names = FALSE)
    if (!is.null(pooled))
      write.csv(data.frame(taxon = rownames(pooled), pooled, row.names = NULL),
                file.path(cfg$out_dir, "taxon_pooled_codon_counts.csv"), row.names = FALSE)
    
    # per-taxon summary
    use <- metrics[metrics$usable, ]
    if (nrow(use)) {
      summ <- do.call(rbind, lapply(split(use, use$taxon), function(d) data.frame(
        taxon = d$taxon[1], n_buscos = nrow(d),
        gc3s_mean = mean(d$gc3s), gc3s_median = median(d$gc3s), gc3s_sd = sd(d$gc3s),
        enc_mean = mean(d$enc), enc_median = median(d$enc), enc_sd = sd(d$enc))))
      pp <- pooled[match(summ$taxon, rownames(pooled)), , drop = FALSE]
      summ$pooled_codons <- rowSums(pp)
      summ$pooled_gc3s   <- setNames(as.numeric(get_gc3s(pp, codon_table = ct)), rownames(pp))[summ$taxon]
      summ$pooled_enc    <- setNames(as.numeric(get_enc(pp, codon_table = ct)), rownames(pp))[summ$taxon]
      write.csv(summ, file.path(cfg$out_dir, "taxon_summary.csv"), row.names = FALSE)
    }
    
    if (cfg$gap_mode == "ungap" && cfg$start_mode == "first_atg") {
      o <- metrics$atg_offset[!is.na(metrics$atg_offset)]
      cat(sprintf("[info] first-ATG start: %d sequence(s) start exactly at their first ATG, %d had bases trimmed upstream of it (median %s), %d had no ATG\n",
                  sum(o == 0), sum(o > 0), if (any(o > 0)) median(o[o > 0]) else 0,
                  sum(metrics$reason %in% "no ATG found")))
    }
    cat(sprintf("[info] %d taxon x BUSCO sequences: %d usable (QC pass, >= %d codons), %d failed QC\n",
                nrow(metrics), nrow(use), cfg$min_codons, nrow(failed)))
    if (nrow(failed)) {
      cat(sprintf("[warn] %d sequence(s) failed QC; see qc_failed.csv. By reason:\n", nrow(failed)))
      print(table(failed$reason))
    }
    if (!is.null(issues) && nrow(issues))
      cat(sprintf("[warn] %d file(s) could not be read; see file_issues.csv\n", nrow(issues)))
    
    # ============== candidate gene(s) vs their host (always included) =================
    if (have_genes) {
      set.seed(cfg$seed)
      cd_res <- list(); plot_data <- list(); rows <- list(); skipped <- list()
      used_age <- character(0); no_age <- character(0)
      skip_gene <- function(gene, host, reason) {
        skipped[[length(skipped) + 1]] <<- data.frame(gene = gene, host = host, reason = reason,
                                                      stringsAsFactors = FALSE)
        cat(sprintf("[warn] gene '%s' skipped: %s\n", gene, reason))
      }
      for (i in seq_along(gx)) {
        pg <- prep_gene(gseq[i])
        if (pg$n_codons < 1) { skip_gene(gname[i], ghost[i], "no complete A/C/G/T codon in the sequence"); next }
        cf  <- count_codons(DNAStringSet(setNames(pg$seq, gname[i])))
        gc3 <- unname(get_gc3s(cf, codon_table = ct)); enc <- unname(get_enc(cf, codon_table = ct))
        nsyn <- sum(cf[1, syn_codons]); ci <- wilson(round(gc3 * nsyn), nsyn)
        row <- data.frame(gene = gname[i], host = ghost[i], gene_length_nt = pg$length_nt,
                          gene_trailing_bases_ignored = pg$trailing, gene_codons = pg$n_codons,
                          gene_internal_stops_removed = pg$n_internal_stops,
                          gene_ambiguous_codons_ignored = pg$n_ambiguous,
                          gc3s_gene = gc3, gc3s_gene_ci_low = ci[1], gc3s_gene_ci_high = ci[2],
                          enc_gene = enc, note = NA_character_, stringsAsFactors = FALSE)
        ag <- match_age(gname[i], ghost[i], ages_tbl)
        if (!is.null(ages_tbl)) {
          row$age <- ag$age; row$transfer_event <- ag$event
          if (is.na(ag$age)) no_age <- c(no_age, gname[i]) else used_age <- c(used_age, ag$key)
        }
        if (pg$trailing > 0 || pg$n_internal_stops > 0)
          cat(sprintf("[info] gene '%s': length %d nt -> %d complete codons used (%d trailing base(s) ignored; %d internal stop codon(s) not counted)\n",
                      gname[i], pg$length_nt, pg$n_codons, pg$trailing, pg$n_internal_stops))
        host <- use[norm_name(use$taxon) == norm_name(ghost[i]), ]
        if (nrow(host) < 10) {
          all_taxa <- sort(unique(metrics$taxon))
          if (nrow(host) == 0) {
            close <- agrep(ghost[i], all_taxa, max.distance = 0.3, ignore.case = TRUE, value = TRUE)
            hint <- if (length(close)) paste("closest taxon names in the alignments:", paste(head(close, 5), collapse = ", "))
            else paste("taxon names found in the alignments include:", paste(head(all_taxa, 6), collapse = ", "))
            row$note <- sprintf("host '%s' matches no taxon with usable BUSCOs (%s); no comparison", ghost[i], hint)
          } else {
            row$note <- sprintf("host '%s' has only %d usable BUSCOs (need >= 10); no comparison", ghost[i], nrow(host))
          }
          cat(sprintf("[warn] gene '%s': %s\n", gname[i], row$note))
          rows[[length(rows) + 1]] <- row
          next
        }
        row$n_buscos <- nrow(host)
        for (m in c("gc3s", "enc")) {
          obs <- if (m == "gc3s") gc3 else enc
          v   <- host[[m]]
          row[[paste0(m, "_host_mean")]] <- mean(v)
          row[[paste0(m, "_host_sd")]]   <- sd(v)
          row[[paste0(m, "_z")]]      <- (obs - mean(v)) / sd(v)
          row[[paste0(m, "_pctile")]] <- 100 * mean(v <= obs)
          row[[paste0(m, "_p")]]      <- two_sided_p(obs, v)
        }
        lmres <- NULL
        if (isTRUE(cfg$length_match)) {
          lmres <- lm_metrics(pg$n_codons, ghost[i])
          row$lm_n_buscos <- lmres$n
          if (lmres$n < 10)
            cat(sprintf("[warn] gene '%s': only %d host BUSCOs have >= %d codons; length-matched test skipped\n",
                        gname[i], lmres$n, lmres$N))
          row <- cbind(row, summarise_null(gc3, lmres$gc3s, "lm_gc3s"), summarise_null(enc, lmres$enc, "lm_enc"))
        }
        # ---- within-family shares: gene vs the pooled host BUSCOs, and the range of single BUSCOs
        hs_cf <- host_counts(ghost[i]); pool <- colSums(hs_cf)
        pool_m <- matrix(pool, nrow = 1, dimnames = list("pool", names(pool)))
        d_obs <- share_distance(cf, pool_m)
        lo <- hi <- rep(NA_real_, length(syn_codons)); d_null <- numeric(0)
        if (!is.null(lmres) && lmres$n >= 10) {
          ss <- shares_from_counts(lmres$cf)
          lo <- qcol(ss, 0.025); hi <- qcol(ss, 0.975)
          rest <- matrix(pool, nrow = nrow(lmres$cf), ncol = length(pool), byrow = TRUE,
                         dimnames = list(NULL, names(pool))) - hs_cf[rownames(lmres$cf), , drop = FALSE]
          d_null <- share_distance(lmres$cf, rest)
        }
        row$share_distance <- unname(d_obs)
        row$share_distance_null_median <- if (length(d_null)) median(d_null) else NA_real_
        row$share_distance_null_sd     <- if (length(d_null) > 1) sd(d_null) else NA_real_
        row$share_distance_z      <- if (length(d_null) > 1) (d_obs - mean(d_null)) / sd(d_null) else NA_real_
        row$share_distance_excess <- if (length(d_null)) unname(d_obs) - median(d_null) else NA_real_
        row$share_distance_p      <- if (length(d_null) >= 10) (1 + sum(d_null >= d_obs)) / (1 + length(d_null)) else NA_real_
        plot_data[[length(plot_data) + 1]] <- list(gene = gname[i], host = ghost[i], obs = gc3, obs_enc = enc,
                                                   ci = ci, full = host$gc3s, full_enc = host$enc,
                                                   lm = lmres$gc3s, lm_enc = lmres$enc, N = pg$n_codons,
                                                   full_ids = host$busco,
                                                   lm_ids = if (!is.null(lmres) && lmres$n >= 10) rownames(lmres$cf) else NULL,
                                                   age = ag$age, share_gene = shares_from_counts(cf)[1, ],
                                                   share_host = shares_from_counts(pool_m)[1, ],
                                                   share_lo = lo, share_hi = hi, fam_n = fam_totals(cf)[1, ])
        rows[[length(rows) + 1]] <- row
        if (isTRUE(cfg$codon_diff_test))
          cd_res[[length(cd_res) + 1]] <- run_codon_diff(gname[i], pg$seq, ghost[i])
      }
      sk <- if (length(skipped)) do.call(rbind, skipped)
      else data.frame(gene = character(), host = character(), reason = character())
      write.csv(sk, file.path(cfg$out_dir, "skipped_genes.csv"), row.names = FALSE)
      if (length(rows)) {
        allc <- unique(unlist(lapply(rows, names)))
        gv <- do.call(rbind, lapply(rows, function(r) { r[setdiff(allc, names(r))] <- NA; r[allc] }))
        write.csv(gv, file.path(cfg$out_dir, "gene_vs_host.csv"), row.names = FALSE)
        # ---- BUSCO funnel: where do the host's BUSCOs drop out on the way to the length-matched comparison?
        lcg0 <- if (length(plot_data)) length_control_gene(plot_data) else NULL
        cnt  <- function(m, r) sum(m$reason %in% r)
        fun <- do.call(rbind, lapply(seq_len(nrow(gv)), function(i) {
          m <- metrics[norm_name(metrics$taxon) == norm_name(gv$host[i]), ]
          N <- gv$gene_codons[i]
          npair <- function(met) {
            if (is.null(lcg0)) return(0L)
            k <- lcg0$gene == gv$gene[i] & lcg0$metric == met
            if (any(k)) lcg0$n_paired_buscos[k][1] else 0L
          }
          data.frame(gene = gv$gene[i], host = gv$host[i], gene_codons = N,
                     alignments_scanned = length(files), host_sequences_found = nrow(m),
                     lost_no_ATG = cnt(m, "no ATG found"),
                     lost_length_not_multiple_of_3 = cnt(m, "length not a multiple of 3"),
                     lost_too_short_or_no_codons = cnt(m, c("too short", "no usable codons (all contain gaps/N)")),
                     lost_internal_stop = cnt(m, "internal stop codon(s)"), lost_other_qc = cnt(m, "failed QC"),
                     passed_qc = sum(m$qc_pass), lost_below_min_codons = sum(m$qc_pass & m$n_codons < cfg$min_codons),
                     usable_buscos = sum(m$usable), usable_but_shorter_than_gene = sum(m$usable & m$n_codons < N),
                     eligible_for_length_matching = sum(m$usable & m$n_codons >= N),
                     paired_gc3s = npair("gc3s"), paired_enc = npair("enc"), stringsAsFactors = FALSE)
        }))
        write.csv(fun, file.path(cfg$out_dir, "busco_funnel_by_gene.csv"), row.names = FALSE)
        md <- function(x) round(median(x))
        cat(sprintf("[info] BUSCO funnel (median per gene): %d host sequences -> %d usable (no QC loss, >= %d codons) -> %d at least as long as the gene = the BUSCOs available for the length-matched comparison.\n       Per-gene detail: busco_funnel_by_gene.csv\n",
                    md(fun$host_sequences_found), md(fun$usable_buscos), cfg$min_codons, md(fun$eligible_for_length_matching)))
        loss <- setNames(c(md(fun$lost_no_ATG), md(fun$lost_length_not_multiple_of_3), md(fun$lost_too_short_or_no_codons),
                           md(fun$lost_internal_stop), md(fun$lost_other_qc), md(fun$lost_below_min_codons),
                           md(fun$usable_but_shorter_than_gene)),
                         c("no ATG found", "length not a multiple of 3", "too short / no usable codons",
                           "internal stop codon(s)", "other QC", sprintf("fewer than min_codons (%d)", cfg$min_codons),
                           "shorter than the gene"))
        if (max(loss) >= 0.25 * max(1, md(fun$host_sequences_found)))
          cat(sprintf("[note] the largest loss is '%s' (median %d per gene).%s\n", names(which.max(loss)), max(loss),
                      switch(names(which.max(loss)),
                             "length not a multiple of 3" = " Try require_len_mod3=FALSE.",
                             "internal stop codon(s)" = " If sequences run past their stop, try stop_handling=truncate.",
                             "no ATG found" = " Try start_mode=fixed_frame.", "")))
        show <- intersect(c("gene", "host", "gene_codons", "gc3s_gene", "gc3s_host_mean", "gc3s_p", "lm_gc3s_p", "enc_gene", "enc_p", "note"), names(gv))
        print(gv[, show], row.names = FALSE, digits = 3)
        pcols <- grep("_p$", names(gv), value = TRUE)
        if (length(plot_data)) {
          cat(sprintf("\n[info] p-values are in gene_vs_host.csv (columns: %s)\n", paste(pcols, collapse = ", ")))
        } else {
          cat("\n[warn] NO gene had a usable host baseline, so NO p-values were produced (see the 'note' column).\n")
        }
        if (nrow(sk)) cat(sprintf("[warn] %d gene(s) could not be analysed at all; see skipped_genes.csv\n", nrow(sk)))
      } else {
        cat("\n[warn] NO gene could be analysed, so NO p-values were produced. Reasons (also in skipped_genes.csv):\n")
        print(sk, row.names = FALSE, right = FALSE)
      }
      if (length(cd_res)) {
        write.csv(do.call(rbind, lapply(cd_res, `[[`, "table")),
                  file.path(cfg$out_dir, "codon_diff_gene_vs_host.csv"), row.names = FALSE)
        cds <- do.call(rbind, lapply(cd_res, `[[`, "summary"))
        write.csv(cds, file.path(cfg$out_dir, "codon_diff_summary.csv"), row.names = FALSE)
        cat("[info] codon_diff and RSCU p-values are in codon_diff_gene_vs_host.csv and codon_diff_summary.csv\n")
        cat("\ncodon_diff / RSCU summary (calibration = host BUSCOs, each length-matched to the gene):\n")
        print(cds, row.names = FALSE, digits = 3)
      }
      if (!is.null(ages_tbl)) {
        if (length(no_age))
          cat(sprintf("[warn] %d gene(s) have no age in age_file (excluded from the age tests): %s%s\n", length(no_age),
                      paste(head(no_age, 4), collapse = ", "), if (length(no_age) > 4) ", ..." else ""))
        unused <- setdiff(ages_tbl$key, used_age)
        if (length(unused)) cat(sprintf("[warn] %d age_file entr%s matched no gene or host: %s\n", length(unused),
                                        if (length(unused) == 1) "y" else "ies", paste(head(ages_tbl$name[ages_tbl$key %in% unused], 5), collapse = ", ")))
      }
      make_outputs(plot_data, if (exists("gv")) gv else NULL)
      if (length(plot_data) && exists("gv"))                 # lets replot=TRUE redraw everything without the alignments
        saveRDS(list(plot_data = plot_data, gv = gv, use = use[, c("taxon", "gc3s", "enc")], only_hosts = ONLY_HOSTS, cfg = cfg),
                file.path(cfg$out_dir, "results_cache.rds"))
    } else {
      cat(paste0("\n[note] No p-values were computed. They come from the gene comparison, which only runs when you\n",
                 "       give genes: gene_file=<FASTA of the candidate CDSs> and gene_host=<host taxon> (or host_map=).\n",
                 "       Without it the outputs are per-BUSCO / per-taxon metrics only (busco_metrics.csv,\n",
                 "       taxon_summary.csv). Example:\n",
                 "         Rscript cubar_busco_loop.R aln_dir=", cfg$aln_dir, " gene_file=cdtB.fasta gene_host=Species_name\n"))
    }
    cat("[done] results in ", cfg$out_dir, "/\n", sep = "")
  }   # end of the normal run (is.null(cache))
}

