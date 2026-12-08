#!/usr/bin/env Rscript
# =============================================================================
# validate_forensicparams.R
#
# Validates the restful forensics forensic-parameter module against the
# published values for 101 identity-informative SNPs in 143 Filipino samples
# (Salvador et al., Forensic Sci Int Genet 2027;86:103574).
#
# The published values were produced with STRAF v2.2.2, independently of this toolkit.
# This compares the toolkit's actual output, computed from the raw genotype table, against the
# published supplementary table.
#
# Inputs
#   --rf_params     toolkit forensic-parameter sheet  (marker, Heterozygous,
#                   Homozygous, RMP, PD, PE, TPI, PIC)
#   --rf_counts     toolkit genotype-count sheet, long format (population,
#                   marker, genotype, count, n_genotyped, observed_freq)
#   --published     the paper's supplementary workbook, sheet S3
#
# Scope note: only quantities the toolkit itself reports are validated. 
#   --counts        optional: genotype count table from the raw genotype table
#                   (locus, ref, alt, n_AA, n_AB, n_BB, n_typed, n_missing)
#   --rf_popstats   optional: toolkit Population Summary Statistics output
#                   (locus, Ho, Ht) -- see section 6b
#   --rf_profile    optional: toolkit profile-specific RMP output
#                   (locus, genotype, rmp) -- see section 8
#   --rf_freqs      optional: the "Allele Frequencies" worksheet of the
#                   Population Summary Statistics output -- the frequencies the
#                   app actually used
#   --rf_rmp        optional: the RMP summary file(s) (Population, Loci Used,
#                   Random Match Probability (RMP), Reciprocal RMP). Give
#                   several comma-separated with matching --theta values, e.g.
#                   --rf_rmp a_theta0.csv,b_theta0.03.csv --theta 0,0.03
#   --population    optional: which column to read when a sheet has one per
#                   population (e.g. NCRPlus)
#
# Usage
#   Rscript validate_forensicparams.R \
#     --rf_params  ./restful_output/101iisnp_forensic_metrics_2026-12-08.xlsx@FP_NCRPlus \
#     --rf_counts  ./restful_output/101iisnp_forensic_metrics_2026-12-08@GT_NCRPlus \
#     --published  ./published/Salvador2027-mmc2.xlsx@S3 \
#     --counts     ./published/101iisnp_PH143_genotype_counts.csv \
#     --out        out/
#
# A path may carry a sheet name after "@". .csv and .tsv need no sheet and no
# extra package; .xlsx needs readxl.
#
# Outputs (in --out)
#   validation_table.csv   the manuscript's Table 2
#   validation_status.md    the same content for the repository README
#   per_locus_comparison.csv  published vs toolkit, every locus and parameter
#   session_info.txt
# =============================================================================

cfg <- list(
  rf_params  = "forensic_metrics.xlsx@FP_NCRPlus",
  rf_counts  = "forensic_metrics.xlsx@GT_NCRPlus",
  published  = "Salvador2027-mmc2.xlsx@S3",
  counts     = NA,
  rf_popstats = NA,
  rf_profile = NA,       # DNA profile: marker/locus + genotype
  rf_freqs   = NA,        # "Allele Frequencies" worksheet of Population Summary Statistics
  rf_rmp     = NA,        # RMP summary file(s); comma-separated for several theta values
  theta      = "0",       # NRC II correction(s), matching --rf_rmp order
  freq_cols  = c(locus = "", allele = "", freq = ""),  # "" = detect
  population = "",        # value column to use when a sheet has one per population
  out        = ".",
  
  # Toolkit column -> published column. The toolkit labels the per-locus match
  # probability "RMP"; the paper calls it "MP". They are the same quantity, and
  # neither is the profile-specific RMP of section 7 -- keeping the two apart is
  # the distinction the reviewers asked about, so the mapping is explicit here.
  param_map = c(Ho = "Heterozygous", PIC = "PIC", TPI = "TPI",
                PD = "PD", PE = "PE", MP = "RMP"),
  
  # Population Summary Statistics module (section 6b)
  # Column names in the Population Summary Statistics export. The app's
  # per_Locus worksheet carries Ho, Hs and Ht; only Ho is mandatory.
  popstats_map = c(Ho = "Ho", He = "Ht"),
  
  tol_locus    = 1e-6,    # published values carry six decimals
  tol_he_estimator = 1e-3,# toolkit He and published He are different estimators
  tol_identity = 1e-12    # internal algebraic identities
)

args <- commandArgs(trailingOnly = TRUE)
for (k in names(cfg)) {
  i <- match(paste0("--", k), args)
  if (!is.na(i) && i < length(args)) cfg[[k]] <- args[i + 1]
}
dir.create(cfg$out, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# 1. Reading
# -----------------------------------------------------------------------------

read_sheet <- function(spec, header = TRUE) {
  parts <- strsplit(spec, "@", fixed = TRUE)[[1]]
  path  <- parts[1]; sheet <- if (length(parts) > 1) parts[2] else 1
  if (!file.exists(path)) {
    # A spec like "book@Sheet1" with the extension left off is the usual cause.
    alt <- paste0(path, c(".xlsx", ".xls", ".csv", ".tsv", ".txt"))
    hit <- alt[file.exists(alt)]
    if (length(hit) == 1L) {
      message("Note: '", path, "' not found; using '", hit, "'.")
      path <- hit
    } else if (length(hit) > 1L) {
      stop("file not found: ", path, ". Several candidates differ only by ",
           "extension (", paste(basename(hit), collapse = ", "),
           ") -- give the extension explicitly.")
    } else {
      stop("file not found: ", path,
           if (length(parts) > 1)
             paste0(". The text after '@' is read as a sheet name, so the ",
                    "extension belongs before it: '", path, ".xlsx@", parts[2], "'.")
           else "")
    }
  }
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("reading '", path, "' needs the readxl package. Either install it ",
           "(install.packages('readxl')) or export the sheet to CSV and pass ",
           "that instead.")
    df <- readxl::read_excel(path, sheet = sheet, col_names = header,
                             .name_repair = "minimal", progress = FALSE)
    df <- as.data.frame(df, stringsAsFactors = FALSE)
  } else {
    sep <- if (grepl("\\.(tsv|txt)$", path, ignore.case = TRUE)) "\t" else ","
    df <- read.table(path, sep = sep, header = header, quote = "\"",
                     check.names = FALSE, na.strings = NULL, comment.char = "",
                     colClasses = "character", stringsAsFactors = FALSE)
  }
  names(df) <- trimws(as.character(names(df)))
  df
}

as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

# A sheet of one value per locus, either as a single value column or as one
# column per population (the app exports both shapes).
read_locus_value <- function(spec, population = "", value_candidates = NULL) {
  d <- read_sheet(spec, header = TRUE)
  nmz <- names(d)
  lcol <- nmz[tolower(nmz) %in% c("locus", "marker", "rsid", "snp")]
  lcol <- if (length(lcol)) lcol[1] else nmz[1]
  d[[lcol]] <- trimws(as.character(d[[lcol]]))
  vcol <- NA_character_
  if (!is.null(value_candidates)) {
    hit <- nmz[tolower(nmz) %in% tolower(value_candidates)]
    if (length(hit)) vcol <- hit[1]
  }
  if (is.na(vcol)) {
    others <- setdiff(nmz, lcol)
    if (nzchar(population) && population %in% others) vcol <- population
    else if (length(others) == 1L) vcol <- others[1]
    else stop("sheet '", spec, "' has several candidate value columns (",
              paste(others, collapse = ", "), "); set --population to pick one")
  }
  data.frame(locus = d[[lcol]], value = as_num(d[[vcol]]),
             column = vcol, stringsAsFactors = FALSE)
}


# Table S3 carries a title row, a two-line header and a trailing note. Find the
# header by locating "Locus", then keep the rows whose locus looks like an rsID.
load_published <- function(spec) {
  raw <- read_sheet(spec, header = FALSE)
  hdr <- which(apply(raw, 1, function(r) any(trimws(as.character(r)) == "Locus",
                                             na.rm = TRUE)))[1]
  if (is.na(hdr)) stop("could not find the header row (no cell reads 'Locus') in ", spec)
  nm <- c("panel", "locus", "chr", "pos", "ref", "alt", "p_ref", "p_alt",
          "Ho", "He", "HWE_p", "HWE_corr", "PIC", "TPI", "MP", "PD", "PE")
  if (ncol(raw) < length(nm))
    stop("sheet S3 has ", ncol(raw), " columns; expected at least ", length(nm))
  d <- raw[, seq_along(nm), drop = FALSE]; names(d) <- nm
  d <- d[grepl("^rs[0-9]+$", trimws(as.character(d$locus))), , drop = FALSE]
  d$locus <- trimws(as.character(d$locus))
  d$ref <- toupper(trimws(as.character(d$ref))); d$alt <- toupper(trimws(as.character(d$alt)))
  d$panel <- trimws(as.character(d$panel))
  for (c_ in nm[7:17]) d[[c_]] <- as_num(d[[c_]])
  if (anyDuplicated(d$locus)) stop("duplicate loci in the published table")
  message(sprintf("Published table: %d loci.", nrow(d)))
  d
}

load_rf_params <- function(spec, param_map) {
  d <- read_sheet(spec, header = TRUE)
  if (!"marker" %in% names(d)) {
    cand <- names(d)[1]
    message("No 'marker' column; using the first column ('", cand, "') as the locus.")
    names(d)[1] <- "marker"
  }
  miss <- setdiff(unname(param_map), names(d))
  if (length(miss))
    stop("toolkit parameter sheet is missing column(s): ", paste(miss, collapse = ", "),
         ". Columns found: ", paste(names(d), collapse = ", "),
         ". Adjust cfg$param_map if your build names them differently.")
  d$marker <- trimws(as.character(d$marker))
  for (c_ in unname(param_map)) d[[c_]] <- as_num(d[[c_]])
  if (anyDuplicated(d$marker)) stop("duplicate markers in the toolkit parameter sheet")
  message(sprintf("Toolkit parameters: %d markers.", nrow(d)))
  d
}

# Long format, one row per observed genotype class. Classes with a count of zero
# are absent from the sheet (rs737681 has no T/T row), so they are filled in.
load_rf_counts <- function(spec, pub) {
  d <- read_sheet(spec, header = TRUE)
  need <- c("marker", "genotype", "count")
  miss <- setdiff(need, names(d))
  if (length(miss))
    stop("toolkit genotype-count sheet is missing: ", paste(miss, collapse = ", "))
  d$marker <- trimws(as.character(d$marker))
  d$genotype <- toupper(trimws(as.character(d$genotype)))
  d$count <- as_num(d$count)
  if ("n_genotyped" %in% names(d)) d$n_genotyped <- as_num(d$n_genotyped)
  
  m <- pub[match(d$marker, pub$locus), c("ref", "alt")]
  if (anyNA(m$ref))
    stop("genotype-count sheet has markers absent from the published table: ",
         paste(utils::head(unique(d$marker[is.na(m$ref)]), 5), collapse = ", "))
  al <- strsplit(d$genotype, "/", fixed = TRUE)
  if (any(lengths(al) != 2))
    stop("genotype '", d$genotype[lengths(al) != 2][1], "' is not two alleles")
  a1 <- vapply(al, `[`, "", 1); a2 <- vapply(al, `[`, "", 2)
  bad <- !(a1 %in% c(m$ref, m$alt)) | !(a2 %in% c(m$ref, m$alt))
  nA <- (a1 == m$ref) + (a2 == m$ref)          # reference-allele dose
  cls <- ifelse(nA == 2, "n_AA", ifelse(nA == 1, "n_AB", "n_BB"))
  if (any(is.na(cls)) || any(bad))
    stop("genotype class could not be assigned against ref/alt at marker ",
         d$marker[which(bad)[1]], " (genotype '", d$genotype[which(bad)[1]], "')")
  
  loci <- unique(d$marker)
  out <- data.frame(locus = loci, n_AA = 0, n_AB = 0, n_BB = 0,
                    stringsAsFactors = FALSE)
  for (k in c("n_AA", "n_AB", "n_BB")) {
    s <- tapply(d$count[cls == k], d$marker[cls == k], sum)
    out[[k]] <- ifelse(is.na(s[out$locus]), 0, s[out$locus])
  }
  out$n_typed <- out$n_AA + out$n_AB + out$n_BB
  if ("n_genotyped" %in% names(d)) {
    ng <- tapply(d$n_genotyped, d$marker, function(x) x[1])
    out$n_genotyped <- unname(ng[out$locus])
  } else out$n_genotyped <- out$n_typed
  filled <- 3 * length(loci) - nrow(d)
  message(sprintf("Toolkit genotype counts: %d loci, %d rows (%d zero-count class%s filled).",
                  length(loci), nrow(d), filled, if (filled == 1) "" else "es"))
  out
}

# -----------------------------------------------------------------------------
# 2. Reference formulas
#
# These are STRAF's documented definitions (STRAF book, "Forensic parameters",
# https://agouy.github.io/straf_book/forensic-parameters.html), confirmed
# numerically against all 101 published rows. Section 6 recomputes the toolkit's
# parameters from its own counts with them.
#
#   PM  = sum_i (G_i)^2, G_i the frequency of genotype i at the locus.
#         Genotype frequencies are the OBSERVED ones, not Hardy-Weinberg
#         expectations: the HWE form p^4 + (2pq)^2 + q^4 differs from the
#         published values by up to 7.3e-02. The toolkit's column is named
#         "RMP"; it is this per-locus PM, not a profile-specific RMP.
#         [Jones 1972; Sensabaugh 1982; Butler 2014 pp. 264-265]
#   PD  = 1 - PM                                              [Butler 2014]
#   GD  = H_exp = n/(n-1) * (1 - sum_i p_i^2), where n is the number of GENE
#         COPIES sampled, i.e. 2N for diploids, so the factor is 2N/(2N-1).
#         For a biallelic locus 1 - sum(p_i^2) = 2pq.          [Nei 1973]
#   PIC = 1 - sum_i p_i^2 - sum_i sum_{j>i} 2 p_i^2 p_j^2;
#         biallelic: 1 - (p^2 + q^2) - 2 p^2 q^2.              [Botstein et al. 1980]
#   PE  = h^2 (1 - 2 h H^2), h the proportion of heterozygous and H the
#         proportion of homozygous individuals (H = 1 - h).    [Fisher 1951]
#   TPI = 1 / (2H), H the frequency of homozygotes.            [Butler 2014]
#
# Maximum absolute difference against Table S3 over the 101 loci, as implemented
# below: PM 7.3e-10, PD 1.1e-16, PIC 6.3e-10, TPI 6.2e-15, PE 8.9e-16,
# H_exp 8.4e-06 (the residual is rounding in the published allele frequencies).
# -----------------------------------------------------------------------------

# hierfstat's gene diversity, as returned by basic.stats()$perloc$Hs. Verified
# against hierfstat on these counts to 5.6e-16.
#
# This is NOT the estimator behind the published He. STRAF's documented gene
# diversity is N_copies/(N_copies - 1) * (1 - sum(p^2)) with N_copies = 2N, i.e.
# 2N/(2N-1) * 2pq for a biallelic locus. hierfstat uses the count of
# INDIVIDUALS and subtracts a heterozygote term: N/(N-1) * (1 - sum(p^2) -
# Ho/(2N)). Both are unbiased estimators of expected heterozygosity; on this
# panel they differ by up to 4.0e-4. So the toolkit's He is validated against
# the hierfstat formula, and compared with the published He only as a
# documented estimator difference.
hs_from_counts <- function(n_AA, n_AB, n_BB) {
  n <- n_AA + n_AB + n_BB
  p <- (n_AA + n_AB / 2) / n; q <- 1 - p
  Ho <- n_AB / n
  (n / (n - 1)) * (1 - (p^2 + q^2) - Ho / (2 * n))
}

# How many decimals does an exported column actually carry? hierfstat's
# basic.stats() rounds $perloc to 4 decimals by default, so a module that passes
# those values straight through can only ever agree to +/- 5e-5. Comparing such a
# column at 1e-6 reports a failure that is an export-precision artefact, not a
# computational disagreement -- so detect the precision and widen the tolerance
# to half a unit in the last exported decimal, saying so in the criterion.
detect_decimals <- function(x, max_dp = 12L) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_integer_)
  for (k in 0:max_dp) if (max(abs(x - round(x, k))) == 0) return(k)
  NA_integer_
}

precision_tol <- function(x, base_tol) {
  dp <- detect_decimals(x)
  if (is.na(dp)) return(list(tol = base_tol, dp = NA_integer_))
  # a hair over half a unit, so a value at exactly the rounding bound still passes
  list(tol = max(base_tol, 0.5 * 10^(-dp) * (1 + 1e-9)), dp = dp)
}

# Report the loci driving a failure.
worst_loci <- function(loci, obs, ref, tol, k = 5L) {
  d <- abs(obs - ref)
  o <- order(-d)
  o <- o[d[o] > tol]
  if (!length(o)) return("")
  paste(sprintf("%s (toolkit %.6g, reference %.6g, diff %.2e)",
                loci[o][seq_len(min(k, length(o)))], obs[o][seq_len(min(k, length(o)))],
                ref[o][seq_len(min(k, length(o)))], d[o][seq_len(min(k, length(o)))]),
        collapse = "; ")
}

params_from_counts <- function(n_AA, n_AB, n_BB) {
  n <- n_AA + n_AB + n_BB
  if (any(n == 0)) stop("a locus has no typed samples")
  fAA <- n_AA / n; fAB <- n_AB / n; fBB <- n_BB / n
  p <- fAA + fAB / 2; q <- 1 - p
  MP <- fAA^2 + fAB^2 + fBB^2
  data.frame(n = n, Ho = fAB,
             He  = (2 * n / (2 * n - 1)) * 2 * p * q,
             PIC = 1 - (p^2 + q^2) - 2 * p^2 * q^2,
             TPI = 1 / (2 * (1 - fAB)),
             MP  = MP, PD = 1 - MP,
             PE  = fAB^2 * (1 - 2 * fAB * (1 - fAB)^2))
}

# -----------------------------------------------------------------------------
# 3. Load
# -----------------------------------------------------------------------------

pub <- load_published(cfg$published)
rfp <- load_rf_params(cfg$rf_params, cfg$param_map)
rfc <- load_rf_counts(cfg$rf_counts, pub)

only_rf  <- setdiff(rfp$marker, pub$locus)
only_pub <- setdiff(pub$locus, rfp$marker)
if (length(only_rf))
  stop(length(only_rf), " marker(s) in the toolkit output are absent from the ",
       "published table: ", paste(utils::head(only_rf, 10), collapse = ", "))
if (length(only_pub))
  message(sprintf("Note: %d published locus/loci are not in the toolkit output: %s",
                  length(only_pub), paste(utils::head(only_pub, 10), collapse = ", ")))

j <- merge(pub, rfp, by.x = "locus", by.y = "marker", suffixes = c("_pub", "_rf"))
j <- j[order(match(j$locus, pub$locus)), ]
message(sprintf("Comparing %d loci.", nrow(j)))

results <- list()
add <- function(parameter, comparison, n, diff, scale, tol, source) {
  results[[length(results) + 1]] <<- data.frame(
    parameter = parameter, comparison = comparison, n = n,
    difference = diff, scale = scale,
    criterion = sprintf("%s < %g", if (scale == "relative") "rel. diff" else "max |diff|", tol),
    status = if (is.na(diff)) "not compared" else if (diff < tol) "pass" else "FAIL",
    source = source, stringsAsFactors = FALSE)
}

# -----------------------------------------------------------------------------
# 4. Per-locus agreement with the published values
# -----------------------------------------------------------------------------

per_locus <- data.frame(locus = j$locus, panel = j$panel, stringsAsFactors = FALSE)
for (pname in names(cfg$param_map)) {
  rfcol <- cfg$param_map[[pname]]
  a <- j[[if (paste0(pname, "_pub") %in% names(j)) paste0(pname, "_pub") else pname]]
  b <- j[[if (paste0(rfcol, "_rf") %in% names(j)) paste0(rfcol, "_rf") else rfcol]]
  d <- abs(a - b)
  per_locus[[paste0(pname, "_published")]] <- a
  per_locus[[paste0(pname, "_toolkit")]]   <- b
  per_locus[[paste0(pname, "_diff")]]      <- d
  add(sprintf("%s (toolkit '%s')", pname, rfcol), "toolkit vs published",
      sum(!is.na(d)), max(d, na.rm = TRUE), "absolute", cfg$tol_locus,
      "Salvador et al. Table S3 (STRAF v2.2.2)")
}
# He is not emitted by the toolkit's parameter sheet
if (!("He" %in% names(cfg$param_map)))
  add("He (forensic-parameter sheet)", "toolkit vs published", nrow(j), NA_real_,
      "absolute", cfg$tol_locus,
      "not in this sheet; He comes from Population Summary Statistics, section 6b")

# -----------------------------------------------------------------------------
# 5. Internal identities in the toolkit output
# -----------------------------------------------------------------------------

het <- j[[if ("Heterozygous_rf" %in% names(j)) "Heterozygous_rf" else "Heterozygous"]]
hom <- j[[if ("Homozygous_rf" %in% names(j)) "Homozygous_rf" else "Homozygous"]]
mp  <- j[[if (paste0(cfg$param_map[["MP"]], "_rf") %in% names(j))
  paste0(cfg$param_map[["MP"]], "_rf") else cfg$param_map[["MP"]]]]
pd  <- j[[if ("PD_rf" %in% names(j)) "PD_rf" else "PD"]]
add("Heterozygous + Homozygous = 1", "toolkit internal", nrow(j),
    max(abs(het + hom - 1)), "absolute", cfg$tol_identity, "identity")
add("PD = 1 - MP", "toolkit internal", nrow(j),
    max(abs(pd - (1 - mp))), "absolute", cfg$tol_identity, "identity")

# -----------------------------------------------------------------------------
# 6. Genotype counts, and the parameters recomputed from them
# -----------------------------------------------------------------------------

rfc <- rfc[match(j$locus, rfc$locus), ]
add("genotype class counts sum to n_genotyped", "toolkit internal", nrow(rfc),
    max(abs(rfc$n_typed - rfc$n_genotyped)), "absolute", 0.5, "identity")

rec <- params_from_counts(rfc$n_AA, rfc$n_AB, rfc$n_BB)
for (pname in names(cfg$param_map)) {
  if (!pname %in% names(rec)) next
  rfcol <- cfg$param_map[[pname]]
  b <- j[[if (paste0(rfcol, "_rf") %in% names(j)) paste0(rfcol, "_rf") else rfcol]]
  add(sprintf("%s recomputed from the toolkit's own counts", pname),
      "formula vs toolkit", nrow(rec), max(abs(rec[[pname]] - b)), "absolute",
      cfg$tol_locus, "reference formulas, section 2")
}
# He has no toolkit column, so compare the formula with the published value
add("He recomputed from counts", "formula vs published", nrow(rec),
    max(abs(rec$He - j$He)), "absolute", cfg$tol_locus,
    "reference formulas vs Table S3")

# Optional: the independently built count table
if (!is.na(cfg$counts)) {
  own <- read_sheet(cfg$counts, header = TRUE)
  need <- c("locus", "n_AA", "n_AB", "n_BB")
  miss <- setdiff(need, names(own))
  if (length(miss))
    stop("count table is missing column(s): ", paste(miss, collapse = ", "))
  for (k in c("n_AA", "n_AB", "n_BB")) own[[k]] <- as_num(own[[k]])
  own$locus <- trimws(as.character(own$locus))
  o <- own[match(j$locus, own$locus), ]
  if (anyNA(o$locus))
    stop("count table is missing loci present in the toolkit output: ",
         paste(utils::head(j$locus[is.na(o$locus)], 5), collapse = ", "))
  d <- pmax(abs(o$n_AA - rfc$n_AA), abs(o$n_AB - rfc$n_AB), abs(o$n_BB - rfc$n_BB))
  add("genotype counts (A = ref, B = alt)", "count table vs toolkit", nrow(o),
      max(d), "absolute", 0.5, cfg$counts)
  if (any(d > 0.5))
    message("  loci disagreeing on counts: ",
            paste(utils::head(j$locus[d > 0.5], 10), collapse = ", "))
} else {
  add("genotype counts (A = ref, B = alt)", "count table vs toolkit", 0L,
      NA_real_, "absolute", 0.5, "not supplied (--counts)")
}

# -----------------------------------------------------------------------------
# 6b. Population Summary Statistics module (hierfstat gene diversity)
#
# Gene diversity is computed in this module with hierfstat. One consequence for
# the comparison:
#
#   Ht   The app's "T-test per Locus" worksheet reports Ho and Ht. For a SINGLE
#        population hierfstat's Ht and Hs are identical -- Ht = (1 - sum(p^2) -
#        Ho/2n) + Hs/n and Hs = n/(n-1) * (1 - sum(p^2) - Ho/2n), so the first
#        term is Hs(n-1)/n and the two sum to Hs (verified: max |Ht - Hs| = 0
#        over the 101 loci). With more than one population they diverge and the
#        within-population Hs is the right comparison.
#
#   He   hierfstat returns Nei's unbiased gene diversity,
#        n/(n-1) * (1 - sum(p^2) - Ho/(2n)), whereas the published He is
#        STRAF's (2n/(2n-1)) * 2pq. Both are unbiased estimators of expected
#        heterozygosity and they differ by up to 4.0e-4 on this panel, so the
#        toolkit's He is validated against the hierfstat formula and only
#        cross-referenced against the published value.
# -----------------------------------------------------------------------------

if (!is.na(cfg$rf_popstats)) {
  ps <- read_sheet(cfg$rf_popstats, header = TRUE)
  lcol <- if ("locus" %in% names(ps)) "locus" else if ("marker" %in% names(ps)) "marker" else names(ps)[1]
  ps[[lcol]] <- trimws(as.character(ps[[lcol]]))
  if (!cfg$popstats_map[["Ho"]] %in% names(ps))
    stop("population-statistics sheet has no '", cfg$popstats_map[["Ho"]], "' column. ",
         "Columns found: ", paste(names(ps), collapse = ", "),
         ". Adjust cfg$popstats_map.")
  have_He  <- cfg$popstats_map[["He"]]    %in% names(ps)
  if (!have_He)
    message("Note: no '", cfg$popstats_map[["He"]], "' column; the gene-diversity rows are skipped.")
  # More than one population changes what Ht means (see below).
  popcol <- intersect(c("population", "pop", "Population"), names(ps))
  if (length(popcol) && length(unique(ps[[popcol[1]]])) > 1L)
    warning("the population-statistics file covers ", length(unique(ps[[popcol[1]]])),
            " populations. Ht equals Hs only for a single population; with more than one, ",
            "compare the within-population Hs instead.", call. = FALSE)
  ps <- ps[match(j$locus, ps[[lcol]]), ]
  if (anyNA(ps[[lcol]]))
    stop("population-statistics sheet is missing loci: ",
         paste(utils::head(j$locus[is.na(ps[[lcol]])], 5), collapse = ", "))
  for (c_ in intersect(unname(cfg$popstats_map), names(ps))) ps[[c_]] <- as_num(ps[[c_]])
  
  ps_Ho <- ps[[cfg$popstats_map[["Ho"]]]]
  ps_He <- if (have_He)  ps[[cfg$popstats_map[["He"]]]]    else NULL
  
  ptol <- precision_tol(ps_Ho, cfg$tol_locus)
  add("Ho (Population Summary Statistics)", "toolkit vs published", nrow(ps),
      max(abs(ps_Ho - j$Ho)), "absolute", ptol$tol,
      sprintf("Salvador et al. Table S3%s", if (!is.na(ptol$dp) && ptol$dp <= 6)
        sprintf("; export carries %d decimals, tolerance widened to %.1e",
                ptol$dp, ptol$tol) else ""))
  wl <- worst_loci(j$locus, ps_Ho, j$Ho, ptol$tol)
  if (nzchar(wl)) message("  Ho disagreements: ", wl)
  
  if (have_He) {
    hs <- hs_from_counts(rfc$n_AA, rfc$n_AB, rfc$n_BB)
    ptol2 <- precision_tol(ps_He, cfg$tol_locus)
    add(sprintf("%s vs hierfstat gene diversity from counts", cfg$popstats_map[["He"]]),
        "formula vs toolkit", nrow(ps), max(abs(ps_He - hs)), "absolute", ptol2$tol,
        sprintf("n/(n-1)*(1-sum(p^2)-Ho/(2n)); Ht = Hs for one population%s",
                if (!is.na(ptol2$dp) && ptol2$dp <= 6)
                  sprintf("; export carries %d decimals, tolerance widened to %.1e",
                          ptol2$dp, ptol2$tol) else ""))
    wl2 <- worst_loci(j$locus, ps_He, hs, ptol2$tol)
    if (nzchar(wl2)) message("  ", cfg$popstats_map[["He"]], " disagreements: ", wl2)
    add(sprintf("%s vs published He (different estimator)", cfg$popstats_map[["He"]]),
        "toolkit vs published", nrow(ps), max(abs(ps_He - j$He)), "absolute",
        cfg$tol_he_estimator,
        "documented difference: hierfstat gene diversity vs STRAF (2N/(2N-1))*(1-sum p^2)")
  } else {
    add("gene diversity (Ht/Hs)", "formula vs toolkit", 0L, NA_real_, "absolute",
        cfg$tol_locus, sprintf("no '%s' column in the population-statistics file",
                               cfg$popstats_map[["He"]]))
  }
  
} else {
  add("Ho (Population Summary Statistics)", "toolkit vs published", 0L, NA_real_,
      "absolute", cfg$tol_locus, "not supplied (--rf_popstats)")
  add("He vs hierfstat gene diversity from counts", "formula vs toolkit", 0L, NA_real_,
      "absolute", cfg$tol_locus, "not supplied (--rf_popstats)")
}

# -----------------------------------------------------------------------------
# 8. Profile-specific RMP
#
# Profile-specific RMP is NOT reported in Salvador et al., so unlike every other
# quantity here it has no published expected value. Two things make it checkable:
#
#   --rf_freqs   the frequencies the app used, compared against the published
#                Table S3 allele frequencies. The RMP has no published value but
#                its inputs do, so this validates what the product is built from.
#   --rf_profile + --rf_rmp
#                the app's profile and the RMP it reported. This script
#                recomputes the product under NRC II recommendation 4.2 and
#                compares, localising any disagreement to a locus. It is an
#                independent re-implementation of a documented formula, not an
#                external tool, and is labelled as such in the output.
#
# The summary file alone cannot be checked: one number, no profile, no per-locus
# detail. All three inputs are needed.
# -----------------------------------------------------------------------------

# NRC II recommendation 4.2 genotype probabilities; theta = 0 gives Hardy-Weinberg.
# dose = copies of the reference allele (2 = AA, 1 = AB, 0 = BB).
geno_freq_hwe <- function(p, dose, theta = 0) {
  q <- 1 - p
  den <- (1 + theta) * (1 + 2 * theta)
  ifelse(dose == 1,
         2 * (theta + (1 - theta) * p) * (theta + (1 - theta) * q) / den,
         ifelse(dose == 2,
                (2 * theta + (1 - theta) * p) * (3 * theta + (1 - theta) * p) / den,
                (2 * theta + (1 - theta) * q) * (3 * theta + (1 - theta) * q) / den))
}

# Profile genotypes may be nucleotides ("A/G") or reference-allele dose coding
# ("AA"/"AB"/"BB"). Both are accepted; nucleotides are mapped with ref/alt.
genotype_dose <- function(g, ref, alt, loci) {
  g <- toupper(trimws(as.character(g)))
  g[g %in% c("", "NA", "./.", ".", "-")] <- NA_character_
  dose <- rep(NA_integer_, length(g))
  dose[g %in% c("AA")] <- 2L; dose[g %in% c("AB", "BA")] <- 1L; dose[g %in% c("BB")] <- 0L
  nuc <- grepl("^[ACGT][/|]?[ACGT]$", g) & is.na(dose)
  if (any(nuc, na.rm = TRUE)) {
    a <- substr(gsub("[/|]", "", g[which(nuc)]), 1, 1)
    b <- substr(gsub("[/|]", "", g[which(nuc)]), 2, 2)
    r <- ref[which(nuc)]; v <- alt[which(nuc)]
    bad <- !(a %in% c(r, v)) | !(b %in% c(r, v))
    if (any(bad))
      stop("profile genotype at ", loci[which(nuc)][which(bad)[1]],
           " ('", g[which(nuc)][which(bad)[1]], "') uses alleles that are neither the ",
           "reference nor the alternative for that marker")
    dose[which(nuc)] <- as.integer((a == r) + (b == r))
  }
  unresolved <- !is.na(g) & is.na(dose)
  if (any(unresolved))
    stop("unrecognised genotype '", g[which(unresolved)[1]], "' at ",
         loci[which(unresolved)[1]], "; expected AA/AB/BB or two nucleotides")
  dose
}

# The "Allele Frequencies" worksheet, in whichever shape it is exported.
load_rf_freqs <- function(spec, pub, cfg) {
  d <- read_sheet(spec, header = TRUE)
  nmz <- names(d)
  pick <- function(cands) { h <- nmz[tolower(nmz) %in% tolower(cands)]; if (length(h)) h[1] else NA }
  lcol <- if (nzchar(cfg$freq_cols[["locus"]])) cfg$freq_cols[["locus"]] else
    pick(c("locus", "marker", "snp", "rsid", "markers"))
  if (is.na(lcol)) stop("allele-frequency sheet: no locus/marker column. Columns found: ",
                        paste(nmz, collapse = ", "))
  d[[lcol]] <- trimws(as.character(d[[lcol]]))
  acol <- if (nzchar(cfg$freq_cols[["allele"]])) cfg$freq_cols[["allele"]] else pick(c("allele", "base"))
  fcol <- if (nzchar(cfg$freq_cols[["freq"]]))   cfg$freq_cols[["freq"]]   else
    pick(c("frequency", "freq", "allele_frequency", "p", "proportion"))
  m <- pub[match(d[[lcol]], pub$locus), c("ref", "alt")]
  
  if (!is.na(acol) && !is.na(fcol)) {                     # long: locus, allele, frequency
    al <- toupper(trimws(as.character(d[[acol]])))
    fr <- as_num(d[[fcol]])
    keep <- !is.na(m$ref)
    out <- data.frame(locus = unique(d[[lcol]][keep]), stringsAsFactors = FALSE)
    rr <- pub$ref[match(out$locus, pub$locus)]
    idx <- paste(d[[lcol]], al)
    out$p_ref <- fr[match(paste(out$locus, rr), idx)]
    shape <- sprintf("long (%s, %s, %s)", lcol, acol, fcol)
  } else if (any(grepl("\\.[ACGTacgt]$", d[[lcol]]))) {
    # "locus.allele" rows with one value column per population, e.g. marker =
    # rs1490413.A and a column named NCRPlus. This is what the app's
    # AlleleFrequencies worksheet exports.
    others <- setdiff(nmz, lcol)
    vcol <- if (nzchar(cfg$population) && cfg$population %in% others) cfg$population
    else if (length(others) == 1L) others[1]
    else stop("allele-frequency sheet has several value columns (",
              paste(others, collapse = ", "), "); set --population to pick one")
    loc <- sub("\\.[ACGTacgt]$", "", d[[lcol]])
    al  <- toupper(sub("^.*\\.([ACGTacgt])$", "\\1", d[[lcol]]))
    fr  <- as_num(d[[vcol]])
    rr  <- pub$ref[match(loc, pub$locus)]
    keep <- !is.na(rr) & al == rr
    out <- data.frame(locus = loc[keep], p_ref = fr[keep], stringsAsFactors = FALSE)
    shape <- sprintf("locus.allele rows, population column '%s'", vcol)
  } else if (all(c("A", "C", "G", "T") %in% toupper(nmz))) {   # wide: one column per base
    cols <- setNames(nmz[match(c("A","C","G","T"), toupper(nmz))], c("A","C","G","T"))
    out <- data.frame(locus = d[[lcol]], stringsAsFactors = FALSE)
    out$p_ref <- vapply(seq_len(nrow(d)), function(i) {
      r <- m$ref[i]; if (is.na(r)) NA_real_ else as_num(d[[cols[[r]]]][i]) }, numeric(1))
    shape <- "wide (one column per nucleotide)"
  } else {
    stop("allele-frequency sheet: cannot tell the layout. Expected either an allele ",
         "column plus a frequency column, or one column per nucleotide. Columns found: ",
         paste(nmz, collapse = ", "), ". Set cfg$freq_cols to name them explicitly.")
  }
  out <- out[!is.na(out$p_ref), , drop = FALSE]
  if (max(out$p_ref, na.rm = TRUE) > 1.0001) {
    out$p_ref <- out$p_ref / 100
    message("Allele frequencies look like percentages; divided by 100.")
  }
  message(sprintf("Allele frequencies: %d loci, %s layout.", nrow(out), shape))
  out
}

if (!is.na(cfg$rf_profile)) {
  prof <- read_sheet(cfg$rf_profile, header = TRUE)
  pl <- intersect(c("locus", "marker", "Locus", "Marker", "SNP"), names(prof))
  gl <- intersect(c("genotype", "Genotype", "gt", "call", "alleles"), names(prof))
  if (!length(pl) || !length(gl))
    stop("profile file needs a marker/locus column and a genotype column. Columns found: ",
         paste(names(prof), collapse = ", "))
  prof[[pl[1]]] <- trimws(as.character(prof[[pl[1]]]))
  pr <- data.frame(locus = prof[[pl[1]]], gt_raw = prof[[gl[1]]], stringsAsFactors = FALSE)
  pr <- pr[pr$locus %in% pub$locus, , drop = FALSE]
  if (!nrow(pr)) stop("no profile locus matches the published table")
  mk <- pub[match(pr$locus, pub$locus), ]
  pr$dose <- genotype_dose(pr$gt_raw, mk$ref, mk$alt, pr$locus)
  typed <- !is.na(pr$dose)
  message(sprintf("Profile: %d markers, %d typed.", nrow(pr), sum(typed)))
  
  # (C) the app's frequencies against the published ones
  if (!is.na(cfg$rf_freqs)) {
    fq <- load_rf_freqs(cfg$rf_freqs, pub, cfg)
    both <- intersect(fq$locus, pub$locus)
    pa <- fq$p_ref[match(both, fq$locus)]; pb <- pub$p_ref[match(both, pub$locus)]
    pt <- precision_tol(pa, cfg$tol_locus)
    add("allele frequencies used by the app", "toolkit vs published", length(both),
        max(abs(pa - pb)), "absolute", pt$tol,
        sprintf("Table S3 p(ref)%s", if (!is.na(pt$dp) && pt$dp <= 6)
          sprintf("; export carries %d decimals, tolerance widened to %.1e", pt$dp, pt$tol) else ""))
    wl <- worst_loci(both, pa, pb, pt$tol)
    if (nzchar(wl)) message("  allele-frequency disagreements: ", wl)
    p_use <- fq$p_ref[match(pr$locus, fq$locus)]
    if (anyNA(p_use[typed]))
      stop("the allele-frequency sheet does not cover every typed profile locus: ",
           paste(utils::head(pr$locus[typed][is.na(p_use[typed])], 5), collapse = ", "))
  } else {
    add("allele frequencies used by the app", "toolkit vs published", 0L, NA_real_,
        "absolute", cfg$tol_locus, "not supplied (--rf_freqs)")
    p_use <- pub$p_ref[match(pr$locus, pub$locus)]
    message("Note: --rf_freqs not supplied; recomputation falls back to the published frequencies.")
  }
  
  # (B) recompute the product under NRC II at each theta and compare with the app
  if (!is.na(cfg$rf_rmp)) {
    rmp_files <- trimws(strsplit(as.character(cfg$rf_rmp), ",", fixed = TRUE)[[1]])
    thetas    <- as.numeric(trimws(strsplit(as.character(cfg$theta), ",", fixed = TRUE)[[1]]))
    if (length(thetas) == 1L) thetas <- rep(thetas, length(rmp_files))
    if (length(thetas) != length(rmp_files))
      stop("--theta must give one value per --rf_rmp file")
    for (k in seq_along(rmp_files)) {
      rs <- read_sheet(rmp_files[k], header = TRUE)
      rcol <- grep("random match probability|^rmp$", names(rs), ignore.case = TRUE)
      if (!length(rcol)) stop("no RMP column in ", rmp_files[k], ". Columns: ",
                              paste(names(rs), collapse = ", "))
      reported <- as_num(rs[[rcol[1]]])[1]
      lab <- sprintf("theta = %g", thetas[k])
      
      gf <- geno_freq_hwe(p_use[typed], pr$dose[typed], thetas[k])
      expected <- exp(sum(log(gf)))      # log-sum: 94 loci underflow a plain product
      add(sprintf("profile RMP, %s (%d loci)", lab, sum(typed)),
          "re-implementation vs toolkit", sum(typed),
          abs(reported - expected) / expected, "relative", 1e-6,
          sprintf("NRC II rec. 4.2 recomputed from %s; NOT an external tool",
                  if (is.na(cfg$rf_freqs)) "published frequencies" else "the app's own frequencies"))
      message(sprintf("Profile RMP %s: app %.6e | recomputed %.6e | ratio %.6f",
                      lab, reported, expected, reported / expected))
      
      lcol2 <- grep("loci used", names(rs), ignore.case = TRUE)
      if (length(lcol2))
        add(sprintf("loci used, %s", lab), "toolkit internal", sum(typed),
            abs(as_num(rs[[lcol2[1]]])[1] - sum(typed)), "absolute", 0.5,
            "reported count vs typed markers in the profile")
      rcp <- grep("reciprocal", names(rs), ignore.case = TRUE)
      if (length(rcp))
        add(sprintf("reciprocal RMP, %s", lab), "toolkit internal", 1L,
            abs(as_num(rs[[rcp[1]]])[1] * reported - 1), "absolute", 1e-6,
            "reciprocal x RMP = 1")
    }
  } else {
    add("profile RMP", "re-implementation vs toolkit", 0L, NA_real_, "relative", 1e-6,
        "not supplied (--rf_rmp)")
  }
  
} else {
  add("profile-specific RMP", "re-implementation vs toolkit", 0L, NA_real_, "relative",
      1e-6, "not supplied (--rf_profile)")
}

# -----------------------------------------------------------------------------
# 9. Output
# -----------------------------------------------------------------------------

table2 <- do.call(rbind, results)
write.csv(table2, file.path(cfg$out, "validation_table.csv"), row.names = FALSE)
write.csv(per_locus, file.path(cfg$out, "per_locus_comparison.csv"), row.names = FALSE)

fmt <- function(x, s) ifelse(is.na(x), "--", sprintf("%.3g", x))
md <- c("# Validation status",
        "",
        sprintf("Generated by `validate_forensicparams.R` on %s.", format(Sys.Date())),
        "",
        "Expected values: per-locus parameters from Table S3 of Salvador et al., Forensic Sci",
        "Int Genet 2027;86:103574, computed there with STRAF v2.2.2",
        "independently of this toolkit.",
        "Observed values are the toolkit's output for the same 143 samples and 101 markers.",
        "",
        "| Check | Comparison | n | Difference | Criterion | Status |",
        "|---|---|---|---|---|---|",
        sprintf("| %s | %s | %d | %s | %s | %s |",
                table2$parameter, table2$comparison, table2$n,
                fmt(table2$difference, table2$scale), table2$criterion, table2$status),
        "",
        sprintf("Overall: %d pass, %d fail, %d not compared.",
                sum(table2$status == "pass"), sum(table2$status == "FAIL"),
                sum(table2$status == "not compared")))
writeLines(md, file.path(cfg$out, "validation_status.md"))
writeLines(capture.output(sessionInfo()), file.path(cfg$out, "session_info.txt"))

cat("\n")
print(table2[, c("parameter", "comparison", "n", "difference", "status")], row.names = FALSE)
cat(sprintf("\n%d pass, %d fail, %d not compared.\n",
            sum(table2$status == "pass"), sum(table2$status == "FAIL"),
            sum(table2$status == "not compared")))
if (any(table2$status == "FAIL"))
  stop(sprintf("%d check(s) FAILED: %s", sum(table2$status == "FAIL"),
               paste(table2$parameter[table2$status == "FAIL"], collapse = ", ")))
