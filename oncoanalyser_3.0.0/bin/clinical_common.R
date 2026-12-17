# Shared helpers for the clinical scripts; staged as a path() input so it is part of the task hash

# day_interval from an ARGO JSON date string; diagnosis is day 0 (negative = before)
parse_day_interval <- function(x) {
  x <- as.character(x)
  m <- regmatches(x, regexpr('"day_interval"\\s*:\\s*(-?[0-9]+)', x))
  if (length(m) == 0 || nchar(m) == 0) return(NA_real_)
  as.numeric(sub('"day_interval"\\s*:\\s*(-?[0-9]+)', '\\1', m))
}

# Flatten a JSON array string to a comma-separated string: ["Surgery"] → Surgery
clean_json_array <- function(x) {
  x <- gsub('\\[|\\]', '', x)
  x <- gsub('"', '', x)
  trimws(x)
}

# MOHCCN map CSV → named vector (value → code): first 3 columns, empty rows skipped, both sides trimmed
read_mohccn_map <- function(filepath) {
  if (is.null(filepath) || !file.exists(filepath)) return(NULL)
  raw <- read.csv(filepath, header=FALSE, skip=1, stringsAsFactors=FALSE, fill=TRUE)
  raw <- raw[, 1:3, drop=FALSE]
  colnames(raw) <- c("full_str", "value", "code")
  raw <- raw[nchar(trimws(raw$value)) > 0, ]
  setNames(trimws(raw$code), trimws(raw$value))
}

# Reverse a read_mohccn_map() map into code → label
reverse_mohccn_map <- function(map) {
  if (is.null(map)) return(NULL)
  setNames(names(map), map)
}

# Look up values in a MOHCCN map; returns NA_character_ where there is no match or empty code.
apply_mohccn_map <- function(values, map) {
  if (is.null(map)) return(rep(NA_character_, length(values)))
  result <- map[as.character(values)]
  result[is.na(result) | result == ""] <- NA_character_
  names(result) <- NULL
  result
}

# ICD-O codes → labels at the C+2-digit parent ("C22.0"/"C220" → "C22"); code lists join with "; ", unmatched dropped
apply_ps_label <- function(codes, reversed_map) {
  if (is.null(reversed_map)) return(rep(NA_character_, length(codes)))
  vapply(as.character(codes), function(value) {
    if (is.na(value)) return(NA_character_)
    prefixes <- sub("^(C\\d{2}).*", "\\1", trimws(strsplit(value, ",", fixed = TRUE)[[1]]))
    labels   <- unname(reversed_map[prefixes])
    labels   <- labels[!is.na(labels) & labels != ""]
    if (length(labels) == 0) NA_character_ else paste(labels, collapse = "; ")
  }, character(1), USE.NAMES = FALSE)
}

# ── OncoTree type from ICD code + ICD-O morphology (kit table from bin/build_oncotree_map.py) ──
read_oncotree_map <- function(filepath) {
  if (is.null(filepath) || !file.exists(filepath)) return(NULL)
  read.delim(filepath, colClasses = "character", na.strings = "", quote = "")
}

# First row of (code, morphology), (site, morphology), (code, "*"), (site, "*"); NA columns when unmapped or no table
apply_oncotree_map <- function(icd_codes, morphology, map) {
  n   <- length(icd_codes)
  out <- data.frame(oncotree_code = rep(NA_character_, n), cancer_type = NA_character_, cancer_type_detailed = NA_character_)
  if (is.null(map) || n == 0) return(out)
  flat  <- gsub(".", "", toupper(trimws(icd_codes)), fixed = TRUE)
  valid <- !is.na(flat) & grepl("^[CD]\\d{2,}$", flat)
  site  <- substr(flat, 1, 3)
  # A 3-character code (C56) names the whole site: ICD-O's NOS subsite C56.9
  code  <- paste0(site, ".", ifelse(nchar(flat) > 3, substring(flat, 4), "9"))
  morph <- trimws(rep_len(if (is.null(morphology)) NA_character_ else morphology, n))
  keys  <- paste(map$ICD_CODE, map$ICDO_MORPHOLOGY, sep = "\t")
  idx   <- rep(NA_integer_, n)
  for (key in list(paste(code, morph, sep = "\t"), paste(site, morph, sep = "\t"),
                   paste(code, "*", sep = "\t"),   paste(site, "*", sep = "\t"))) {
    hit <- match(key, keys)
    idx[is.na(idx)] <- hit[is.na(idx)]
  }
  idx[!valid] <- NA
  out$oncotree_code        <- map$ONCOTREE_CODE[idx]
  out$cancer_type          <- map$CANCER_TYPE[idx]
  out$cancer_type_detailed <- map$CANCER_TYPE_DETAILED[idx]
  out
}

# ── Sample linking: only Total DNA solid-tissue tumours with an -<n>[A-Z]*[DR]T suffix become sample rows ──
is_cbio_sample <- function(reg) {
  reg$sample_type               == "Total DNA" &
  reg$tumour_normal_designation == "Tumour" &
  reg$specimen_tissue_source    == "Solid tissue" &
  grepl("-\\d+[A-Z]*[DR]T$", reg$submitter_sample_id)
}

# Genomic linking file (subject_id TAB sample_id): filters to genomic subjects and gives their sample IDs
read_genomic_subjects <- function(filepath) {
  read.table(filepath, header=TRUE, sep="\t", stringsAsFactors=FALSE, colClasses="character")
}

MISSING_SAMPLE_HINT <- ". sample_id must be the DNA tumour's clinical submitter_sample_id, not <subject_id>-T (bin/generate_samplesheet.py --sample_registrations fills it in)"

# Registrations of exactly the genomic samples (sample_id = submitter_sample_id); stops on any that can't be linked
link_genomic_samples <- function(reg, genomic) {
  ids <- genomic$sample_id
  reg_ids <- as.character(reg$submitter_sample_id)
  fail <- function(what, bad, hint = "") stop(sprintf("Genomic sample_id(s) %s: %s%s", what, paste(sort(unique(bad)), collapse = ", "), hint), call. = FALSE)

  missing <- setdiff(ids, reg_ids)
  if (length(missing)) fail("not found in sample_registrations submitter_sample_id", missing, MISSING_SAMPLE_HINT)

  link <- reg[reg_ids %in% ids, ]
  link <- link[!duplicated(link$submitter_sample_id), ]
  not_dna_tumour <- !(link$sample_type == "Total DNA" & link$tumour_normal_designation == "Tumour")
  if (any(not_dna_tumour)) fail("not registered as a Total DNA tumour", link$submitter_sample_id[not_dna_tumour])

  donor_of <- setNames(genomic$subject_id, ids)
  other_donor <- as.character(link$submitter_donor_id) != donor_of[as.character(link$submitter_sample_id)]
  if (any(other_donor)) fail("registered to a donor other than their subject_id", link$submitter_sample_id[other_donor])
  link
}

# Bind data frames with different columns, filling missing ones with NA
rbind_fill <- function(df_list) {
  df_list <- Filter(function(d) !is.null(d) && nrow(d) > 0, df_list)
  if (length(df_list) == 0) return(NULL)
  all_cols <- unique(unlist(lapply(df_list, names)))
  aligned  <- lapply(df_list, function(d) {
    missing <- setdiff(all_cols, names(d))
    for (col in missing) d[[col]] <- NA
    d[, all_cols, drop = FALSE]
  })
  do.call(rbind, aligned)
}
