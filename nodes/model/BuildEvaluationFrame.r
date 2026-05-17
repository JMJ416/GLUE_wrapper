# BuildEvaluationFrame.r
# Creates OD/Evaluation_Frame_<Round>.txt with EPIC variable bases (…M / …S columns).
# Observations: DIR_DATA/Observations.txt  (values)
#               DIR_DATA/Observations.csv  (Column name;Definition;Unit;Group)

BuildEvaluationFrame <- function(
  DIR_RESULT,
  DIR_DATA,
  RoundOfGLUE,
  obs_line = NULL,
  var_order
) {
  stopifnot(dir.exists(DIR_RESULT), dir.exists(DIR_DATA))

  # ---------- 0) helpers ----------
  .doy <- function(xPOSIX) as.integer(format(xPOSIX, "%j"))
  .parse_date <- function(x, fmt) {
    # robust parse for "dd/mm/yyyy" with possible leading/trailing spaces
    as.POSIXct(x, format = fmt, tz = "UTC")
  }

  # ---------- 1) read observations units ----------
  obs_csv_path <- file.path(DIR_DATA, "Observations.csv")
  if (!file.exists(obs_csv_path)) stop("Missing ", obs_csv_path)

  # Observations.csv uses semicolons
  units_tbl <- utils::read.csv(obs_csv_path, header = TRUE, sep = ";", stringsAsFactors = FALSE)

  # Normalize column names in units table
  names(units_tbl) <- trimws(names(units_tbl))
  if (!all(c("Parameter","Unit") %in% names(units_tbl))) {
    # fallback if different capitalization
    colnames(units_tbl) <- sub("name", "name", colnames(units_tbl), ignore.case = TRUE)
  }
  col_name_col <- grep("^Parameter$", names(units_tbl), ignore.case = TRUE, value = TRUE)[1]
  unit_col     <- grep("^Unit$", names(units_tbl), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(col_name_col) || is.na(unit_col)) stop("Observations.csv must contain 'Parameter' and 'Unit' columns.")

  unit_map <- stats::setNames(trimws(units_tbl[[unit_col]]), trimws(units_tbl[[col_name_col]]))

  # ---------- 2) build observed M values in PCSE target units ----------
  # We’ll create an aggregated 1-row observation in target units.
# ---------- 2) build multi-row ObsRow (no aggregation; keep site/year labels) ----------
.coalesce_num <- function(x) suppressWarnings(as.numeric(ifelse(is.na(x) | x == "", NA, x)))

# Helpers that read a column (if present) and apply unit-aware conversion per row
as_doy <- function(x, unit_tag) {
  fmt <- unit_map[[unit_tag]]
  if (!is.na(fmt) && grepl("dd/mm/yyyy", fmt, ignore.case = TRUE)) {
    dt <- .parse_date(x, "%d/%m/%Y")
    .doy(dt)
  } else {
    .coalesce_num(x)  # already DOY or numeric-ish
  }
}
as_kgha <- function(x, unit_tag) {
  v <- .coalesce_num(x)
  fmt <- unit_map[[unit_tag]]
  if (!is.na(fmt) && grepl("^g\\s*m-2$", fmt)) v; # assume kg/ha
}

# Per-row converted measurements
ObsM <- list()
ObsM$Number <- obs_line$Number
ObsM$Site <- obs_line$Site
ObsM$HarvestYear <- obs_line$HarvestYear

for (name in names(unit_map)) {
  if (grepl("BBCH", name)) {
    DateM <- paste0(name, "M")
    ObsM[[DateM]] <- as_doy(obs_line[[name]], name)
  } else if (grepl("Grain", name) || grepl("mass", name)) {
    massM <- paste0(name, "M")
    ObsM[[massM]] <- as_kgha(obs_line[[name]], name)
  } 
}
ObsRowM <- data.frame(.row = 1L)  # seed a single row
for (nm in names(ObsM)) {
  val <- ObsM[[nm]]
  ObsRowM[1, nm] <- if (is.null(val) || length(val) == 0) NA else val[[1]]
}
ObsRowM$.row <- NULL

# ---------- 3) General build of SimRows (keyed site–year) and Evaluation ----------
var_agg   <- if (!exists("var_agg") || is.null(var_agg)) list() else var_agg

# --- Helpers (generic and safe) ---
.is_dt <- function() {
  # prefer namespace check over ".packages()" so we don't require 'library(data.table)'
  requireNamespace("data.table", quietly = TRUE)
}

.read_csv <- function(path) {
  if (.is_dt()) {
    df <- data.table::fread(path, na.strings = c("NA", "", "NaN"))
    df <- as.data.frame(df)
  } else {
    df <- utils::read.csv(path,
                          stringsAsFactors = FALSE,
                          na.strings = c("NA", "", "NaN"),
                          check.names = FALSE)
  }
  df
}
.first_scalar <- function(x) {
  y <- x[!is.na(x)]
  if (length(y) == 0) return(NA_real_)
  unique(y)[1]
}
.last_non_na <- function(x) {
  i <- which(!is.na(x))
  if (length(i) == 0) return(NA_real_)
  x[max(i)]
}
.default_agg_for <- function(varname) {
  if (grepl("^Date", varname)) return(.first_scalar)  # any Date* variable: take first stable value
  return(.last_non_na)                               # default for numerics: end-of-season
}
.apply_agg <- function(varname, vec) {
  f <- var_agg[[varname]]
  if (is.null(f)) f <- .default_agg_for(varname)
  out <- tryCatch(f(vec), error = function(e) NA_real_)
  out
}

# --- Discover run folders ---
runs_root <- file.path(DIR_RESULT, "runs")
run_dirs  <- list.dirs(runs_root, full.names = TRUE, recursive = FALSE)

# helper: force any scalar/empty to length-1 (NA if empty)
.scalarize1 <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA)
  if (length(x) > 1) x <- x[[1]]
  # ensure atomic, not list
  if (is.list(x)) x <- unlist(x, use.names = FALSE)
  x
}

# --- Summarise one run into a single row of simulated values with 'S' suffix ---
.summarise_run_generic <- function(run_dir) {
  csv <- file.path(run_dir, "parsed_outputs.csv")
  if (!file.exists(csv)) return(NULL)

  df <- .read_csv(csv)

  # Build named list of simulated scalars for variables in var_order present in df
  present  <- intersect(var_order, names(df))
  
  sim_vals <- setNames(vector("list", length(present)), present)
  for (v in present) sim_vals[[v]] <- .scalarize1(.apply_agg(v, df[[v]]))

  # Assemble row: keys + 'S' suffixed simulated columns
  out <- data.frame(
    Site        = as.character(ObsRowM$Site),
    HarvestYear = as.integer(ObsRowM$HarvestYear),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (length(sim_vals)) {
    # normalize all to length-1 first
    sim_vals <- lapply(sim_vals, .scalarize1)

    Sdf <- as.data.frame(sim_vals, check.names = FALSE, stringsAsFactors = FALSE)
    names(Sdf) <- paste0(names(Sdf), "S")
    out <- cbind(out, Sdf, stringsAsFactors = FALSE)
  }

  out
}

# --- Build SimRows over all run folders ---
SimRows_list <- lapply(run_dirs, .summarise_run_generic)

# drop NULLs (failed/missing runs)
SimRows_list <- Filter(Negate(is.null), SimRows_list)
if (length(SimRows_list) == 0L) stop("No valid runs found under: ", runs_root)

SimRows <- do.call(rbind, SimRows_list)
rownames(SimRows) <- NULL

# Keep only rows with non-missing keys; normalise types
SimRows <- SimRows[!is.na(SimRows$Site) & !is.na(SimRows$HarvestYear), , drop = FALSE]
SimRows$Site        <- as.character(SimRows$Site)
SimRows$HarvestYear <- as.integer(SimRows$HarvestYear)
# SimRows <- unique(SimRows)

#print("Sim --------------------\n")
#print(SimRows)


# Re-merge to carry RUN/X.RUN through (keeps your keyed join semantics)
join_by <- intersect(names(SimRows), names(ObsRowM))
m_cols <- grep("M$", names(ObsRowM), value = TRUE)
s_cols <- grep("S$", names(SimRows), value = TRUE)

sim_sub <- SimRows[, unique(c(join_by, s_cols)), drop = FALSE]
obs_sub <- ObsRowM[, unique(c(join_by, m_cols)), drop = FALSE]

Evaluation <- merge(
  x = sim_sub,
  y = obs_sub,
  by = join_by,
  all.x = TRUE,
  all.y = FALSE,
  sort = FALSE
)
# drop site and year
Evaluation_body <- Evaluation[, c(m_cols, s_cols), drop = FALSE]
Evaluation <- cbind(
  `X.RUN` = 1L,
  RUN     = seq_len(nrow(Evaluation_body)),
  Evaluation_body,
  stringsAsFactors = FALSE
)
#print("Eval --------------------\n")
#print(Evaluation)

  # ---------- 5) sanity & guidance ----------
  # Warn if any included variable has all-NA observations -> advise setting Flag=0 in MeasurementVariance_All.csv
  for (v in var_order) {
    mv <- Evaluation[[paste0(v, "M")]]
    if (all(is.na(mv))) {
      warning("Observations missing for variable '", v, "'. ",
              "Either provide values in Observations.txt or set Flag=0 in MeasurementVariance_All.csv.")
    }
  }

  # ---------- 6) write out ----------
  out_file <- file.path(DIR_RESULT, sprintf("EvaluateFrame_%d.txt", as.integer(RoundOfGLUE)))
  utils::write.table(Evaluation, out_file, row.names = FALSE)
  invisible(Evaluation)
}
