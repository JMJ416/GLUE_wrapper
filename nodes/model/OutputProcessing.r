# -------- helpers (unchanged) --------
#.doy <- function(xPOSIX) as.integer(format(xPOSIX, "%j"))

.find_header <- function(lines, required_cols) {
  rx_all <- paste0("(?i)\\b", paste(required_cols, collapse="\\b.*\\b"), "\\b")
  idx <- grep(rx_all, lines, perl = TRUE)
  if (length(idx)) idx[1] else NA_integer_
}

# -------- PCSE parser (new) --------
# Reads daily PCSE CSV ("output.csv") with at least: day/date, DVS, TAGP, TWSO
parse_PCSE <- function(dir_path, filename = "output.csv") {
  p <- file.path(dir_path, filename)
  if (!file.exists(p)) stop("PCSE output not found: ", p)

  df <- utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
  nms <- tolower(trimws(names(df)))

  col_pick <- function(patterns, required = TRUE) {
    hit <- which(vapply(patterns, function(rx) any(grepl(rx, nms, ignore.case = TRUE)),
                         logical(1)))[1]
    if (is.na(hit)) {
      if (required) stop("Missing required column matching any of: ",
                         paste(patterns, collapse = " | "))
      return(NULL)
    }
    nm <- names(df)[grepl(patterns[hit], nms, ignore.case = TRUE)][1]
    df[[nm]]
  }
  
  

  day_raw <- col_pick(c("^day$", "^date$"))
  dvs     <- as.numeric(col_pick(c("^dvs$")))
  tagp    <- as.numeric(col_pick(c("^tagp$")))
  twso    <- as.numeric(col_pick(c("^wso$"))) # 260216: twso -> wso

  # Normalise date to POSIXct (UTC) mirroring original structure
  to_date <- function(x) {
    if (inherits(x, "Date")) return(as.POSIXct(x, tz = "UTC"))
    x <- as.character(x)
    d1 <- suppressWarnings(as.POSIXct(x, tz = "UTC"))                 # ISO-friendly
    d2 <- suppressWarnings(as.POSIXct(as.Date(x), tz = "UTC"))        # fallback
    ifelse(!is.na(d1), d1, d2)
  }
  dates <- to_date(day_raw)
  if (all(is.na(dates))) stop("Could not parse 'day'/'date' column into dates.")

  # Heading (BBCH55) = first DVS >= 1; Maturity (BBCH90) = first DVS >= 2
  bbch55_doy <- which(dvs >= 1)[1]
  bbch90_doy <- which(dvs >= 2)[1]

  #bbch55_doy <- if (!is.na(idx_head)) .doy(dates[idx_head]) else NA_integer_
  #bbch90_doy <- if (!is.na(idx_matu)) .doy(dates[idx_matu]) else NA_integer_

  # Build daily frame in the same shape as original downstream expects
  data.frame(
    Date         = dates,
    #N_in_biomass = rep(NA_real_, length(dates)),  # PCSE daily export does not include this by default
    Biomass      = tagp,
    Grain_Yield  = twso,
    Date_BBCH55  = rep(bbch55_doy, length(dates)),
    Date_BBCH90  = rep(bbch90_doy, length(dates)),
    stringsAsFactors = FALSE
  )
}

# -------- main (signature unchanged) --------
OutputProcessing <- function(DIR_EXEC, DIR_RESULT, CropName, RoundOfGLUE, ModelRunNumber) {
  
  # 2) stage raw & parsed outputs for this run (same run_dir pattern)
  run_dir <- file.path(DIR_RESULT, "runs",
                       sprintf("%s_%02d_%04d", CropName, RoundOfGLUE, ModelRunNumber))
  dir.create(run_dir, showWarnings = FALSE, recursive = TRUE)

  # Copy raw PCSE CSV into the run folder for traceability
  src_csv <- file.path(DIR_EXEC, "output.csv")
  daily <- data.frame(
    Date         = as.POSIXct(NA, tz = "UTC"),
    Biomass      = -99,
    Grain_Yield  = -99,
    Date_BBCH55  = -99L,
    Date_BBCH90  = -99L,
    stringsAsFactors = FALSE
  )

  if (file.exists(src_csv)) {
    file.copy(src_csv, file.path(run_dir, "output.csv"), overwrite = TRUE)
    daily <- parse_PCSE(run_dir, "output.csv")
  } else {
    message(sprintf("[placeholder] %s_%02d_%04d", CropName, RoundOfGLUE, ModelRunNumber))
  }

  # ensure a 12/31 row (end-of-year snapshot) — mimic original behaviour
  yr_end <- tryCatch(as.integer(format(max(daily$Date, na.rm = TRUE), "%Y")),
                     error = function(e) NA_integer_)
  if (!is.na(yr_end)) {
    dec31 <- as.POSIXct(paste0(yr_end, "1231"), format = "%Y%m%d", tz = "UTC")
    if (!any(daily$Date == dec31)) {
      daily <- rbind(daily, data.frame(
        Date         = dec31,
        #N_in_biomass = tail(daily$N_in_biomass, 1),
        Biomass      = tail(daily$Biomass, 1),
        Grain_Yield  = tail(daily$Grain_Yield, 1),
        Date_BBCH55  = tail(daily$Date_BBCH55, 1),
        Date_BBCH90  = tail(daily$Date_BBCH90, 1),
        stringsAsFactors = FALSE
      ))
    }
  }

  # Write parsed outputs (same filename as before)
  utils::write.csv(daily, file.path(run_dir, "parsed_outputs.csv"), row.names = FALSE)
  invisible(daily)  # ModelRun doesn’t use the return; safe to return invisibly
}
