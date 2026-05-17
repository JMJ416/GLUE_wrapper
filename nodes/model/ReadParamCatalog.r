# glue/common/ReadParamCatalog.R
load_glue_catalog_xlsx <- function(xlsx_path,
                                   param_sheets = c("major parameters","candidate parameters"),
                                   vars_sheet   = "variables") {
  stopifnot(requireNamespace("readxl", quietly = TRUE))
  if (!file.exists(xlsx_path)) stop("Missing XLSX: ", xlsx_path)

  sheets <- readxl::excel_sheets(xlsx_path)
  pick <- function(label) sheets[grepl(paste0("^", label, "$"), sheets, ignore.case = TRUE)][1]
  ps <- Filter(Negate(is.na), vapply(param_sheets, pick, FUN.VALUE = character(1)))
  vs <- pick(vars_sheet)
  if (length(ps) == 0 || is.na(vs)) stop("Required sheets not found in: ", xlsx_path)

  norm <- function(df){names(df) <- tolower(gsub("\\s+"," ",trimws(names(df)))); df}
  trim <- function(x) trimws(as.character(x))
  num_first <- function(v) sapply(v, function(x){
    m <- regmatches(trim(x), gregexpr("[-+]?[0-9]*\\.?[0-9]+([eE][-+]?\\d+)?", x))[[1]]
    if (length(m)) as.numeric(m[1]) else NA_real_
  })
  num_last <- function(v) sapply(v, function(x){
    m <- regmatches(trim(x), gregexpr("[-+]?[0-9]*\\.?[0-9]+([eE][-+]?\\d+)?", x))[[1]]
    if (length(m)) as.numeric(tail(m,1)) else NA_real_
  })
  getcol <- function(df, pats, req=TRUE, def=NA_character_){
    hit <- which(sapply(pats, function(p) any(grepl(p, names(df), ignore.case=TRUE))))[1]
    if (is.na(hit)) { if (req) stop("Missing column: ", paste(pats, collapse=" | ")); return(rep(def, nrow(df))) }
    nm <- names(df)[grepl(pats[hit], names(df), ignore.case=TRUE)][1]
    trim(df[[nm]])
  }

  # merge parameter sheets
  param_df <- do.call(rbind, lapply(ps, function(s) norm(as.data.frame(readxl::read_excel(xlsx_path, sheet = s)))))
  pname <- getcol(param_df, "name of the parameter")
  lraw  <- getcol(param_df, "lower bound")
  uraw  <- getcol(param_df, "upper bound")
  draw  <- getcol(param_df, "default", req=FALSE)

  lower <- num_first(lraw)
  upper <- { u <- num_first(uraw); miss <- is.na(u); if (any(miss)) u[miss] <- num_last(lraw[miss]); u }
  default <- { d <- num_first(draw); miss <- is.na(d); if (any(miss)) d[miss] <- (lower[miss]+upper[miss])/2; d }

  ok <- !(is.na(lower) | is.na(upper) | lower >= upper | !nzchar(pname))
  if (!all(ok)) stop("Invalid parameter rows: ", paste(which(!ok), collapse=", "))

  # variables sheet
  vars_df <- norm(as.data.frame(readxl::read_excel(xlsx_path, sheet = vs)))
  vcol <- grep("Name of the simulated variable", names(vars_df), ignore.case=TRUE)[1]
  if (is.na(vcol)) stop("Variables sheet must have a name/variable/var/code column")
  glue_vars <- unique(trim(vars_df[[vcol]])); glue_vars <- glue_vars[nzchar(glue_vars)]

  list(
    param_names = pname,
    lower = lower, upper = upper, default = default,
    flag = rep("P", length(pname)),
    glue_vars = glue_vars,
    param_table = data.frame(name=pname, lower, upper, default, flag="P", check.names=FALSE)
  )
}
