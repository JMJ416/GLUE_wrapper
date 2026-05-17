## ModelRun.r — PCSE/WO FOST batch via run.sh
## Replaces EPIC-specific execution with a simple: GenotypeChange -> ./run.sh -> OutputProcessing

ModelRun <- function(DIR_BASE, CropName, GenotypeFileName, CultivarID, EcotypeID,
                     RoundOfGLUE, TotalParameterNumber, NumberOfModelRun, RandomMatrix,
                     crop_name, variety_name)
{
  DIR_COMMON <- file.path(DIR_BASE, "common")   # model-agnostic scripts live here
  DIR_MODEL  <- file.path(DIR_BASE, "model")    # model-specific scripts
  DIR_RESULT <- file.path(DIR_BASE, "result")   # GLUE artifacts go here
  DIR_EXEC   <- file.path(DIR_BASE, "exec")     # PCSE inputs + run.sh live here
  DIR_DATA   <- file.path(DIR_BASE, "data")     # WOFOST.xlsx etc.

  # Selected (valid) parameter set indices
  ParameterSetIndex <- integer(0)

  # Convenience
  indicator_path <- file.path(DIR_RESULT, "ModelRunIndicator.txt")
  runs_root      <- file.path(DIR_RESULT, "runs")
  if (!dir.exists(runs_root)) dir.create(runs_root, recursive = TRUE, showWarnings = FALSE)

  for (i in seq_len(NumberOfModelRun)) {
    ## 1) Progress indicator
    Indicator <- sprintf("This is the %ith batch of model run of GLUE %i, please wait...\n", i, RoundOfGLUE)
    #cat(Indicator, "\n")
    if (i %% 1000 == 1) {
      write(Indicator, file = indicator_path, append = TRUE)
    }

    ## 2) Build the named parameter vector for this run
    # Expect RandomMatrix to have columns named by parameter names (TSUM1, TSUM2, DLO, DLC, ...)
    if (is.null(colnames(RandomMatrix)) || ncol(RandomMatrix) < TotalParameterNumber) {
      stop("RandomMatrix must have named columns for all parameters; got: ",
           paste(colnames(RandomMatrix), collapse = ", "))
    }
    param_values <- as.numeric(RandomMatrix[i, seq_len(TotalParameterNumber)])
    names(param_values) <- colnames(RandomMatrix)[seq_len(TotalParameterNumber)]

    ## 3) Inject parameters into the crop file
    source(file.path(DIR_MODEL, "GenotypeChange.r"))
    GenotypeChange(DIR_EXEC, param_values = param_values,
                   crop_name = crop_name, variety_name = variety_name)

    ## 4) Run the model once via ./run.sh inside DIR_EXEC
    run_script <- file.path(DIR_EXEC, "run_pcse_once.sh")
    if (!file.exists(run_script)) {
      stop("run_pcse_once.sh not found under DIR_EXEC: ", run_script)
    }

    # Execute with working directory = DIR_EXEC; capture status for quick fail detection
    exit_code <- tryCatch(
      {
        old_wd <- getwd()
        on.exit(setwd(old_wd), add = TRUE)
        setwd(DIR_EXEC)
        
        #system2("bash", c("run_pcse_once.sh"), stdout = TRUE, stderr = TRUE)
        system("./run_pcse_once.sh")
        0L
      },
      error = function(e) { 
        message("Execution error: ", conditionMessage(e))
        stop()}
    )

    ## 5) Quick validity check: require output.csv to exist and be non-empty
    out_csv <- file.path(DIR_EXEC, "output.csv")
    valid <- (exit_code == 0L) && file.exists(out_csv) && file.info(out_csv)$size > 0

    if (!valid) {
      cat(sprintf("Run failed or missing output.csv at %s\n", out_csv))
      stop()
    }

    ## 6) Parse and stage outputs for this run
    # NOTE: your PCSE OutputProcessing must omit `N_in_biomass` column entirely.
    # It should write result/runs/<Crop>_<Round>_<Run#>/parsed_outputs.csv (as before).
    ModelRunNumber <- i
    source(file.path(DIR_MODEL, "OutputProcessing.r"))
    OutputProcessing(DIR_EXEC, DIR_RESULT, CropName, RoundOfGLUE, ModelRunNumber)

    # Only mark as valid if parsed_outputs.csv now exists
    run_dir   <- file.path(DIR_RESULT, "runs",
                           sprintf("%s_%02d_%04d", CropName, RoundOfGLUE, ModelRunNumber))
    parsed_ok <- file.exists(file.path(run_dir, "parsed_outputs.csv"))

    if (parsed_ok) {
      ParameterSetIndex <- c(ParameterSetIndex, i)
    } else {
      cat(sprintf("Run %d: parsed_outputs.csv not found\n", i))
      stop()
    }
  } # end for

  ## End of all model runs
  if (length(ParameterSetIndex) == 0L) {
    stop("No valid runs produced outputs. Check run.sh, output.csv contents, and parsers.")
  }

  RealRandomSets <- RandomMatrix[ParameterSetIndex, , drop = FALSE]
  #print(RealRandomSets)

  # Persist the actually-used random sets (mimic original naming)
  used_sets_path <- file.path(DIR_RESULT, sprintf("RealRandomSets_%i.txt", RoundOfGLUE))
  # Keep the original orientation (rows=sets) while writing
  write.table(RealRandomSets,
              file      = used_sets_path,
              sep       = "\t",
              row.names = FALSE,
              col.names = TRUE,
              quote     = FALSE)

  invisible(NULL)
}
