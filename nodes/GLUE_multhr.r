####The main function to automatically realize the GLUE procedure for parameter estimation for DSSAT model.####

#################Step 1: Get the fundamental information for GLUE procedure.##############
ncl <- ncol(finf <- file.info(dir()))# at least six
## Not run: finf # the whole list
## Those that are more than 100 days old :
ff <- finf[difftime(Sys.time(), finf[,"mtime"], units="days") > 100 , 1:4]
ff <- file.info("no-such-file-exists")


# ------ Rank/thread aware base dir ------
args  <- commandArgs(trailingOnly = TRUE)
# crude parse to avoid new deps
getOpt <- function(flag, default = NA) {
  i <- which(args == flag)
  if (length(i) == 1 && i < length(args)) return(args[i + 1])
  default
}
rank  <- suppressWarnings(as.integer(getOpt("--rank",  Sys.getenv("GLUE_RANK", NA))))
thr   <- suppressWarnings(as.integer(getOpt("--thread", Sys.getenv("GLUE_TID",  NA))))
site  <- suppressWarnings(as.character(getOpt("--site",  Sys.getenv("GLUE_SITE", NA))))
year  <- suppressWarnings(as.integer(getOpt("--year", Sys.getenv("GLUE_YEAR",  NA))))

crop_name <- suppressWarnings(as.character(getOpt("--crop-name", Sys.getenv("GLUE_CROP_NAME", NA))))
variety_name <- suppressWarnings(as.character(getOpt("--var-name", Sys.getenv("GLUE_VAR_NAME", NA))))

# read observation line
obs_path   <- suppressWarnings(as.character(getOpt("--obs", Sys.getenv("OBS_FILE", NA))))
task  <- suppressWarnings(as.integer(getOpt("--task", Sys.getenv("GLUE_TASK",  NA))))
task_id <- task + 1  # convert 0-based to 1-based

obs_lines <- utils::read.table(
  obs_path, header = TRUE, sep = " ", quote = "\"'", stringsAsFactors = FALSE)
obs_line <- obs_lines[task_id, ]
if (all(is.na(obs_line))) {
  stop(paste("Obs data missing for task id:", task_id))
}

# fixed seed for identical random matrix generation across threads
base_seed <- suppressWarnings(as.integer(getOpt("--seed", Sys.getenv("GLUE_BASE_SEED", NA))))
if (is.na(base_seed)) base_seed <- 2025L
set.seed(base_seed)

# Prefer the sandbox constructed from rank/thread if it exists;
# otherwise fall back to the current working directory.
candidate <- if (!is.na(rank) && !is.na(thr))
  file.path(getwd(), "sandbox", sprintf("r%d", rank), sprintf("t%d", thr)) else NA

if (!is.na(candidate) && dir.exists(candidate)) {
  DIR_BASE <- candidate
  setwd(DIR_BASE)
} else {
  DIR_BASE <- getwd()
}
#cat(DIR_BASE, "\n")

## (1) Get the name of the batch file that was generated with GenSelect.
## (2) Get the information about the working directory of GLUE program (WD), 
DIR_COMMON <- file.path(DIR_BASE, "common")   # model-agnostic scripts live here
DIR_MODEL  <- file.path(DIR_BASE, "model")    # model-specific scripts
DIR_RESULT <- file.path(DIR_BASE, "result")   # GLUE artifacts go here
DIR_EXEC   <- file.path(DIR_BASE, "exec")  # wofost control/plant files (used by GenotypeChange)
DIR_DATA   <- file.path(DIR_BASE, "data")  # SimulationControl, MeasurementVariance, wofost.xlsx etc.

# Compatibility objects
OD <- DIR_RESULT
dir.create(DIR_RESULT, showWarnings = FALSE, recursive = TRUE)

# clean up previous results - only if single-thread env
#if (dir.exists(DIR_RESULT)) {
#  # remove all files in the output directory
#  kids <- dir(DIR_RESULT, all.files = TRUE, full.names = TRUE, no.. = TRUE)
#  unlink(kids, recursive = TRUE, force = TRUE)
#}

eval(parse(text=paste("ModelRunIndicatorPath='",DIR_RESULT,"/ModelRunIndicator.txt'",sep = ''))); 
glueWarningLogFile <- file.path(DIR_RESULT, "GlueWarning.txt");

glueExcludedModelListFile <- file.path(DIR_DATA, "GlueExcludedModels.csv");
##Path of the model run indicator file, which indicates which component of GLUE is finished so far.


## (3) Read the number of model runs and GLUE control flag from the "Simulation Control" file.
eval(parse(text = paste("SimulationControl<-read.csv('", DIR_DATA, "/SimulationControl.csv', header=T)", sep='')))

newRownames <- SimulationControl[ , 1];
rownames(SimulationControl) <- newRownames;
NumberOfModelRun<-as.numeric(SimulationControl["NumberOfModelRun", "Value"]);
write(c("The number of model runs = ",NumberOfModelRun), file = ModelRunIndicatorPath, ncolumns=2, append = F);

#Read the number of model running.
GLUEFlag<-as.numeric(SimulationControl[2,"Value"]);

#Set the flag for whole GLUE procedure. If GLUEFlag==1, it means coefficients relative both to phenology and
#growth will be evaluated; GLUEFlag==2, only phenology will be evaluated; GLUEFlag==3, only growth will be evaluated.

## (4) Get the number of round of GLUE.
if (GLUEFlag==4) {
StartRoundOfGLUE=4
TotalRoundOfGLUE=4;
write("GLUE will run for both phenology and growth.", file = ModelRunIndicatorPath, append = T); 
} else if (GLUEFlag==1) {
StartRoundOfGLUE=1
TotalRoundOfGLUE=2;
write("GLUE will run for both phenology and growth.", file = ModelRunIndicatorPath, append = T); 
} else if (GLUEFlag==2) {
StartRoundOfGLUE=1
TotalRoundOfGLUE=1;
write("GLUE will run for phenology only.", file = ModelRunIndicatorPath, append = T); 
} else {
StartRoundOfGLUE=2
TotalRoundOfGLUE=2;
write("GLUE will run for growth only.", file = ModelRunIndicatorPath, append = T); 
}

#In default, totally two rounds of GLUE will be conducted. In the first round, only the genetic coefficients (P1, P2, p5, PHINT)
#that can influence phenology such as anthesis date and maturity date will be estimated, while other parameters (G2, G3)
#will be fixed at their mean values derived from DSSAT database.In the second round of GLUE, G2 and G3 will be estimated based on the likelihood values derived from growth outputs
#such LAIX, HWAM, CWAM. Finally, the two partial parameter sets will be conbined together to give us a final optimal parameter set.

#If only estimated phenology dates, then only the first round GLUE will be conducted; if only estimated growth, then only the
#second round GLUE will be conducted.

# EPIC: fixed identifiers (no DSSAT batch)
CropName     <- "RICE"
CultivarID   <- "NA"
CultivarName <- "NA"
ModelSelect  <- "WOFOST"
write(c("Crop =", CropName), file = ModelRunIndicatorPath, ncolumns=2, append = T);
write(c("Model Name =", ModelSelect), file = ModelRunIndicatorPath, ncolumns=2, append = T);

# EPIC: no cultivar/ecotype files; provide minimal scaffolding for GLUE
Calibrate.EcoFile    <- FALSE
GenotypeFileName     <- NA
EcotypeFileName      <- NA
CulData              <- NULL
EcoData              <- NULL

#Read parameter catalog from excel file
source(file.path(DIR_MODEL, "ReadParamCatalog.r"))
catalog <- load_glue_catalog_xlsx(file.path(DIR_DATA, "WOFOST.xlsx"))
invisible(list2env(catalog, envir = environment()))

# Build a DSSAT-like CulData: rows = [lower, upper, default, flag]; first two dummy cols kept for compatibility.
ncol.predefined <- 2L
header <- c("#", "NAME", param_names)

CulData <- as.data.frame(matrix(NA_character_, nrow = 4, ncol = length(header)), stringsAsFactors = FALSE)
colnames(CulData) <- header

idx <- seq_len(ncol(CulData))[(ncol.predefined + 1L):ncol(CulData)]
CulData[1, idx] <- as.character(lower)
CulData[2, idx] <- as.character(upper)
CulData[3, idx] <- as.character(default)
CulData[4, idx] <- flag  # Uniform.r uses this when GLUEFlag filters by 'P','G', etc.

# Define the scalars Uniform.r / RandomGeneration.r and AIC.r expect:
TotalParameterNumber <- length(param_names)
ParameterNames       <- param_names

# ===== end parameter catalog block =====


#################Step 2: Begin the GLUE procedure.#################
for (i in StartRoundOfGLUE:TotalRoundOfGLUE)
{

RoundOfGLUE<-i;



## (1) Generate random values for the paramter set concerned.
eval(parse(text = paste("source('",DIR_COMMON,"/RandomGeneration.r')",sep = '')));
RandomMatrix<-RandomGeneration(DIR_COMMON,CulData, TotalParameterNumber, ncol.predefined,NumberOfModelRun, RoundOfGLUE, GLUEFlag);
if(Calibrate.EcoFile){
  EcoRandomMatrix<-RandomGeneration(DIR_COMMON,EcoData, EcoTotalParameterNumber, Eco.ncol.predefined,NumberOfModelRun, RoundOfGLUE, GLUEFlag);
  RandomMatrix <- cbind(RandomMatrix,EcoRandomMatrix)
}
colnames(RandomMatrix) <- ParameterNames
write("Random parameter sets have been generated...", file = ModelRunIndicatorPath, append = T);
write("Model runs are starting...", file = ModelRunIndicatorPath, append = T);

## (2) Create new genotype files with the generated parameter sets and run the DSSAT model with them.
#eval(parse(text = paste("source('",WD,"/ModelRun.r')",sep = '')));
eval(parse(text = paste("source('",DIR_MODEL,"/ModelRun.r')",sep = '')));

ModelRun(DIR_BASE, CropName, GenotypeFileName, CultivarID, EcotypeID, RoundOfGLUE, TotalParameterNumber, NumberOfModelRun, RandomMatrix,
         crop_name, variety_name);
write("Model run is finished...", file = ModelRunIndicatorPath, append = T)

write("Bulding evaluation frames...", file = ModelRunIndicatorPath, append = T);
source(file.path(DIR_MODEL, "BuildEvaluationFrame.r"))
var_order <- c("Date_BBCH55","Date_BBCH90","Grain_Yield","Biomass")
BuildEvaluationFrame(DIR_RESULT, DIR_DATA, RoundOfGLUE, obs_line, var_order)

# Ensure ILC’s legacy probe file exists (DSSAT-only name checks)
eval_out_stub <- file.path(DIR_RESULT, "Evaluate_output.txt")
if (!file.exists(eval_out_stub)) {
  # empty stub is fine: grep() will find nothing and MeasurementNames stay as in the CSV
  file.create(eval_out_stub)
  # If you prefer a one-line header to be explicit:
  # writeLines("@RUN", eval_out_stub)
}

write("Likelihood calculation is starting...", file = ModelRunIndicatorPath, append = T);

## (3) Calculate the likelihood values for each parameter set.
eval(parse(text = paste("source('",DIR_COMMON,"/LikelihoodCalculation.r')",sep = '')));
LikelihoodCalculation(DIR_COMMON, DIR_DATA, DIR_RESULT, CropName, ParameterNames, RoundOfGLUE);
write("Likelihood calculation is finished...", file = ModelRunIndicatorPath, append = T);
write("Starting calculation of posterior distribution...", file = ModelRunIndicatorPath, append = T);

## (4) Derivation of posterior distribution.
#eval(parse(text = paste("source('",DIR_COMMON,"/PosteriorDistribution.r')",sep = '')));
#PosteriorDistribution(DIR_COMMON, DIR_RESULT, ParameterNames, CropName, RoundOfGLUE);
#write("Posterior distribution is derived...", file = ModelRunIndicatorPath, append = T);

## (5)  Indicator of model running to show the round of GLUE is finished.

if (RoundOfGLUE==1)
{
Indicator<-'The first round of GLUE is finished.';
write(Indicator, file = ModelRunIndicatorPath, append = T);
} else
{ 
Indicator<-'The second round of GLUE is finished.';
write(Indicator, file = ModelRunIndicatorPath, append = T);
}

}

# mv_dst <- file.path(DIR_COMMON, "MeasurementVariance_All.csv")
# ok <- file.remove(mv_dst)
#     if (!ok) warning("Failed to remove ", mv_dst)
#     if (ok)  message("Removed: ", mv_dst)

# #################Step 3: Get a final optimal parameter set.############## 

# eval(parse(text = paste("source('",DIR_COMMON,"/AIC.r')",sep = '')));
# if(Calibrate.EcoFile){
#   AIC(DIR_COMMON,DIR_RESULT,GLUEFlag,CropName,CulData,EcoData)
# }else{
#   AIC(DIR_COMMON,DIR_RESULT,GLUEFlag,CropName,CulData)
# }
# write('Calculate AIC value finished',file=ModelRunIndicatorPath,append=T)

# options(show.error.message=T)
setwd(DIR_BASE)
message("GLUE procedure completed. WD now set to the base directory\n")

