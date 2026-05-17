# This is the main function to calculate the combined likelihood values for each measurement and
# each treatment.

LikelihoodCalculation<-function(DIR_COMMON, DIR_DATA, DIR_RESULT, CropName, ParameterNames, RoundOfGLUE)
{

# Step 1. Calculate the likelihood values for the integrated measurements.

eval(parse(text=paste('source ("',DIR_COMMON,'/IntegratedLikelihoodCalculation.r")',sep = '')));
TreatmentNumber<-IntegratedLikelihoodCalculation(DIR_COMMON, DIR_DATA, DIR_RESULT, CropName, RoundOfGLUE);

#Treatment number was returned from the function of integrated likelhood calculation.

#' # Step 2. Calculate the probability or normalized likelihood values for each treatment.
#' for (i in 1:TreatmentNumber)
#' {
#' eval(parse(text = paste('IntegratedLikelihoodTreatment',i,
#' '<-read.table("',DIR_RESULT,'/IntegratedLikelihoodTreatment_',RoundOfGLUE,'_',i,
#' '.txt",header=TRUE,comment.char="")',sep="")));
#' ##Read the integrated likelihood values.
#' #cat("==========================================\n\n\n\n");
#' 
#' ColumnNumber<-dim(IntegratedLikelihoodTreatment1);
#' 
#' eval(parse(text = paste('ProbabilityTreatment',i,'<-IntegratedLikelihoodTreatment',i,sep="")));
#' 
#' for (j in 2:ColumnNumber[2])
#' {
#' eval(parse(text = paste('ProbabilityTreatment',i,'[,j]<-IntegratedLikelihoodTreatment',i,
#' '[,j]/sum(IntegratedLikelihoodTreatment',i,'[,j])',sep="")));
#' }
#' ##Calculate the probability or normalized likelihood values for each observation.
#' 
#' }
#' 
#' # Step 3. Calculate the combined probability or normalized likelihood values for all treatments.
#' 
#' Probability<-NA
#' idx <- 1
#' while(all(is.na(Probability)) & !is.infinite(idx)){
#' #print(paste0("probability idx = ",idx))
#' for (i in 1:TreatmentNumber)
#' {
#'  if(i==1)
#'   {
#'   CombinedProbability<-idx*ProbabilityTreatment1[,"IntegratedCombinedLikelihood"];#For the first treatment.
#'   } else
#'   {
#'   eval(parse(text = paste('CombinedProbability<-CombinedProbability*idx*ProbabilityTreatment',i, #For other treatments.
#'   '[,"IntegratedCombinedLikelihood"]',sep="")));
#' ##Calculate the combined probability values for all of the treatments.
#'   }
#' }
#' 
#' Probability<-CombinedProbability/sum(CombinedProbability);
#' #Calculate the normalized probability values for each of the random parameter sets.
#' idx <- idx*1000
#' }#if all probability is na, calc again with *1000
#' 
#' # Step 4. Combine the generated random parameter sets and the final normalized probability together.
#' # 260214: read header 
#' eval(parse(text=paste('RandomParameterSets<-read.table("',DIR_RESULT,
#' '/RealRandomSets_',RoundOfGLUE,'.txt", header=TRUE,comment.char="")',sep="")));
#' 
#' #colnames(RandomParameterSets)<-ParameterNames;
#' 
#' RandomParameterSets<-cbind(RandomParameterSets,Probability);
#' #Read the generated radom parameter sets and assign names to them.
#' 
#' #library ('MASS');
#' #eval(parse(text=paste('write.matrix(RandomParameterSets,file ="',OD,
#' #'/RandomParameterSetsAndProbability_',RoundOfGLUE,'.txt")',sep="")));
#' 
#' eval(parse(text=paste('write.table(as.matrix(RandomParameterSets), file ="',DIR_RESULT,
#' '/RandomParameterSetsAndProbability_',RoundOfGLUE,'.txt", row.names = F, col.names = T, append = F)',sep="")));
#' #Save the random parameter sets with their probabilities in a file for future procedure.
#' 
}