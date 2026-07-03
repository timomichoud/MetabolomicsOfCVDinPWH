
library("readxl")
library(dplyr)
library(reshape2)
library(ggplot2)
library(stringr)

warnings()

#dataframe with metabolites annotations
df_ids<- read_excel("data/USZ_HIV_data_normalized.xlsx", sheet  = "annotation")

#dataframe with metabolites intensities per patient
df_intensities<-read_excel("data/USZ_HIV_data_normalized.xlsx", sheet = "intensities1")

#transpose the dataset
df_intensities<-as.data.frame(t(df_intensities))

df_intensities[] <- lapply(df_intensities, as.numeric)

# Replace column names with the values of the Idx
colnames(df_intensities) <- df_intensities[1,]
colnames(df_intensities) <- paste0("Idx_", colnames(df_intensities))

#Remove extrarows (Idx and ionMz)
df_intensities <- df_intensities[-1,]
df_intensities <- df_intensities[-1,]

#Compute average of technical replicates
patient_ID <- c(sub(".+ID_", "", rownames(df_intensities)))
df_intensities$patient_ID<-patient_ID 

#Compute the mean of the duplicates (each patient have 2 technical replicates)
df_intensities <- aggregate(. ~ patient_ID, data = df_intensities, mean)

## FOR BARY: probably skip this part , because here i filter to keep only genotyped individuals
# df_patients_id <- read.table("data/ALL.2024.shcs.rs.fam", header = FALSE, sep = " ")
#
# #7524 individuals
# patient_IDs <- df_patients_id$V1
# 
# df_intensities<-df_intensities%>%filter(patient_ID %in% patient_IDs)
#
# rownames(df_intensities)<-df_intensities$patient_ID
#
# df_select_patients<- df_intensities%>%select(patient_ID)
# df_select_patients$FID<- df_intensities$patient_ID
# 
# df_intensities$patient_ID<-NULL

#Delete metabolite if missing measurements <50% across samples
rownames(df_intensities)<-df_intensities$patient_ID
df_intensities$patient_ID<-NULL

count_na_func <- function(x) sum(is.na(x)) 

df_intensities["count_na",] <-apply(df_intensities, 2, count_na_func)/(nrow(df_intensities))

cols_to_delete <- which(df_intensities["count_na",] > 0.5)

# Remove the identified columns from the dataframe
df_intensities <- df_intensities%>%select(-cols_to_delete)

df_intensities<- subset(df_intensities, rownames(df_intensities) != "count_na")
#end

###START remove outliers###

#compute paramaters for outliers removal
df_intensities_short<-data.frame(matrix(ncol = ncol(df_intensities), nrow = 0))
df_intensities_short["median",]<-apply(df_intensities, 2 , median)
df_intensities_short["Q25",]<-apply(df_intensities, 2, quantile, probs = 0.25)
df_intensities_short["Q75",]<-apply(df_intensities, 2, quantile, probs = 0.75)
colnames(df_intensities_short)<-colnames(df_intensities)


median<-subset(df_intensities_short, rownames(df_intensities_short) == "median")
Q25<-subset(df_intensities_short, rownames(df_intensities_short) == "Q25")
Q75<-subset(df_intensities_short, rownames(df_intensities_short) == "Q75")

upper <- data.frame(
  name = "upper",
  value = Q75+1.5*(Q75-Q25))


rownames(upper)<-"upper"
upper$name<-NULL
colnames(upper)<-colnames(df_intensities)

lower<- data.frame(
  name = "lower",
  value = Q25-1.5*(Q75-Q25))

rownames(lower)<-"lower"
lower$name<-NULL
colnames(lower)<-colnames(df_intensities)



##outliers removal start
df_intensities_short <- rbind(df_intensities_short, upper,lower)

df_intensities_wo_outliers<-df_intensities

for (i in 1:ncol(df_intensities)){
  df_intensities_wo_outliers[df_intensities_wo_outliers[, i] < df_intensities_short["lower",i] | df_intensities_wo_outliers[, i] >     df_intensities_short["upper",i]  , i] <- NA
  
}

###end###

#Standardization
#df_clean_scaled<-data.frame(apply(df_intensities_wo_outliers, 2, function(x) scale(x, center = TRUE, scale = TRUE)))
#df_clean_scaled <- cbind(IID =rownames(df_intensities), df_clean_scaled)
#df_clean_scaled <- cbind(FID =rownames(df_intensities), df_clean_scaled)

#df_log<-df_intensities_wo_outliers%>% mutate_if(is.numeric, funs(log(., base = 10)))
#df_log<-data.frame(apply(df_log, 2, function(x) scale(x, center = TRUE, scale = TRUE)))


#df_log <- cbind(IID =rownames(df_intensities), df_log )
#df_log <- cbind(FID =rownames(df_intensities), df_log )

write.csv(df_intensities_wo_outliers , file="data/metabolomics_raw.csv")
