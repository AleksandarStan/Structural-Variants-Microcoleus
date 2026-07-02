########################################################
#                                                      #
# Script to select environmental variables explaining  #
# the variation in the SV dataset and RDA analyses     #
#                                                      #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################

#Load packages
library(vegan)
library(geosphere)
library(caret)
library(corrplot)

#Import data (climatic variables and SV matrix)
env <- read_excel("env.xlsx")
parsed_matrix <- read.delim("C:/RDA/parsed_matrix.txt", header=FALSE)

#Remove columns with chromosome name, SV position

gen_data <- parsed_matrix[, -c(1,2)] 
gen_data <- t(gen_data)

#####Prepare environmental variables#####

env_prep <- env[, -c(1:4)]
env_scaled <- scale(env_prep)
env_scaled <- as.data.frame(env_scaled)

#Remove highly correlated variables
env_cor <- cor(env_prep, method = "pearson")
#Plot correlations
col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))
corrplot(env_cor, method = 'circle', type = "lower", col = col(200), diag = FALSE)

high_corellation <- findCorrelation(env_cor, cutoff = 0.7)
high_corellation <- sort(high_corellation)
Reduced_env <- env_prep[,-c(high_corellation)]
#kept variables b7, b8, b17, b18, b27
#Standardize reduced dataset
Reduced_env_scaled <- scale(Reduced_env)

#forward selection
Reduced_env_scaled <- as.data.frame(Reduced_env_scaled)
rda0_simple <- rda(gen_data ~ 1, Reduced_env_scaled)
rdafull_simple <- rda(gen_data ~ ., Reduced_env_scaled)

mod_simple <- ordiR2step(rda0_simple, rdafull_simple, R2permutations = 1000, R2scope = TRUE, "forward")
z_simple <- c(row.names(mod_simple$CCA$biplot))
mod_simple$anova
#                  R2.adj   Df  AIC   F       Pr(>F)   
#  + b7            0.051587  1 373.70 4.5356  0.002 **
#  + b17           0.100495  1 371.17 4.4798  0.002 **
#  + b18           0.113358  1 371.16 1.9140  0.010 **
#  + b8            0.124226  1 371.28 1.7694  0.014 * 
#  + b27           0.126567  1 372.01 1.1635  0.276   
#  <All variables> 0.126567                           
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

vif.cca(mod_simple)
#b7       b17       b18        b8       b27 
#3.605982 15.103434 16.114595  5.634287  6.486103  

#Remove b27 first as a non-significant one, and because GF analyses showed low significance in explaining the variability in the dataset
Reduced_env_scaled <- Reduced_env_scaled[, -c(5)]
rda0_simple <- rda(gen_data ~ 1, Reduced_env_scaled)
rdafull_simple <- rda(gen_data ~ ., Reduced_env_scaled)
mod_simple <- ordiR2step(rda0_simple, rdafull_simple, R2permutations = 1000, R2scope = TRUE, "forward")
z_simple <- c(row.names(mod_simple$CCA$biplot))
mod_simple$anova

#mod_simple$anova
#R2.adj Df    AIC      F Pr(>F)   
#+ b7            0.051587  1 373.70 4.5356  0.002 **
#  + b17           0.100495  1 371.17 4.4798  0.002 **
#  + b18           0.113358  1 371.16 1.9140  0.006 **
#  + b8            0.124226  1 371.28 1.7694  0.018 * 
#  <All variables> 0.124226                           
#---
vif.cca(mod_simple)
#b7      b17      b18       b8 
#3.395454 8.409164 5.974165 5.060894 
#We kept b7, b8, b17, and b18#

Selected_prep <- env[, c("b7", "b8", "b17", "b18")]
Selected_scaled <- scale(Selected_prep)

#get coordinates
coords <- env[,c('Longitude','Latitude')]

#Final files for RDA models are
#Selected_scaled, gen_data, Longitude, and Latitude

Selected_env_scaled_df <- as.data.frame(Selected_scaled)

#Full model

pRDAfull <- rda(gen_data ~ coords$Longitude + coords$Latitude + Selected_env_scaled_df$b7 + Selected_env_scaled_df$b8 + Selected_env_scaled_df$b17 + Selected_env_scaled_df$b18)
pRDAfull
RsquareAdj(pRDAfull) #R2 0.1532505
anova.cca(pRDAfull) #p-value 0.001 ***

#Pure climate

pRDAfull_pure_env <- rda(gen_data ~ Selected_env_scaled_df$b7 + Selected_env_scaled_df$b8 + Selected_env_scaled_df$b17 + Selected_env_scaled_df$b18 + Condition(coords$Longitude + coords$Latitude))
pRDAfull_pure_env
RsquareAdj(pRDAfull_pure_env) #R2 0.09767859
anova.cca(pRDAfull_pure_env) #p-value 0.001 ***
anova.cca(pRDAfull_pure_env, by="axis", parallel = getOption("mc.cores"))

#Pure geography

pRDAfull_pure_geo <- rda(gen_data ~ coords$Longitude + coords$Latitude + Condition(Selected_env_scaled_df$b7 + Selected_env_scaled_df$b8 + Selected_env_scaled_df$b17 + Selected_env_scaled_df$b18))
pRDAfull_pure_geo
RsquareAdj(pRDAfull_pure_geo) #R2 0.02902461
anova.cca(pRDAfull_pure_geo) #p-value 0.001 ***

#Only climate - simple model
pRDAfull_gen_clim2 <- rda(gen_data ~ Selected_env_scaled_df$b7 + Selected_env_scaled_df$b8 + Selected_env_scaled_df$b17 + Selected_env_scaled_df$b18)
pRDAfull_gen_clim2
RsquareAdj(pRDAfull_gen_clim2) #R2 0.1242259
anova.cca(pRDAfull_gen_clim2) #p -value 0.001***
anova.cca(pRDAfull_gen_clim2, by="axis", parallel = getOption("mc.cores")) #RDA1, RDA2, and RDA3 significant 0.001***, 0.001***, and 0.03*

#For the outliers, we select the model gen_clim2


#Detect outliers with RDA
#following https://popgen.nescent.org/2018-03-27_RDA_GEA.html
#To detect the outlier loci associated with the RDA axis
locus_scores <- scores(pRDAfull_gen_clim2, choices = c(1:4), display = "species") 

hist(locus_scores[,1], mail="Loadings on RDA1") #do for all, later remove RDA4 as it wasn't significant axis
hist(locus_scores[,2], mail="Loadings on RDA2")
hist(locus_scores[,3], mail="Loadings on RDA3")
hist(locus_scores[,4], mail="Loadings on RDA4")

#name SVs according to their start position in the genome
rownames_for_sv <- parsed_matrix$V2
rownames(locus_scores) <- rownames_for_sv

outliers <- function(x,z){
  lims <- mean(x) + c(-1, 1) * z * sd(x)     # find loadings +/-z sd from mean loading     
  x[x < lims[1] | x > lims[2]]               # locus names in these tails
}

cand1 <- outliers(locus_scores[,1],3)
cand2 <- outliers(locus_scores[,2],3)
cand3 <- outliers(locus_scores[,3],3)
cand4 <- outliers(locus_scores[,4],3)

#total number of cadidates
ncand <- length(cand1) + length(cand2) + length(cand3) + length(cand4)
ncand #83
cand1 <- cbind.data.frame(rep(1,times=length(cand1)), names(cand1), unname(cand1))
cand2 <- cbind.data.frame(rep(2,times=length(cand2)), names(cand2), unname(cand2))
cand3 <- cbind.data.frame(rep(3,times=length(cand3)), names(cand3), unname(cand3))
cand4 <- cbind.data.frame(rep(4,times=length(cand4)), names(cand4), unname(cand4))

env_matrix <- matrix(nrow=(ncand), ncol = 4)
colnames(env_matrix) <- c("b7", "b8", "b17", "b18")

colnames(cand1) <- colnames(cand2) <- colnames(cand3) <- colnames(cand4) <- c("axis","sv","loading")
cand <- rbind(cand1, cand2, cand3, cand4)
cand$sv <- as.character(cand$sv)

#We calculate the correlation between the candidate SV and climatic variables
#First, rename matrix columns to match the SV location
colnames(gen_data) <- rownames_for_sv
Selected_env_scaled_matrix <- as.matrix(Selected_env_scaled_df)

for (i in 1:length(cand$sv)) {
  nam <- cand[i,2]
  sv.gen <- gen_data[,nam]
  env_matrix[i,] <- apply(Selected_env_scaled_matrix,2,function(x) cor(x,sv.gen))
}

cand <- cbind.data.frame(cand, env_matrix)
head(cand)

length(cand$sv[duplicated(cand$sv)])
env_matrix <- cbind(cand$axis, duplicated(cand$sv))
table(env_matrix[env_matrix[,1]==1,2])
table(env_matrix[env_matrix[,1]==2,2])
cand <- cand[!duplicated(cand$sv),]

for (i in 1:length(cand$sv)) {
  bar <- cand[i,]
  cand[i,8] <- names(which.max(abs(bar[4:7]))) # gives the variable
  cand[i,9] <- max(abs(bar[4:7]))              # gives the correlation
}

colnames(cand)[8] <- "predictor"
colnames(cand)[9] <- "correlation"

table(cand$predictor)
write.csv(cand, "./cand-model-only-climate.csv", sep = "\t")



