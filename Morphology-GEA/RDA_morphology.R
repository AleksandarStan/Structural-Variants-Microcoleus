########################################################
#                                                      #
#  Script to perform RDA analyses on morphology data   #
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

#Import data
env <- read_excel("morphology.xlsx")
parsed_matrix <- read.delim("C:/RDA/parsed_matrix.txt", header=FALSE)

#Remove columns with chromosome name, SV position

gen_data <- parsed_matrix[, -c(1,2)] 
gen_data <- t(gen_data)

#RDA

rda_gen_morph <- rda(gen_data ~ env$Width + env$Length + env$Pointiness)
rda_gen_morph
RsquareAdj(rda_gen_morph) #0.04544784
anova.cca(rda_gen_morph, by="axis", parallel = getOption("mc.cores")) #RDA1 0.001***, RDA2 0.04*
vif.cca(rda_gen_morph)
#env$Width     env$Length env$Pointiness 
#2.308100       1.285057       2.120475

#Detect outliers with RDA
#following https://popgen.nescent.org/2018-03-27_RDA_GEA.html
#To detect the outlier loci associated with the RDA axis

locus_scores <- scores(rda_gen_morph, choices = c(1:3), display = "species")
hist(locus_scores[,1], mail="Loadings on RDA1")
hist(locus_scores[,2], mail="Loadings on RDA2")
hist(locus_scores[,3], mail="Loadings on RDA3")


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


#total number of cadidates
ncand <- length(cand1) + length(cand2) + length(cand3)
ncand #51
cand1 <- cbind.data.frame(rep(1,times=length(cand1)), names(cand1), unname(cand1))
cand2 <- cbind.data.frame(rep(2,times=length(cand2)), names(cand2), unname(cand2))
cand3 <- cbind.data.frame(rep(3,times=length(cand3)), names(cand3), unname(cand3))

colnames(cand1) <- colnames(cand2) <- colnames(cand3) <- c("axis","sv","loading")
cand <- rbind(cand1, cand2, cand3)
cand$sv <- as.character(cand$sv)

#We calculate the correlation between the candidate SV and climatic variables
#First, rename matrix columns to match the SV location

colnames(gen_data) <- rownames_for_sv
Morph_matrix <- as.matrix(env)

for (i in 1:length(cand$sv)) {
  nam <- cand[i,2]
  sv.gen <- gen_data[,nam]
  env_matrix[i,] <- apply(Morph_matrix,2,function(x) cor(x,sv.gen))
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
  cand[i,7] <- names(which.max(abs(bar[4:6]))) # gives the variable
  cand[i,8] <- max(abs(bar[4:6]))              # gives the correlation
}

colnames(cand)[7] <- "predictor"
colnames(cand)[8] <- "correlation"

table(cand$predictor)
write.table(cand, "./cand-model-only-climate", sep = "\t")
write.csv(cand, "./cand-model-only-climate.csv")
#remove RDA3 axis outliers as it wasn't significant.


