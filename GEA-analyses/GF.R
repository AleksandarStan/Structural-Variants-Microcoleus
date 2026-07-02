########################################################
#                                                      #
# Script to test the importance of environmental in    #
# explaining the variation in the SV dataset with GF   #
#                                                      #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################

#load packages
library(vegan)
library(gradientForest)
library(geosphere)

#Load SV matrix
#Remove columns with chromosome name and SV position
parsed_matrix <- read.delim("C:/GF/parsed_matrix.txt", header=FALSE)
SVs <- parsed_matrix[, -c(1,2)] 
SVs <- as.data.frame(SVs)
SVs <- t(SVs)
colnames(SVs) <- seq_len(ncol(SVs)) #the columns have to go from 1 to 2441

#Transform coordinates into PCNMs
coords <- env[,c("Longitude", "Latitude")]
pcnm <- pcnm(distm(coords))
keep <- round(length(which(pcnm$value > 0))/2)
pcnm.keep <- scores(pcnm)[,1:keep]

#Prepare environmental variables
env <- env[, -c(1,2,3,4)]
scaled <- scale(env)
scaled <- as.data.frame(scaled)

#Now preparing to run GradientForest
env.gf <- cbind(scaled$b1, scaled$b2, scaled$b3, scaled$b4, scaled$b5, scaled$b6, scaled$b7, scaled$b8, scaled$b9, scaled$b10, scaled$b11, scaled$b12, scaled$b13, scaled$b14, scaled$b15, scaled$b16, scaled$b17, scaled$b18, scaled$b19, scaled$b20, scaled$b21, scaled$b22, scaled$b24, scaled$b25, scaled$b26, scaled$b27, scaled$b28)
maxLevel <- log2(0.368*nrow(env.gf)/2)
env.gf <- as.data.frame(env.gf)

gf <- gradientForest(cbind(env.gf, SVs), predictor.vars = colnames(env.gf), response.vars = colnames(SVs), ntree = 2500, maxLevel = maxLevel, trace = T, corr.threshold = 0.5, check.names = FALSE)


pdf("GF_VariableImportance.pdf")
plot(gf, plot.type = "O")
dev.off()

by.importance <- names(importance(gf))

pdf("GF_TurnoverFunctions.pdf")
plot(gf, plot.type = "C", imp.vars = by.importance, show.species = F, common.scale = T, cex.axis = 1, cex.lab = 1.2, line.ylab = 1, par.args = list(mgp = c(1.5, 0.5, 0), mar = c(2.5, 2, 2, 2), omi = c(0.2, 0.3, 0.2, 0.4)))
dev.off()