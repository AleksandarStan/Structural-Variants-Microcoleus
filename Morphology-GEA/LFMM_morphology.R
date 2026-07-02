########################################################
#                                                      #
# Script to perform LFMM analyses and detect outliers  #
#              morphological traits                    #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################

#Load packages
library(LEA)
library(qvalue)

#Import datasets
env <- read_excel("morphology.xlsx", col_names = FALSE)
env <- morphology[, c("Width", "Length", "Pointiness")]
write.env(env, "./morphology_traits.env")

sv_matrix <- read.table("parsed_matrix.txt", header = TRUE, StringsAsFactors = FALSE)
sv_matrix <- parsed_matrix[, -c(1,2)]
sv_matrix_t <- t(sv_matrix)
write.geno(sv_matrix_t, "./new.geno")


PROJECT_5K = lfmm("./new.geno", "./morphology_traits.env", K = 5, repetitions = 10, iterations = 10000, burnin = 5000)


#then we calculate z scores

z.length = z.scores(Project_5K, K = 5, d = 1)
z.length <- apply(z.length, 1, median)
lambda.length = median(z.length^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.length = 0.4 #adjusted
p.length.adj = pchisq(z.length^2/lambda.length, df=1, lower = FALSE)
hist(p.length.adj, col = "salmon") #check the skew
library(qvalue)
q.length <- qvalue(p.length.adj)$qvalues

z.width = z.scores(Project_5K, K = 5, d = 2)
z.width <- apply(z.width, 1, median)
lambda.width = median(z.width^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.width = 0.3 #adjusted
p.width.adj = pchisq(z.width^2/lambda.width, df=1, lower = FALSE)
hist(p.width.adj, col = "salmon") #check the skew
library(qvalue)
q.width <- qvalue(p.width.adj)$qvalues

z.point = z.scores(Project_5K, K = 5, d = 3)
z.point <- apply(z.point, 1, median)
lambda.point = median(z.point^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.point = 0.2 #adjusted
p.point.adj = pchisq(z.point^2/lambda.point, df=1, lower = FALSE)
hist(p.point.adj, col = "salmon") #check the skew
library(qvalue)
q.point <- qvalue(p.point.adj)$qvalues


lfmm.results.K5 <- cbind(z.length, q.length, z.width, q.width, z.point, q.point)
write.table(lfmm.results.K5, "lfmm.results.K5.morphology.adj", sep="\t", quote = F, row.names = F)

#add a column with the chromosome name and the SV position based on SV_matrix

k5_lfmm_lambda <- read_excel("lmff.results.K5.morphology.xlsx")
significant.length <- k5_lfmm_lambda[ which(k5_lfmm_lambda$q.length < 0.01 & abs(k5_lfmm_lambda$z.length) > 2), ]
significant.width <- k5_lfmm_lambda[ which(k5_lfmm_lambda$q.width < 0.01 & abs(k5_lfmm_lambda$z.width) > 2), ]
significant.point <- k5_lfmm_lambda[ which(k5_lfmm_lambda$q.point < 0.01 & abs(k5_lfmm_lambda$z.point) > 2), ]



write.csv(significant.length,"./outliers_length.csv") #this is length outliers
write.csv(significant.width,"./outliers_width.csv") #this is width outliers
write.csv(significant.point,"./outliers_point.csv") #this is pointiness index outliers
