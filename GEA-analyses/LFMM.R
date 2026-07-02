########################################################
#                                                      #
# Script to perform LFMM analyses and detect outliers  #
#                                                      #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################

#Load packages
library(LEA)
library(qvalue)

#Import datasets 
env <- read_excel("env.xlsx", col_names = FALSE)
parsed_matrix <- read.delim("C:/LFMM/parsed_matrix.txt", header=FALSE)
sv_matrix <- parsed_matrix[, -c(1,2)]
sv_matrix_t <- t(sv_matrix)
write.geno(sv_matrix_t, "./new.geno")

#Center and scale environmental variables first
env <- env[, c("b7", "b8", "b17", "b18")]
scaled_centered <- scale(env)
write.env(scaled_centered, "./env_vars.env")

#SNMF for detecting the best K
PROJECTsnmf = snmf(input.file = "./new.geno", K = 1:20, entropy = TRUE, repetitions = 10, project = "new", ploidy = 1)
plot(PROJECTsnmf, col = "steelblue", pch = 19, cex = 1.2)
#To select the best one, we can select it based on the smallest slope value in the upper quartile

ce <- list()
for(k in 1:20) ce[[k]] <- cross.entropy(PROJECTsnmf, K=k)
ce.K <- c()
for(k in 1:20) ce.K[k] <- min(ce[[k]])
diff <- ce.K[-1] - ce.K[-20]
slope <- exp(-diff) - 1
best.K <- min(which(slope <= quantile(slope)[4])) #K=5
best.run <- which.min(ce[[best.K]])

plot(ce.K, pch=21, cex=1.1, bg="steelblue", ylab="Cross-entropy", xlab="K")
plot(diff, pch=21, cex=1.1, bg="steelblue", ylab="Difference", xlab="K")
plot(slope, pch=21, cex=1.1, bg="steelblue", ylab="Slope", xlab="K")


#The lowest cross entropy is K - 5
best = which.min(cross.entropy(PROJECTsnmf, K = 5))

#Run LFMM
#Following https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.12382, 
Project_5K = lfmm("./new.geno", "./env_vars.env", K = 5, repetitions = 10, iterations = 10000, burnin = 5000)

#then we calculate z scores

z.b7 = z.scores(Project_5K, K = 5, d = 1)
z.b7 <- apply(z.b7, 1, median)
lambda.b7 = median(z.b7^2)/qchisq(0.5, df = 1, lower = FALSE) #check the skew before adjusting
lambda.b7 = 1 #adjusted
p.b7.adj = pchisq(z.b7^2/lambda.b7, df=1, lower = FALSE)
hist(p.b7.adj, col = "salmon") #check the skew
q.b7 <- qvalue(p.b7.adj)$qvalues

z.b8 = z.scores(Project_5K, K = 5, d = 2)
z.b8 <- apply(z.b8, 1, median)
lambda.b8 = median(z.b8^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b8 = 0.3 #adjusted
p.b8.adj = pchisq(z.b8^2/lambda.b8, df=1, lower = FALSE)
hist(p.b8.adj, col = "salmon") #check the skew
q.b8 <- qvalue(p.b8.adj)$qvalues

z.b17 = z.scores(Project_5K, K = 5, d = 3)
z.b17 <- apply(z.b17, 1, median)
lambda.b17 = median(z.b17^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b17 = 1.3 #adjusted
p.b17.adj = pchisq(z.b17^2/lambda.b17, df=1, lower = FALSE)
hist(p.b17.adj, col = "salmon") #check the skew
q.b17 <- qvalue(p.b17.adj)$qvalues

z.b18 = z.scores(Project_5K, K = 5, d = 4)
z.b18 <- apply(z.b18, 1, median)
lambda.b18 = median(z.b18^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b18 = 0.4 #adjusted
p.b18.adj = pchisq(z.b18^2/lambda.b18, df=1, lower = FALSE)
hist(p.b18.adj, col = "salmon") #check the skew
q.b18 <- qvalue(p.b18.adj)$qvalues

lfmm.results.K5 <- cbind(z.b7, q.b7, z.b8, q.b8, z.b17, q.b17, z.b18, q.b18)
write.table(lfmm.results.K5, "lfmm.results.K5.adj", sep="\t", quote = F, row.names = F)
#add a column with chromosome name and the SV position based on SV_matrix

k5_lfmm_lambda <- read_excel("k5.lfmm.lambda.xlsx")
significant.b7 <- k5_lfmm_lambda[ which(k5_lfmm_lambda$q.b7 < 0.01 & abs(k5_lfmm_lambda$z.b7) > 2), ]
significant.b8 <- k5_lfmm_lambda[ which(k5_lfmm_lambda$q.b8 < 0.01 & abs(k5_lfmm_lambda$z.b8) > 2), ]
significant.b17 <- k5_lfmm_lambda[ which(k5_lfmm_lambda$q.b17 < 0.01 & abs(k5_lfmm_lambda$z.b17) > 2), ]
significant.b18 <- k5_lfmm_lambda[ which(k5_lfmm_lambda$q.b18 < 0.01 & abs(k5_lfmm_lambda$z.b18) > 2), ]

write.csv(significant.b7,"./outliers_b7.csv")
write.csv(significant.b8,"./outliers_b8.csv")
write.csv(significant.b17,"./outliers_b17.csv")
write.csv(significant.b18,"./outliers_b18.csv")
