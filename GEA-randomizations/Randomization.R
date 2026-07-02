########################################################
#                                                      #
# Script to perform LFMM analyses with randomized env  #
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
parsed_matrix <- read.delim("C:/LFMM/parsed_matrix.txt", header=FALSE)
sv_matrix <- parsed_matrix[, -c(1,2)]
sv_matrix_t <- t(sv_matrix)
write.geno(sv_matrix_t, "./new.geno")
env <- read_excel("env.xlsx", col_names = FALSE)
env <- env[, c("b7", "b8", "b17", "b18")]
scaled_centered <- scale(env)
set.seed(123)
df <- scaled_centered[sample(nrow(scaled_centered)),] #permute environmental variables-Random dataset1
write.env(df, "./environmental_vars.env")
write.csv(df, "permutated_variables.csv")

#Run LFMM
#Following https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.12382, 
Project_5K = lfmm("./new.geno", "./env_vars.env", K = 5, repetitions = 10, iterations = 10000, burnin = 5000)

#then we calculate z scores

z.b7 = z.scores(Project_5K, K = 5, d = 1)
z.b7 <- apply(z.b7, 1, median)
lambda.b7 = median(z.b7^2)/qchisq(0.5, df = 1, lower = FALSE) #check the skew before adjusting
lambda.b7 = 0.2 #adjusted
p.b7.adj = pchisq(z.b7^2/lambda.b7, df=1, lower = FALSE)
hist(p.b7.adj, col = "salmon") #check the skew
q.b7 <- qvalue(p.b7.adj)$qvalues

z.b8 = z.scores(Project_5K, K = 5, d = 2)
z.b8 <- apply(z.b8, 1, median)
lambda.b8 = median(z.b8^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b8 = 0.2 #adjusted
p.b8.adj = pchisq(z.b8^2/lambda.b8, df=1, lower = FALSE)
hist(p.b8.adj, col = "salmon") #check the skew
q.b8 <- qvalue(p.b8.adj)$qvalues

z.b17 = z.scores(Project_5K, K = 5, d = 3)
z.b17 <- apply(z.b17, 1, median)
lambda.b17 = median(z.b17^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b17 = 0.25 #adjusted
p.b17.adj = pchisq(z.b17^2/lambda.b17, df=1, lower = FALSE)
hist(p.b17.adj, col = "salmon") #check the skew
q.b17 <- qvalue(p.b17.adj)$qvalues

z.b18 = z.scores(Project_5K, K = 5, d = 4)
z.b18 <- apply(z.b18, 1, median)
lambda.b18 = median(z.b18^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b18 = 0.3 #adjusted
p.b18.adj = pchisq(z.b18^2/lambda.b18, df=1, lower = FALSE)
hist(p.b18.adj, col = "salmon") #check the skew
q.b18 <- qvalue(p.b18.adj)$qvalues

lfmm.results.K5 <- cbind(z.b7, q.b7, z.b8, q.b8, z.b17, q.b17, z.b18, q.b18)
write.table(lfmm.results.K5, "lfmm.results.K5.adj.random1", sep="\t", quote = F, row.names = F)

#####We then repeat the analyses with the second randomized dataset

#Center and scale environmental variables first
env <- env[, c("b7", "b8", "b17", "b18")]
scaled_centered <- scale(env)
set.seed(234)
df <- scaled_centered[sample(nrow(scaled_centered)),] #permute environmental variables-Random dataset2
write.env(df, "./environmental_vars.env")
write.csv(df, "permutated_variables.csv")

Project_5K= lfmm("./new.geno", "./environmental_vars.env", K = 5, repetitions = 10, iterations = 10000, burnin = 5000)

#then we calculate z scores - repeat from there

z.b7 = z.scores(Project_5K, K = 5, d = 1)
z.b7 <- apply(z.b7, 1, median)
lambda.b7 = median(z.b7^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b7 = 0.2 #adjusted
p.b7.adj = pchisq(z.b7^2/lambda.b7, df=1, lower = FALSE)
hist(p.b7.adj, col = "salmon") #check the skew
q.b7 <- qvalue(p.b7.adj)$qvalues

z.b8 = z.scores(Project_5K, K = 5, d = 2)
z.b8 <- apply(z.b8, 1, median)
lambda.b8 = median(z.b8^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b8 = 0.2 #adjusted
p.b8.adj = pchisq(z.b8^2/lambda.b8, df=1, lower = FALSE)
hist(p.b8.adj, col = "salmon") #check the skew
q.b8 <- qvalue(p.b8.adj)$qvalues

z.b17 = z.scores(Project_5K, K = 5, d = 3)
z.b17 <- apply(z.b17, 1, median)
lambda.b17 = median(z.b17^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b17 = 0.2 #adjusted
p.b17.adj = pchisq(z.b17^2/lambda.b17, df=1, lower = FALSE)
hist(p.b17.adj, col = "salmon") #check the skew
q.b17 <- qvalue(p.b17.adj)$qvalues

z.b18 = z.scores(Project_5K, K = 5, d = 4)
z.b18 <- apply(z.b18, 1, median)
lambda.b18 = median(z.b18^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b18 = 0.15 #adjusted
p.b18.adj = pchisq(z.b18^2/lambda.b18, df=1, lower = FALSE)
hist(p.b18.adj, col = "salmon") #check the skew
q.b18 <- qvalue(p.b18.adj)$qvalues

lfmm.results.K5 <- cbind(z.b7, q.b7, z.b8, q.b8, z.b17, q.b17, z.b18, q.b18)
write.table(lfmm.results.K5, "lfmm.results.K5.adj.random2", sep="\t", quote = F, row.names = F)

#####We then repeat the analyses with the third randomized dataset
#Center and scale environmental variables first
env <- env[, c("b7", "b8", "b17", "b18")]
scaled_centered <- scale(env)
set.seed(345)
df <- scaled_centered[sample(nrow(scaled_centered)),] #permute environmental variables-Random dataset 3
write.env(df, "./environmental_vars.env")
write.csv(df, "permutated_variables.csv")

Project_5K= lfmm("./new.geno", "./environmental_vars.env", K = 5, repetitions = 10, iterations = 10000, burnin = 5000)

#then we calculate z scores

z.b7 = z.scores(Project_5K, K = 5, d = 1)
z.b7 <- apply(z.b7, 1, median)
lambda.b7 = median(z.b7^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b7 = 0.2 #adjusted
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
lambda.b17 = 0.2 #adjusted
p.b17.adj = pchisq(z.b17^2/lambda.b17, df=1, lower = FALSE)
hist(p.b17.adj, col = "salmon") #check the skew
q.b17 <- qvalue(p.b17.adj)$qvalues

z.b18 = z.scores(Project_5K, K = 5, d = 4)
z.b18 <- apply(z.b18, 1, median)
lambda.b18 = median(z.b18^2)/qchisq(0.5, df = 1, lower = FALSE)
lambda.b18 = 0.2 #adjusted
p.b18.adj = pchisq(z.b18^2/lambda.b18, df=1, lower = FALSE)
hist(p.b18.adj, col = "salmon") #check the skew
q.b18 <- qvalue(p.b18.adj)$qvalues

lfmm.results.K5 <- cbind(z.b7, q.b7, z.b8, q.b8, z.b17, q.b17, z.b18, q.b18)
write.table(lfmm.results.K5, "lfmm.results.K5.adj.random3", sep="\t", quote = F, row.names = F)


