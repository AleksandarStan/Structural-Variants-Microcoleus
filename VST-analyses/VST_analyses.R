########################################################
#                                                      #
#            Script to perform Vst analyses            #
#                                                      #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################


#load packages
library(dplyr)
library(ggplot2)
library(gplots)

#load genetic matrix
parsed_matrix <- read.delim("C:/VST/parsed_matrix.txt", header=FALSE)
geno <- parsed_matrix[, -(1:2)]
geno <- apply(geno, 2, as.numeric)
#load populations/species
pop <- factor(c("pop6", "pop6", "pop7", "pop6", "pop7", "pop6", "pop9", "pop6", "pop10", "pop9", "pop9", "pop10", "pop3", "pop10", "pop11", "pop11", "pop4", "pop11", "pop11", "pop7", "pop6", "pop3", "pop9", "pop12", "pop9", "pop10", "pop4", "pop3", "pop1", "pop1", "pop12", "pop5", "pop5", "pop5", "pop6", "pop6", "pop5", "pop6", "pop5", "pop3", "pop4", "pop12", "pop5", "pop1", "pop5", "pop5", "pop5", "pop5", "pop5", "pop6", "pop5", "pop5", "pop5", "pop6", "pop6", "pop4", "pop5", "pop5" ,"pop5", "pop6", "pop5", "pop5", "pop3", "pop4", "pop12", "pop4"))

#We calculate weighted Vst

calc_vst_weighted <- function(x, pop) {
  vt <- var(x) #total variance
  if (vt == 0) return(0)
  split_x <- split(x, pop) #split by population
  nk <- sapply(split_x, length) #population sizes
  vk <- sapply(split_x, var) #within-population variances
  vs_weighted <- sum((nk - 1) * vk) / sum(nk-1) #weighted within-population variance
  (vt - vs_weighted) / vt #Vst formula
}

vst_weighted <- apply(geno, 1, calc_vst_weighted, pop = pop)

vst_weighted[vst_weighted < 0] <- 0
write.csv(vst_weighted, "vst_weighted.csv")

#Permutation test to get p-values and then q-values
vst_perm <- replicate(1000, {
  pop_perm <- sample(pop)
  apply(geno, 1, calc_vst_weighted, pop = pop_perm)
})

pvals <- rowMeans(vst_perm >= vst_weighted, na.rm = TRUE)
pvals <- (rowSums(vst_perm >= vst_weighted, na.rm = TRUE) + 1) / (ncol(vst_perm) + 1)
qvals <- p.adjust(pvals, method = "BH") #p-adjusted

vst_weighted[vst_weighted < 0] <- 0
keep <- vst_weighted > 0 & qvals < 0.05

write.csv(keep, "keep.csv") #in the keep file we have TRUE - significant and FALSE - not significant

#Pairwise Vst in sliding-windows (30 kb with a step-size 7.5 kb)
sv_pos <- parsed_matrix$V2
length(sv_pos) == nrow(geno) #TRUE
genome_size <- 7479014

calc_pairwise_vst_weighted <- function(x, pop, p1, p2) {
  idx <- pop %in% c(p1, p2) #we select only 1 population pair and then remove all the rest not used for the current comparison
  x <- x[idx]
  pop <- droplevels(pop[idx])
  vt <- var(x) #Vt - total variance across 1 population pair
  if (vt == 0) return(0)
  split_x <- split(x, pop) #split genetic matrix by population/species
  nk <- sapply(split_x, length) #get the sample sizes of a selected population pair
  vk <- sapply(split_x, var) #calculate the variance within each population of the population pair
  vs_weighted <- sum((nk - 1) * vk) / sum(nk - 1) #calculate Vst within the population pair
  (vt - vs_weighted) / vt #Vst formula
}

#We apply the function above to do the window-slide analyses
window_size <- 30000
step_size <- 7500

windows <- data.frame(start = seq(1, genome_size - window_size + 1, by = step_size))
windows$end <- windows$start + window_size - 1

#Define populations/species
pops <- levels(pop)
pairs <- combn(pops, 2, simplify = FALSE)

#Sliding-window pairwise Vst
#First, we loop over a specific population pair, and extract their names for this iteration
pairwise_window_vst <- lapply(pairs, function(pp) {
  p1 <- pp[1]
  p2 <- pp[2]
  #Then we loop over all genomic windows that we previously defined, and compute Vst per window    
  vst_win <- sapply(seq_len(nrow(windows)), function(i) {
  #Get a vector selecting SVs that are inside the window (from sv_pos) - so, a number of SVs within that window
  idx_sv <- sv_pos >= windows$start[i] & sv_pos <= windows$end[i]
  if (sum(idx_sv) < 5) return(NA)  #Skip windows with fewer than 5 Svs
  #Here, for each SV in the window, we calculate pairwise weighted Vst using the previous function calc_pairwise_vst_weighted
  #and average all SV Vst values in that window
    apply(geno[idx_sv, , drop = FALSE], 1,
          calc_pairwise_vst_weighted,
          pop = pop, p1 = p1, p2 = p2) |>
      mean(na.rm = TRUE)
  })
  #We create a data frame with pop1 and pop2 and Vst per window
  data.frame(
    pop1 = p1,
    pop2 = p2,
    window_start = windows$start,
    window_end = windows$end,
    mean_vst = vst_win
  )
})

#Combine pairs into one table
pairwise_window_vst_df <- bind_rows(pairwise_window_vst)
pairwise_window_vst_df$mean_vst[pairwise_window_vst_df$mean_vst < 0] <- 0
write.csv(pairwise_window_vst_df, "pairwise_sliding_window_vst_30kb_7.5kb.csv", row.names = FALSE)

#Plot genome-wide Vst
ggplot(pairwise_window_vst_df, aes(x = (window_start + window_end) / 2, y = mean_vst)) + geom_line(colour = "royalblue4") + facet_wrap(~ pop1 + pop2, scales = "free_y") + theme_minimal() + labs(x = "Genome position (Mb)", y = "Mean pairwise V_ST") + ylim(0,0.6)


#Pairwise Vst (global) per SV, differentiation between species pairs

# Calculate Vst for each locus considering population pairs
pairwise_vst <- lapply(pairs, function(pp) {
  apply(geno, 1,
        calc_pairwise_vst_weighted,
        pop = pop,
        p1 = pp[1],
        p2 = pp[2])
})

names(pairwise_vst) <- sapply(pairs, paste, collapse = "_vs_")

#convert a large list into a large matrix mat
pairwise_vst_mat <- do.call(cbind, pairwise_vst)

# calculate mean values per column to get mean Vst per population pair
pairwise_mean_vst_global <- colMeans(pairwise_vst_mat, na.rm = TRUE)

#Remove all SVs with a non-significant permuted Vst value
pairwise_mean_candidates <- colMeans(
  pairwise_vst_mat[keep, ],
  na.rm = TRUE
)

#calculate mean without these Vst values (only significant Vst values)
pairwise_summary <- data.frame(
  pair = names(pairwise_mean_candidates),
  mean_vst = pairwise_mean_candidates
)

# split pair names into columns
pairwise_summary <- pairwise_summary %>% separate(pair, into = c("pop1", "pop2"), sep = "_vs_")

write.csv(pairwise_summary, "pairwise_vst_global.csv")

#make a square matrix of pairwise summary, import it, and plot
vst_global_square <- read.csv("C:/VST/vst_global_square.csv", row.names=1)
vst_global_square_matrix <- as.matrix(vst_global_square)
cols <- hcl.colors(15, palette = "Blue-Red 3", rev = FALSE)
heatmap.2(x = vst_global_square_matrix, col = cols, trace = "none", dendrogram = "none", Rowv = FALSE, Colv = FALSE)

