########################################################
#                                                      #
# Script to perform permutation analyses with SV       # 
#                   breakpoints                        #
#                                                      #
#======================================================#
#                                                      #
# Contact: aleksandar.stanojkovicdbe@gmail.com         #
#                                                      #
########################################################

#Load packages
library(dplyr)
library(GenomicRanges)
library(IRanges)

#Import dataset

hr <- read_tsv("recomb_intensity.bedgraph", col_names = c("Chromosome", "Start", "End", "Intensity"), show_col_types = FALSE)

#Convert to GRanges
hr_gr <- GRanges(seqnames = hr$Chromosome, ranges = IRanges(start = hr$Start + 1, end = hr$End), Intensity = hr$Intensity)

sv <- sv %>% mutate(SV_ID = row_number())

genome_length <- 7479014

#One row per breakpoint. DEL -> 2 rows (Start, End), INS -> 1 row.
#DEL's two ends always move together when randomized
sv_to_breakpoints <- function(sv_df) {
  del <- filter(sv_df, SV_type == "DEL")
  ins <- filter(sv_df, SV_type == "INS")
  bind_rows(
    transmute(del, SV_ID, Chromosome, SV_type, Position = Start, Breakpoint = "Start"),
    transmute(del, SV_ID, Chromosome, SV_type, Position = End,   Breakpoint = "End"),
    transmute(ins, SV_ID, Chromosome, SV_type, Position = Start, Breakpoint = "Insertion")
  )
}

# Reposition each SV as a whole (preserves length, type)
randomize_svs <- function(sv_df, genome_length) {
  sv_length  <- sv_df$End - sv_df$Start + 1
  max_start  <- genome_length - sv_length + 1
  rand_start <- floor(runif(nrow(sv_df), min = 1, max = max_start + 1))
  data.frame(
    Chromosome = sv_df$Chromosome,
    Start = rand_start,
    End = rand_start + sv_length - 1,
    SV_type = sv_df$SV_type,
    SV_ID = seq_len(nrow(sv_df))
  )
}

calculate_breakpoint_intensity <- function(bp_df, hr_gr) {
  bp_gr <- GRanges(bp_df$Chromosome, IRanges(bp_df$Position, width = 1))
  hit <- findOverlaps(bp_gr, hr_gr, select = "first")
  intensity <- hr_gr$Intensity[hit]
  ifelse(is.na(intensity), 0, intensity)
}

#Permutation test

run_breakpoint_permutation <- function(sv_subset, hr_gr, genome_length, n_perm = 10000) {
  sv_subset <- mutate(sv_subset, SV_ID = row_number())
  mean_intensity <- function(svs) mean(calculate_breakpoint_intensity(sv_to_breakpoints(svs), hr_gr))
  observed_bp <- sv_to_breakpoints(sv_subset)
  observed <- mean(calculate_breakpoint_intensity(observed_bp, hr_gr))
  permuted <- replicate(n_perm, mean_intensity(randomize_svs(sv_subset, genome_length)))
  expected <- mean(permuted)
  list(
    results = data.frame(
      N_SVs = nrow(sv_subset),
      N_breakpoints = nrow(observed_bp),
      Observed = observed,
      Expected = expected,
      SD_expected = sd(permuted),
      Fold_enrichment = observed / expected,
      P_enrichment = (sum(permuted >= observed) + 1) / (n_perm + 1),
      P_depletion  = (sum(permuted <= observed) + 1) / (n_perm + 1)
    ),
    permutations = permuted
  )
}

#Run
set.seed(123)

result_all <- run_breakpoint_permutation(sv, hr_gr, genome_length)
result_del <- run_breakpoint_permutation(filter(sv, SV_type == "DEL"), hr_gr, genome_length)
result_ins <- run_breakpoint_permutation(filter(sv, SV_type == "INS"), hr_gr, genome_length)

results_breakpoints <- bind_rows(
  ALL = result_all$results,
  DEL = result_del$results,
  INS = result_ins$results,
  .id = "SV_type"
)

results_breakpoints$FDR_enrichment <- p.adjust(results_breakpoints$P_enrichment, method = "BH")
results_breakpoints$FDR_depletion  <- p.adjust(results_breakpoints$P_depletion,  method = "BH")

results_breakpoints