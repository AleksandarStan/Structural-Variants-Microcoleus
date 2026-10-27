File with detected regions subjected to homologous recombination was taken from [Stanojković et al. (2024)] (https://www.nature.com/articles/s41467-024-46459-6).

Recombination intensity file was created with bedtools genomecov.

#
    bedtools genomecov -i gubbins_out.recombination_predictions.gff -g genome.txt -bg > recomb_intensity.bedgraph
