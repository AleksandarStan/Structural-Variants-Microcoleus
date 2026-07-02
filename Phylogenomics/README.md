Species trees generated with Orthofinder and ASTRAL

# Orthofinder
Collect all the faa files generated with prokka and run Orthofinder
#
    orthofinder -f ./orthofinder/ -t 24 -a 24 -M msa

Generated multiple sequence alignment has 522,460 amino-acid sites.

# IQTREE
Test the best model and run iqtree. Alignment can be found at [link]
#
    iqtree -s SpeciesTreeAlignment.fa -m TESTONLY -T 24
    iqtree -s SpeciesTreeAlignment.fa -m JTT+F+I+G4 -T 24 -B 2000

# ASTRAL
Collect single-copy ortholog gene trees inferred by Orthofinder.

    for f in *fa; do muscle -in $f -out ./single_copy_align/"$f"_al.fa; done
    for f in *fa; do iqtree -s $f -m TEST -b 1000 -T AUTO
    #list all files in the directory and merge individual gene trees, 1 tree per 1 line
    for f in OG*; do echo $f; awk '{print}' $f >> all.gene.txt; done
    #individual strains across different gene trees had different names (as genes accessions were different), so rename them
    sed -E 's/([A-Za-z0-9]+_barcode[0-9]+)_[^:,)]+/\1/g' all_gene.txt > all_renamed.txt
    #then we can run Astral
    java -Xmx47g -jar /home/programs/Astral/Astral.5.7.8/Astral/astral.5.7.8.jar -i all_renamed.txt -o ASTRAL_species.tre
