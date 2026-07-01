# Assemblies 

Sequencing libraries were prepared with Native Barcode Kit for 96 samples (SQK-NBD114) and sequencing was performed with PromethION.
Reads were demultiplexed and basecalled with high-accuracy basecalling.

1. Adapter trimming, filtering, and quality check
#
    conda activate porechop
    nohup bash -c 'for f in base*; do /home/programs/Porechop/porechop-runner.py -i $f -o trim_$f --threads 40;done' > output.log &
    
    conda activate nanoplot
    for f in base*; do --fastq $f -t 14 --plots dot --legacy hex -o ./Nanoplot/$f; done

    conda activate chopper
    nohup bash -c 'for f in trim*; do gunzip -c $f | chopper -q 10 -l 2000 | gzip > filt_$f; done

Check quality of processed reads with NanoPlot

2. Assembly, binning, and quality check

We tested different assemblers first: wtdbg2, Flye, Canu, and raven. Raven yielded the best assemblies for our Microcoleus strains. It includes 2 polishing
rounds with racon and it took ~2 min for one assembly.
#
    conda install -c bioconda raven-assembler
    for f in filt*; do raven $f -t 20 --graphical-fragment-assembly $f.raven.gfa; done
    for f in *gfa; do awk '/^S/{print">"$2; print $3}' $f > $f.fa; done
    conda activate metabat2
    for f in *fa; do metabat2 -i $f -o ./$f.bin; done
    #medaka polishing of assemblies; example bash script used
    #!/bin/bash
    barcode=("barcode01" "barcode02" "barcode03" "barcode04" "barcode05" "barcode06" "barcode07" "barcode08" "barcode09" "barcode10" "barcode12" "barcode13" "barcode14" "barcode15" "barcode16" "barcode17" "barcode18" "barcode19" "barcode21" "barcode22" "barcode23" "barcode26" "barcode27" "barcode28" "barcode29")
    for f in "${barcode[@]}"; do medaka_consensus -i "/home/filt_trim_basecalled.pass.$f.fastq.gz" -d "$f.fa" -o "./medaka/$f/" -t 40 -m r1041_e82_400bps_sup_v4.1.0; done
    
    #Quality
    checkm lineage_wf -t 20 -x fa . ./checkm/
    checkm2 predict --threads 20 --input . -x fa --output-directory ./checkm2/
    python quast.py assembly.fasta -o ./quast/ -t 20 --nanopore /home/path/filtered-trimmed-reads.fastq.gz
    for f in *fa; do busco -i $f -m genome -l cyanobacteria_odb10 -c 14 -o ./$f; done
