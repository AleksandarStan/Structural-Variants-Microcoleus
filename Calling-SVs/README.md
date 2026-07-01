# SV calling with Sniffles2
#
    #map reads to the reference
    for f in filt*; do minimap2 -ax map-ont -t 20 /home/Reference.fna $f | samtools sort -o sniffles/$f.bam -T reads.tmp;done
    for f in *bam; do samtools index $f; done
    for f in *bam; do sniffles --input $f --reference /home/Reference.fna --vcf $f.vcf --genotype-ploidy 1; done
    #filter variants
    for f in *vcf; do bcftools view -i 'VAF>0.3 && SVLEN<100000 && SVLEN>-100000 && SUPPORT>5 && INFO/PRECISE=1' $f > ./filtered/filt_"$f";done
    for f in fin*; do bcftools stats $f > $f.out; done

# SV calling with cuteSV
#
    for f in *bam; do cuteSV $f /home/Reference.fna ./cutesv/$f . --genotype
    #filter variants
    for f in *vcf; do bcftools view -i 'SVLEN<100000 && SVLEN>-100000 && INFO/PRECISE=1 && AF>0.3' $f > ./filtered/filt_"$f"; done

# SV calling with svim-asm
#
    for f in *.fasta; do minimap2 -a -x asm10 -t 20 /home/Reference.fna $f > $f.sam; done
    for f in *sam; do samtools sort -o $f.sorted.bam $f; done
    for f in *sorted.bam; do samtools index $f; done
    for f in *sorted.bam; do svim-asm haploid ./svim/$f $f /home/Reference.fna; done
    #filter variants
    for f in *vcf; do bcftools view -i 'SVLEN<100000 && SVLEN>-100000' $f > ./filtered/filt_"$f"; done

# Merging SVs idetified by three callers per strain and then merging on a population-level
#
    find "$(realpath filtered)" -type f | sort > cutesv_path.txt
    find "$(realpath filtered)" -type f | sort > sniffles_path.txt
    find "$(realpath filtered)" -type f | sort > svim_path.txt
    #Line number in all path files correspond to 1 strain, so we merge them and create one output file per strain
    paste -d '\n' cutesv_path.txt sniffles_path.txt svim_path.txt | awk '{fname = sprintf("output_%02d", int((NR+2)/3)); print $0 > fname}'
    #Individual files are then merged with SURVIVOR, resulting in one vcf per strain with SVs detected by all 3 callers
    for f in output*; do SURVIVOR merge $f 1000 3 1 1 0 50 merged_$f.vcf; done
    #Now when we have 66 individual vcf files corresponding to 1 strain, we merge them on a population-level
    ls merged*.vcf > list_merged
    SURVIVOR merge list_merged 1000 1 1 1 0 50 merged.vcf
    #remove SVs present in <3 strains
    bcftools view -i 'SUPP!="01"' merged.vcf > nosupp1.vcf
    bcftools view -i 'SUPP!="02"' nosupp1.vcf > final.vcf
    #rename the strains
    bcftools reheader -s names final.vcf > renamed_final.vcf

# Annotate SVs with SnpEff
#
    #download reference genome
    Oscillatoria_nigro_viridis_pcc_7112_gca_000317475
    java -jar /home/programs/snpEff.jar eff -o vcf -v Oscillatoria_nigro_viridis_pcc_7112_gca_000317475 renamed_final.vcf > renamed_annotated_final.vcf

# Extract information from vcf file
    bcftools query -f '%CHROM\t%POS[\t%GT]\n' renamed_final.vcf > sv_matrix.txt #this will be our presence/absence genetic matrix for LFMM and RDA
    bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/SVLEN\t%INFO/SUPP\t%INFO/ANN\n' renamed_final_annotated.vcf > sv_info.tsv
