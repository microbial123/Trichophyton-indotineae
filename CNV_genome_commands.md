```shell
###########################################################################
CNVkit Analysis Pipeline for Trichophyton indotineae
This repository contains the complete CNV analysis pipeline for T. indotineae isolates.

Requirements
CNVkit (conda installation recommended)
Samtools
BWA
Python 3.10 with pandas
############################################################################


# Create conda environment
conda create -n cnvkit_env python=3.10 pandas=1.5.3 cnvkit -c bioconda -c conda-forge
conda activate cnvkit_env

# Index reference genome
samtools faidx GCA_023065905.1_ASM2306590v1_genomic.fna
bwa index GCA_023065905.1_ASM2306590v1_genomic.fna

# Generate whole genome BED file
awk '{print $1"\t0\t"$2}' GCA_023065905.1_ASM2306590v1_genomic.fna.fai > whole_genome.bed

# Generate accessible regions (exclude N regions)
cnvkit.py access GCA_023065905.1_ASM2306590v1_genomic.fna -o ref_access.bed

# BWA alignment
bwa mem -t 20 GCA_023065905.1_ASM2306590v1_genomic.fna sample_R1.fq.gz sample_R2.fq.gz > sample.sam

# SAM to BAM conversion
samtools view -@ 20 -b -o sample.bam sample.sam

# Sort by read name
samtools sort -n -@ 8 -o sample_sort_n.bam sample.bam

# Fix mate information
samtools fixmate -m sample_sort_n.bam sample_fix.bam

# Sort by coordinate
samtools sort -@ 8 -o sample_sort.bam sample_fix.bam

# Remove PCR duplicates
samtools markdup -@ 8 -r -s sample_sort.bam sample_markdup.bam -f dupstats.txt

# Index BAM file
samtools index sample_markdup.bam

# Batch run CNVkit (case + control)
cnvkit.py batch sample1.bam sample2.bam sample3.bam \
    --normal control.bam \
    --fasta GCA_023065905.1_ASM2306590v1_genomic.fna \
    --access ref_access.bed \
    --method wgs \
    --drop-low-coverage \
    --output-dir cnvkit_out \
    --output-reference cnvkit_out/ref.cnn \
    --processes 18 \
    --diagram --scatter

# Generate scatter plot 
cnvkit.py scatter sample.cnr -s sample.cns -o sample-scatter.png

# Generate diagram 
cnvkit.py diagram sample.cnr -s sample.cns -o sample-diagram.pdf

# Filter CNS file based on log2 ratio and weight
awk '$5 > 1.5 || $5 < -0.8 && $6 > 0.8' sample.cns > sample_filtered.cns

# Calculate depth for a specific region
samtools depth -a -r "JAJVHL010000003.1:2100000-2140000" sample.bam > region.depth.txt

# Calculate genome-wide average depth
samtools depth -a sample.bam | awk '{sum+=$3} END {print "Average Depth =", sum/NR}'

# Calculate average depth with 200bp sliding windows
awk '{
    window_start = int(($2-1)/200)*200
    key = $1 "\t" window_start
    sum[key] += $3
    count[key]++
} END {
    for (key in sum) {
        split(key, parts, "\t")
        chr = parts[1]
        start = parts[2]
        mid = start + 100
        avg_depth = sum[key] / count[key]
        print chr "\t" mid "\t" avg_depth
    }
}' sample_depth.txt | sort -k1,1 -k2,2n > depth_avg200bp.txt

# Calculate log2-transformed CNV values
awk -v divisor=MEAN_DEPTH '{
    ratio = $3 / divisor
    log2 = sprintf("%.4f", log(ratio)/log(2))
    print $1, $2, $3, ratio, log2
}' OFS="\t" depth_avg200bp.txt > depth_log2.txt
```

