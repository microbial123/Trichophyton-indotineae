```shell
#####################################################################################
# Phylogenetic Analysis Pipeline for *Trichophyton indotineae*
This markdown contains the complete phylogenetic analysis pipeline for *T. indotineae* isolates using genome-wide SNPs.

## Requirements
- bcftools
- samtools
- sambamba
- vcftools
- vcf2phylip.py
- IQ-TREE2
- fastplong (for PacBio HiFi data)
- pbmm2 (for PacBio HiFi data alignment)
######################################################################################


# Create and install required tools
wget https://github.com/iqtree/iqtree2/releases/download/v2.3.0/iqtree-2.3.0-Linux.tar.gz
tar -xvzf iqtree-2.3.0-Linux.tar.gz
cd iqtree-2.3.0-Linux/bin
export PATH=$PWD:$PATH

wget https://raw.githubusercontent.com/edgardomortiz/vcf2phylip/master/vcf2phylip.py
chmod +x vcf2phylip.py

conda install -c bioconda vcftools
conda install -c bioconda bcftools

# Install sambamba from source (if pre-compiled binary fails)
wget https://github.com/biod/sambamba/archive/refs/tags/v0.7.1.tar.gz
tar -xvzf v0.7.1.tar.gz
cd sambamba-0.7.1
make
cp bin/sambamba /path/to/bin/

# Sort BAM by coordinate
samtools sort -@ 14 sample.bam -o sample_sort.bam

# Mark duplicates (without removal)
sambamba markdup -t 4 sample_sort.bam sample_sort_markdup.bam

# Quality control for PacBio HiFi data
fastplong -i sample_hifi.fastq \
    -o sample_hifi_clean.fastq \
    -h report.html \
    -j report.json \
    -m 20 \
    -l 500 \
    -A \
    -w 8

# Generate minimap2 index for reference
pbmm2 index reference.fa reference.mmi

# Align PacBio HiFi reads to reference
pbmm2 align reference.mmi sample_hifi_clean.fastq ref.bam \
    --preset HIFI \
    --sort \
    --log-file pbmm2_align.log

# SNP calling with bcftools (mixed Illumina + PacBio data)
bcftools mpileup -Ou -f reference.fna ./all_bam/*.bam \
    --threads 10 --min-MQ 10 --min-BQ 13 --ignore-RG | \
    bcftools call -mv -Oz --threads 10 --ploidy 1 -o 57_samples.vcf.gz

# Filter SNPs for expanded dataset
vcftools --gzvcf 57_samples.vcf.gz \
    --remove-indels \
    --minQ 40 \
    --minDP 5 \
    --max-missing 0.8 \
    --recode --stdout > 57_filtered_snp.vcf

# Convert to PHYLIP and run IQ-TREE2
python vcf2phylip.py -i 57_filtered_snp.vcf
iqtree2 -s 57_filtered_snp.min4.phy -m TEST -bb 1000 -alrt 1000 -nt AUTO
```

