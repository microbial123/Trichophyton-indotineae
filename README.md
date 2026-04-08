# *Trichophyton indotineae*
Deciphering the Genomic Landscape of *Trichophyton indotineae* in China and Establishing a Quantitative Model for Azole Resistance Prediction

## Gene_Annotation_commands


```shell
# Genome Annotation and Virulence Factor Analysis Pipeline for *Trichophyton indotineae*
This markdown contains the complete genome annotation and virulence factor identification pipeline for T. indotineae isolates, including gene prediction, functional annotation, orthologous gene identification, and GO enrichment analysis.

## Requirements
- Funannotate (v1.8.15+)
- BLAST+ (ncbi-blast)
- DIAMOND
- OrthoFinder
- eggNOG-mapper
- SeqKit
- Python 3 with pandas

## Database Requirements
- PHI-base (Pathogen-Host Interactions database)
- DFVF (Database of Fungal Virulence Factors)
- eggNOG database (for functional annotation)
#


# PHI (Pathogen-Host Interactions) Database Annotation
## Download latest PHI-base database
wget https://raw.githubusercontent.com/PHI-base/data/master/releases/phi-base_current.fas
wget https://raw.githubusercontent.com/PHI-base/data/master/releases/phi-base_current.csv

## Create PHI-base BLAST database
makeblastdb -in phi-base_current.fas -dbtype prot -out phidb

## Run BLASTX against PHI database
blastx -query genome_consensus.fa -db phidb -out blastx_results.txt -evalue 1e-5 -num_threads 8 -outfmt 6

## Run DIAMOND against PHI database (alternative method)
diamond makedb --db phi_db.dmnd --in phi-base_current.fas
diamond blastp \
    -d phi_db.dmnd \
    -q predicted_proteins.fa \
    -o phi_blast_diamond.m8 \
    --evalue 1e-5 \
    --outfmt 6 \
    --threads 10

## Run BLASTP against PHI database (with best hit only)
blastp -query predicted_proteins.fa -db phidb \
    -out phi_blastp.txt \
    -evalue 1e-5 \
    -outfmt 6 \
    -num_threads 18 \
    -max_target_seqs 1

## Filter BLAST results by percent identity (≥60%)
awk '$3 >= 60' phi_blastp.txt > phi_blastp_filtered_60.txt

# DFVF (Database of Fungal Virulence Factors) Annotation
## Download and prepare DFVF database
## (Assumes DFVF database files are downloaded and formatted)

## Run BLASTP against DFVF database
blastp -query predicted_proteins.fa -db dfvf_db/dfvf_db \
    -out dfvf_blastp.txt \
    -evalue 1e-5 \
    -outfmt 6 \
    -num_threads 18 \
    -max_target_seqs 1


# Funannotate Genome Annotation Pipeline
## Set Funannotate database environment variable
echo 'export FUNANNOTATE_DB=/path/to/funannotate_db' >> ~/.bashrc
source ~/.bashrc

## Download Funannotate databases
funannotate setup -b ascomycota -d ./funannotate_db --force -w

## Soft-mask repetitive regions
funannotate mask -i genome.fa -o genome_softmasked.fa --cpus 20

## Predict genes (for Trichophyton indotineae)
funannotate predict -i genome_softmasked.fa \
    --cpus 35 \
    -o funannotate_out \
    --species "Trichophyton indotineae" \
    -d ./funannotate_db \
    --busco_db ascomycota

# OrthoFinder for Orthologous Gene Identification
## Install OrthoFinder
conda install -c bioconda orthofinder

## Prepare protein files for all isolates
cp isolate1_funannotate/predict_results/Trichophyton_indotineae.proteins.fa ./isolate1.proteins.fa
cp isolate2_funannotate/predict_results/Trichophyton_indotineae.proteins.fa ./isolate2.proteins.fa
cp isolate3_funannotate/predict_results/Trichophyton_indotineae.proteins.fa ./isolate3.proteins.fa
cp reference_funannotate/predict_results/Trichophyton_indotineae.proteins.fa ./reference.proteins.fa

## Run OrthoFinder
orthofinder -f ./protein_dir -t 14 -a 14

# GO Enrichment Analysis with eggNOG-mapper
## Extract common gene IDs from OrthoFinder results
## (Assumes common_gene_ids.txt is generated from OrthoFinder output)

## Extract protein sequences for common genes
seqkit grep -f common_gene_ids.txt Trichophyton_indotineae.proteins.fa -o common_genes.proteins.fa

## Run eggNOG-mapper for functional annotation
python /path/to/eggnog-mapper/emapper.py \
    -i common_genes.proteins.fa \
    -o eggNOG_output \
    --cpu 14 \
    --data_dir /path/to/eggnog_database

## Extract GO terms from eggNOG output
awk -F'\t' '{print $10}' eggNOG_output.emapper_plot.txt | tr ',' '\n' | grep "GO:" | sort > go_terms.txt

## Count GO term frequency
sort go_terms.txt | uniq -c | sort -nr | awk '{print $2 "\t" $1}' > go_frequency.txt

## Remove NA rows for GO analysis
grep -v "NA" go_frequency.txt > go_frequency_noNA.txt

## Separate GO categories (BP, CC, MF) and select top 15 for plotting
```

## CNV_genome_commands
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


## Phylogenetic-tree_commands
```shell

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
#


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


scatter_simple.py

