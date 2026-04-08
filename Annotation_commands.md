```shell
########################################################################################
# Genome Annotation and Virulence Factor Analysis Pipeline for *Trichophyton indotineae*
This markdown contains the complete genome annotation and virulence factor identification pipeline for *T. indotineae* isolates, including gene prediction, functional annotation, orthologous gene identification, and GO enrichment analysis.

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
#########################################################################################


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

