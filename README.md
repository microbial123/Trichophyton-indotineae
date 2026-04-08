
# *Trichophyton indotineae* Genomics Analysis Pipeline

[![Bioinformatics](https://img.shields.io/badge/Bioinformatics-Genomics-orange)](https://github.com/topics/bioinformatics)
[![Genome Analysis](https://img.shields.io/badge/Genome-Analysis-success)](https://github.com/topics/genome-analysis)

A comprehensive bioinformatics pipeline for genomic analysis of *Trichophyton indotineae*, including genome annotation, copy number variation (CNV) detection, and phylogenetic tree construction. This pipeline supports research on antifungal resistance mechanisms and epidemiological surveillance of dermatophytoses.

## Overview

This repository contains a complete set of tools and protocols for analyzing *Trichophyton indotineae* genomes, designed to support large-scale genomic studies of emerging antifungal-resistant dermatophytes. The pipeline integrates multiple bioinformatics software packages and custom Python scripts for genomic data processing, annotation, and visualization.

## Pipeline Components

### 1. Genome Annotation and Virulence Factor Analysis
**File:** `Annotation_commands.md`

Complete pipeline for structural and functional genome annotation, including:
- Gene prediction using Funannotate
- Virulence factor identification against PHI-base and DFVF databases
- Orthologous gene clustering with OrthoFinder
- Gene Ontology (GO) enrichment analysis using eggNOG-mapper

**Key Features:**
- Automated BLAST and DIAMOND searches against virulence databases
- Protein-coding gene prediction with BUSCO validation
- Comparative genomics across multiple isolates

### 2. Copy Number Variation (CNV) Detection
**File:** `CNV_genome_commands.md`

CNVkit-based pipeline for detecting genomic copy number variations:
- Whole-genome CNV analysis with BWA alignment
- BAM file processing and duplicate marking
- CNV calling with reference genome normalization
- Depth calculation and log2 ratio transformation
- Custom visualization with `scatter_simple.py`

**Key Features:**
- Optimized for *T. indotineae* reference genome (GCA_023065905.1)
- Batch processing capabilities for multiple samples
- Statistical filtering based on log2 ratios and coverage weights

### 3. Phylogenetic Analysis
**File:** `Phylogenetic-tree_commands.md`

Phylogenetic tree construction from genome-wide SNP data:
- Hybrid assembly support (Illumina + PacBio HiFi)
- SNP calling with bcftools
- Maximum-likelihood phylogeny with IQ-TREE2
- Bootstrap and SH-aLRT support tests

**Key Features:**
- Scalable to large sample sets (50+ isolates)
- Quality filtering for high-confidence SNPs
- VCF to PHYLIP conversion with `vcf2phylip.py`

### 4. Custom Visualization Tools
**File:** `scatter_simple.py`

Python script for generating publication-quality CNV scatter plots:
- Whole-genome CNV visualization
- Chromosome-aware plotting with custom highlighting
- Support for CNR and SEG file formats
- Publication-ready output (300 DPI PNG)

**Usage:**
```bash
python scatter_simple.py sample.cnr -s sample.cns -o output.png
```

## Requirements

### Core Dependencies
- **Python 3.10+** with pandas, matplotlib, argparse
- **Conda** (recommended for bioinformatics tools)

### Bioinformatics Tools
- **Funannotate** (v1.8.15+): Genome annotation
- **CNVkit**: Copy number variation detection
- **OrthoFinder**: Orthologous gene identification
- **IQ-TREE2**: Phylogenetic inference
- **BLAST+ / DIAMOND**: Sequence similarity searches
- **bcftools**: Variant calling
- **samtools**: BAM file processing
- **eggNOG-mapper**: Functional annotation

### Reference Databases
- PHI-base (Pathogen-Host Interactions)
- DFVF (Database of Fungal Virulence Factors)
- eggNOG database (for GO annotation)
- BUSCO databases (for quality assessment)

## Installation

### 1. Clone the repository
```bash
git clone https://github.com/yourusername/T-indotineae-genomics.git
cd T-indotineae-genomics
```

### 2. Create conda environment
```bash
conda create -n t_indotineae python=3.10
conda activate t_indotineae
```

### 3. Install bioinformatics tools
```bash
# CNV analysis
conda install -c bioconda -c conda-forge cnvkit bwa samtools

# Annotation
conda install -c bioconda funannotate blast diamond

# Phylogenetics
conda install -c bioconda iqtree vcftools bcftools orthofinder
```

### 4. Install Python dependencies
```bash
pip install pandas matplotlib
```

## Quick Start

### 1. Genome Annotation
```bash
# Set up Funannotate databases
funannotate setup -b ascomycota -d ./funannotate_db --force -w

# Run gene prediction
funannotate predict -i genome.fa --cpus 35 -o funannotate_out \
    --species "Trichophyton indotineae" -d ./funannotate_db \
    --busco_db ascomycota
```

### 2. CNV Detection
```bash
# Index reference genome
bwa index GCA_023065905.1_ASM2306590v1_genomic.fna
samtools faidx GCA_023065905.1_ASM2306590v1_genomic.fna

# Run CNVkit batch analysis
cnvkit.py batch *.bam --normal control.bam \
    --fasta GCA_023065905.1_ASM2306590v1_genomic.fna \
    --method wgs --output-dir cnvkit_out --processes 18
```

### 3. Phylogenetic Analysis
```bash
# SNP calling
bcftools mpileup -Ou -f reference.fna ./*.bam \
    --threads 10 --min-MQ 10 --min-BQ 13 | \
bcftools call -mv -Oz --threads 10 --ploidy 1 -o samples.vcf.gz

# Build phylogenetic tree
python vcf2phylip.py -i filtered_snp.vcf
iqtree2 -s filtered_snp.min4.phy -m TEST -bb 1000 -alrt 1000 -nt AUTO
```

### 4. Visualization
```bash
# Generate CNV scatter plot
python scatter_simple.py sample.cnr -s sample.cns -o cnv_plot.png
```

## Documentation

Detailed protocol information available in markdown files:
- **[Annotation Commands](Annotation_commands.md)** - Genome annotation and virulence factor analysis
- **[CNV Analysis Commands](CNV_genome_commands.md)** - Copy number variation detection
- **[Phylogenetic Analysis Commands](Phylogenetic-tree_commands.md)** - Phylogenetic tree construction

## Reference Genome

This pipeline is optimized for:
- **Species:** *Trichophyton indotineae*
- **Reference:** GCA_023065905.1_ASM2306590v1_genomic
- **Taxonomy:** Ascomycota; Eurotiomycetes; Onygenales; Arthrodermataceae

## Output Files

### Annotation Outputs
- `*.proteins.fa` - Predicted protein sequences
- `phi_blastp_filtered_60.txt` - PHI-base virulence factors
- `dfvf_blastp.txt` - DFVF annotations
- `eggNOG_output.emapper.plot.txt` - GO term assignments

### CNV Outputs
- `*.cnr` - Copy number ratios (bin-level)
- `*.cns` - Copy number segments
- `*-scatter.png` - CNV visualization plots
- `depth_log2.txt` - Log2-transformed depth values

### Phylogenetics Outputs
- `*.vcf.gz` - Filtered SNP calls
- `*.phy` - PHYLIP alignment
- `*.treefile` - Maximum-likelihood tree
- `*.log` - IQ-TREE analysis logs

## Computational Requirements

### Minimum Requirements
- **CPU:** 8 cores
- **RAM:** 32 GB
- **Storage:** 500 GB (for reference databases and intermediate files)

### Recommended Configuration
- **CPU:** 20+ cores
- **RAM:** 128 GB
- **Storage:** 2 TB SSD
- **OS:** Linux (Ubuntu 20.04+ or CentOS 7+)

## Citation

If you use this pipeline in your research, please cite:

> Deciphering the Genomic Landscape of Trichophyton indotineae in China and Establishing a Quantitative Model for Azole Resistance Prediction


## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## Contact

For questions, issues, or suggestions:
- Open an issue on GitHub
- Contact: [21818106@zju.edu.cn]

## Acknowledgments

- Funannotate development team
- CNVkit development team
- IQ-TREE2 development team
- PHI-base and DFVF database maintainers
- eggNOG database consortium

---

**Note:** This pipeline is specifically designed for research on *Trichophyton indotineae* and related dermatophytes. For other fungal pathogens, parameter optimization may be required.

