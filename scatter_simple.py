# -*- coding: utf-8 -*-
"""
Created on Thu Aug 28 09:41:13 2025

@author: huyx6
"""

import argparse
import pandas as pd
import matplotlib.pyplot as plt


def plot_scatter(cnr_file, seg_file=None, output_file=None):
    # Read CNR file
    cnr = pd.read_csv(cnr_file, sep="\t")

    # Sort by chromosome
    chrom_order = sorted(cnr['chromosome'].unique(), key=lambda x: (x.isdigit(), x))
    cnr['chromosome'] = pd.Categorical(cnr['chromosome'], categories=chrom_order, ordered=True)
    cnr = cnr.sort_values(['chromosome', 'start'])

    # Calculate genome-wide x-coordinate (genome_pos) for each point
    positions = []
    offset = 0
    chrom_ticks = []
    chrom_labels = []
    # Store start position of each chromosome
    chrom_offsets = {}  
    # Store length of each chromosome
    chrom_lengths = {}  
    for chrom in chrom_order:
        chrom_df = cnr[cnr['chromosome'] == chrom]
        chrom_offsets[chrom] = offset
        chrom_lengths[chrom] = len(chrom_df)
        positions.extend(range(offset, offset + len(chrom_df)))
        chrom_ticks.append(offset + len(chrom_df) // 2)
        chrom_labels.append(chrom)
        offset += len(chrom_df)
    cnr['genome_pos'] = positions

    # Plot CNR points
    fig, ax = plt.subplots(figsize=(13, 4))
    ax.scatter(cnr['genome_pos'], cnr['log2'], s=10, color="#606060", alpha=0.2)
    ax.axhline(0, color="black", linewidth=1)

    # Chromosome separation lines
    offset = 0
    for chrom in chrom_order[:-1]:
        offset += len(cnr[cnr['chromosome'] == chrom])
        ax.axvline(x=offset, color='grey', linestyle='--', linewidth=1.3)

    # Set highlight region
    highlight_chrom = "JAJVHL010000003.1"  
    highlight_start = 2121925
    highlight_end = 2123699

    # If SEG file is provided
    if seg_file:
        seg = pd.read_csv(seg_file, sep="\t")

        seg_positions = []
        seg_colors = []
        seg_sizes = []
        seg_alpha = []
        for _, row in seg.iterrows():
            if row['chromosome'] not in chrom_offsets:
                continue
            # Map the midpoint of the bin to the corresponding chromosome segment using proportion
            chrom_df = cnr[cnr['chromosome'] == row['chromosome']]
            chrom_offset = chrom_offsets[row['chromosome']]
            chrom_start = chrom_df['start'].iloc[0]
            chrom_end = chrom_df['end'].iloc[-1]
            relative_pos = (row['start'] + row['end']) / 2
            scale = (relative_pos - chrom_start) / (chrom_end - chrom_start)
            genome_pos = chrom_offset + int(scale * len(chrom_df))
            seg_positions.append(genome_pos)

            # Check if within highlight region
            if (row['chromosome'] == highlight_chrom and
                highlight_start <= relative_pos <= highlight_end):
                seg_colors.append("#1874CD")
                # Larger size for highlighted points
                seg_sizes.append(18)  
                seg_alpha.append(1)
            else:
                seg_colors.append("darkorange")
                seg_sizes.append(10)
                seg_alpha.append(0.5)

        # Plot SEG points
        ax.scatter(seg_positions, seg['log2'], color=seg_colors, s=seg_sizes, alpha=seg_alpha)

    # Calculate genome_pos range for highlight region and add background band
    if highlight_chrom in chrom_offsets:
        chrom_df = cnr[cnr['chromosome'] == highlight_chrom]
        chrom_offset = chrom_offsets[highlight_chrom]
        chrom_start = chrom_df['start'].iloc[0]
        chrom_end = chrom_df['end'].iloc[-1]

        # Convert highlight_start and highlight_end to genome_pos range
        scale_start = (highlight_start - chrom_start) / (chrom_end - chrom_start)
        scale_end = (highlight_end - chrom_start) / (chrom_end - chrom_start)
        highlight_x_start = chrom_offset + int(scale_start * len(chrom_df))
        highlight_x_end = chrom_offset + int(scale_end * len(chrom_df))

        # Add background band
        ax.axvspan(highlight_x_start, highlight_x_end, color="#1874CD", alpha=0.6)

    # Set X-axis
    ax.set_xticks(chrom_ticks)
    ax.set_xticklabels(chrom_labels)
    ax.set_xlim(0, len(cnr['genome_pos']) - 1)
    ax.set_ylabel("Copy ratio (log2)", fontsize=18)
    ax.tick_params(axis='x', labelsize=14)
    ax.tick_params(axis='y', labelsize=14)
    plt.tight_layout()

    # Save as PDF
    if output_file:
        if not output_file.endswith('.png'):
            output_file = output_file.rsplit('.', 1)[0] + '.png'
        plt.savefig(output_file, dpi=300, format='png')
    else:
        plt.show()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="CNV scatter plot for all chromosomes")
    parser.add_argument("cnr", help="Input CNR file")
    parser.add_argument("-s", "--segments", help="Segments file (optional)")
    parser.add_argument("-o", "--output", help="Output image file (PDF)")
    args = parser.parse_args()

    plot_scatter(args.cnr, args.segments, args.output)