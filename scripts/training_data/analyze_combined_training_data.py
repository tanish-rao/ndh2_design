#!/usr/bin/env python3
"""
Analyze combined training datasets for presentation
"""
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO
from collections import Counter

# Color scheme
colors_orange = '#FF8C00'
colors_grey = '#808080'

def remove_spines(ax):
    """Remove top and right spines from axis"""
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

def load_txt_format(txt_file):
    """Load sequences from GenSLM txt format (codon space-separated)"""
    sequences = []
    with open(txt_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('>'):
                # Convert codon sequence to protein
                codons = line.split()
                dna_seq = ''.join(codons)
                try:
                    from Bio.Seq import Seq
                    protein_seq = str(Seq(dna_seq).translate(to_stop=False))
                    sequences.append(protein_seq)
                except:
                    pass
    return sequences

def classify_membrane_bound(seq):
    """Classify sequence as membrane-bound or soluble"""
    hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
    
    # Check max hydrophobic stretch
    max_stretch = 0
    current_stretch = 0
    for aa in seq:
        if aa in hydrophobic:
            current_stretch += 1
            max_stretch = max(max_stretch, current_stretch)
        else:
            current_stretch = 0
    
    # Check C-terminal hydrophobicity (last 30 aa)
    c_term = seq[-30:] if len(seq) >= 30 else seq
    c_term_hydro = sum(1 for aa in c_term if aa in hydrophobic) / len(c_term) * 100
    
    # Classification criteria
    is_membrane = (max_stretch >= 20) or (c_term_hydro >= 60)
    
    return is_membrane, max_stretch, c_term_hydro

def analyze_sequences(sequences, name):
    """Analyze a list of protein sequences"""
    lengths = [len(seq) for seq in sequences]
    
    # Amino acid composition
    all_aas = ''.join(sequences)
    aa_counts = Counter(all_aas)
    total_aas = sum(aa_counts.values())
    aa_freq = {aa: (count/total_aas)*100 for aa, count in aa_counts.items()}
    
    # Hydrophobicity and membrane classification
    hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
    hydro_percentages = []
    membrane_count = 0
    soluble_count = 0
    
    for seq in sequences:
        hydro_count = sum(1 for aa in seq if aa in hydrophobic)
        hydro_percentages.append((hydro_count / len(seq)) * 100)
        
        is_membrane, _, _ = classify_membrane_bound(seq)
        if is_membrane:
            membrane_count += 1
        else:
            soluble_count += 1
    
    membrane_pct = (membrane_count / len(sequences)) * 100
    soluble_pct = (soluble_count / len(sequences)) * 100
    
    print(f"\n{name}:")
    print(f"  Sequences: {len(sequences):,}")
    print(f"  Membrane-bound: {membrane_count:,} ({membrane_pct:.1f}%)")
    print(f"  Soluble: {soluble_count:,} ({soluble_pct:.1f}%)")
    print(f"  Mean length: {np.mean(lengths):.1f} aa")
    print(f"  Length range: {min(lengths)}-{max(lengths)} aa")
    print(f"  Mean hydrophobicity: {np.mean(hydro_percentages):.1f}%")
    
    return {
        'name': name,
        'count': len(sequences),
        'membrane_count': membrane_count,
        'soluble_count': soluble_count,
        'membrane_pct': membrane_pct,
        'soluble_pct': soluble_pct,
        'lengths': lengths,
        'mean_length': np.mean(lengths),
        'median_length': np.median(lengths),
        'min_length': min(lengths),
        'max_length': max(lengths),
        'std_length': np.std(lengths),
        'aa_freq': aa_freq,
        'hydro_percentages': hydro_percentages,
        'mean_hydro': np.mean(hydro_percentages)
    }

print("=" * 70)
print("ANALYZING COMBINED TRAINING DATASETS")
print("=" * 70)

# Load metadata for balanced dataset
import json
print("\nLoading metadata for balanced dataset...")
with open('ndh2_training_metadata.json', 'r') as f:
    balanced_metadata = json.load(f)

# Load original dataset
print("\nLoading original training dataset (checkpoint-9000)...")
original_seqs = load_txt_format('reference_data_old/ndh2_train.txt')
# For original dataset: 80% soluble, 20% membrane (from documentation)
original_total = len(original_seqs)
original_membrane = int(original_total * 0.20)
original_soluble = original_total - original_membrane

# Load balanced dataset
print("\nLoading balanced training dataset (current)...")
balanced_seqs = list(SeqIO.parse('ndh2_training_balanced.fasta', 'fasta'))
balanced_proteins = [str(seq.seq) for seq in balanced_seqs]
# Use metadata for classification
balanced_membrane = balanced_metadata['membrane_count']
balanced_soluble = balanced_metadata['soluble_count']

# Analyze sequences (without re-classifying)
def analyze_sequences_with_classification(sequences, name, membrane_count, soluble_count):
    """Analyze sequences using provided classification"""
    lengths = [len(seq) for seq in sequences]
    
    # Amino acid composition
    all_aas = ''.join(sequences)
    aa_counts = Counter(all_aas)
    total_aas = sum(aa_counts.values())
    aa_freq = {aa: (count/total_aas)*100 for aa, count in aa_counts.items()}
    
    # Hydrophobicity
    hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
    hydro_percentages = []
    for seq in sequences:
        hydro_count = sum(1 for aa in seq if aa in hydrophobic)
        hydro_percentages.append((hydro_count / len(seq)) * 100)
    
    membrane_pct = (membrane_count / len(sequences)) * 100
    soluble_pct = (soluble_count / len(sequences)) * 100
    
    print(f"\n{name}:")
    print(f"  Sequences: {len(sequences):,}")
    print(f"  Membrane-bound: {membrane_count:,} ({membrane_pct:.1f}%)")
    print(f"  Soluble: {soluble_count:,} ({soluble_pct:.1f}%)")
    print(f"  Mean length: {np.mean(lengths):.1f} aa")
    print(f"  Length range: {min(lengths)}-{max(lengths)} aa")
    print(f"  Mean hydrophobicity: {np.mean(hydro_percentages):.1f}%")
    
    return {
        'name': name,
        'count': len(sequences),
        'membrane_count': membrane_count,
        'soluble_count': soluble_count,
        'membrane_pct': membrane_pct,
        'soluble_pct': soluble_pct,
        'lengths': lengths,
        'mean_length': np.mean(lengths),
        'median_length': np.median(lengths),
        'min_length': min(lengths),
        'max_length': max(lengths),
        'std_length': np.std(lengths),
        'aa_freq': aa_freq,
        'hydro_percentages': hydro_percentages,
        'mean_hydro': np.mean(hydro_percentages)
    }

original_stats = analyze_sequences_with_classification(
    original_seqs, "Original Dataset (checkpoint-9000)", 
    original_membrane, original_soluble
)

balanced_stats = analyze_sequences_with_classification(
    balanced_proteins, "Balanced Dataset (current)",
    balanced_membrane, balanced_soluble
)

# Combine datasets
print("\nCombining datasets...")
combined_seqs = original_seqs + balanced_proteins
combined_membrane = original_membrane + balanced_membrane
combined_soluble = original_soluble + balanced_soluble
combined_stats = analyze_sequences_with_classification(
    combined_seqs, "Combined Training Data",
    combined_membrane, combined_soluble
)

print("\n" + "=" * 70)
print("CREATING FIGURES")
print("=" * 70)

# Figure 1: Membrane-bound vs Soluble Classification
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

datasets = ['Original\n(7,520)', 'Balanced\n(2,275)', 'Combined\n(9,795)']
all_stats = [original_stats, balanced_stats, combined_stats]

# Stacked bar chart
membrane_counts = [s['membrane_count'] for s in all_stats]
soluble_counts = [s['soluble_count'] for s in all_stats]
x = np.arange(len(datasets))
width = 0.6

bars1 = ax1.bar(x, membrane_counts, width, label='Membrane-bound', 
               color=colors_orange, alpha=0.8, edgecolor='black')
bars2 = ax1.bar(x, soluble_counts, width, bottom=membrane_counts,
               label='Soluble', color=colors_grey, alpha=0.8, edgecolor='black')

ax1.set_ylabel('Number of Sequences', fontsize=12, fontweight='bold')
ax1.set_title('Membrane-bound vs Soluble Classification', fontsize=14, fontweight='bold')
ax1.set_xticks(x)
ax1.set_xticklabels(datasets)
ax1.legend(fontsize=11)
ax1.set_ylim(0, max([s['count'] for s in all_stats]) * 1.15)
remove_spines(ax1)

# Add percentage labels
for i, (mem, sol) in enumerate(zip(membrane_counts, soluble_counts)):
    ax1.text(i, mem/2, f'{mem:,}\n({all_stats[i]["membrane_pct"]:.1f}%)',
            ha='center', va='center', fontsize=10, fontweight='bold', color='white')
    ax1.text(i, mem + sol/2, f'{sol:,}\n({all_stats[i]["soluble_pct"]:.1f}%)',
            ha='center', va='center', fontsize=10, fontweight='bold', color='white')

# Percentage comparison
membrane_pcts = [s['membrane_pct'] for s in all_stats]
soluble_pcts = [s['soluble_pct'] for s in all_stats]

bars1 = ax2.bar(x - width/4, membrane_pcts, width/2, label='Membrane-bound',
               color=colors_orange, alpha=0.8, edgecolor='black')
bars2 = ax2.bar(x + width/4, soluble_pcts, width/2, label='Soluble',
               color=colors_grey, alpha=0.8, edgecolor='black')

ax2.set_ylabel('Percentage (%)', fontsize=12, fontweight='bold')
ax2.set_title('Classification Distribution', fontsize=14, fontweight='bold')
ax2.set_xticks(x)
ax2.set_xticklabels(datasets)
ax2.legend(fontsize=11)
ax2.set_ylim(0, 115)
remove_spines(ax2)

# Add value labels
for bars in [bars1, bars2]:
    for bar in bars:
        height = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width()/2., height + 3,
                f'{height:.1f}%', ha='center', va='bottom', fontsize=10, fontweight='bold')

plt.tight_layout()
plt.savefig('training_data_figure1_classification.png', dpi=300, bbox_inches='tight')
print("\n✓ Saved training_data_figure1_classification.png")
plt.close()

# Figure 2: Overview comparison
fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14, 10))

colors = [colors_grey, colors_orange, '#4CAF50']

# Sequence counts
counts = [s['count'] for s in all_stats]
bars = ax1.bar(datasets, counts, color=colors, alpha=0.8, edgecolor='black')
ax1.set_ylabel('Number of Sequences', fontsize=12, fontweight='bold')
ax1.set_title('Training Dataset Sizes', fontsize=14, fontweight='bold')
ax1.set_ylim(0, max(counts) * 1.15)
remove_spines(ax1)
for bar, count in zip(bars, counts):
    ax1.text(bar.get_x() + bar.get_width()/2., count + max(counts)*0.05,
            f'{count:,}', ha='center', va='bottom', fontsize=11, fontweight='bold')

# Mean lengths
mean_lengths = [s['mean_length'] for s in all_stats]
bars = ax2.bar(datasets, mean_lengths, color=colors, alpha=0.8, edgecolor='black')
ax2.set_ylabel('Mean Sequence Length (aa)', fontsize=12, fontweight='bold')
ax2.set_title('Average Sequence Lengths', fontsize=14, fontweight='bold')
ax2.set_ylim(0, max(mean_lengths) * 1.15)
remove_spines(ax2)
for bar, length in zip(bars, mean_lengths):
    ax2.text(bar.get_x() + bar.get_width()/2., length + max(mean_lengths)*0.05,
            f'{length:.1f}', ha='center', va='bottom', fontsize=11, fontweight='bold')

# Length distributions
for stat, color, label in zip(all_stats, colors, ['Original', 'Balanced', 'Combined']):
    ax3.hist(stat['lengths'], bins=40, alpha=0.5, label=label, 
            color=color, edgecolor='black')
ax3.set_xlabel('Sequence Length (aa)', fontsize=12, fontweight='bold')
ax3.set_ylabel('Frequency', fontsize=12, fontweight='bold')
ax3.set_title('Length Distribution Comparison', fontsize=14, fontweight='bold')
ax3.legend(fontsize=11)
remove_spines(ax3)

# Hydrophobicity comparison
mean_hydro = [s['mean_hydro'] for s in all_stats]
bars = ax4.bar(datasets, mean_hydro, color=colors, alpha=0.8, edgecolor='black')
ax4.set_ylabel('Mean Hydrophobicity (%)', fontsize=12, fontweight='bold')
ax4.set_title('Average Hydrophobicity', fontsize=14, fontweight='bold')
ax4.set_ylim(0, max(mean_hydro) * 1.15)
remove_spines(ax4)
for bar, hydro in zip(bars, mean_hydro):
    ax4.text(bar.get_x() + bar.get_width()/2., hydro + max(mean_hydro)*0.05,
            f'{hydro:.1f}%', ha='center', va='bottom', fontsize=11, fontweight='bold')

plt.tight_layout()
plt.savefig('training_data_figure2_overview.png', dpi=300, bbox_inches='tight')
print("✓ Saved training_data_figure2_overview.png")
plt.close()

# Figure 3: Detailed combined dataset analysis
fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14, 10))

# Length distribution with statistics
ax1.hist(combined_stats['lengths'], bins=50, color='#4CAF50', alpha=0.7, edgecolor='black')
ax1.axvline(combined_stats['mean_length'], color='darkred', linestyle='--', linewidth=2, 
           label=f"Mean: {combined_stats['mean_length']:.1f}")
ax1.axvline(combined_stats['median_length'], color='darkblue', linestyle='--', linewidth=2,
           label=f"Median: {combined_stats['median_length']:.1f}")
ax1.set_xlabel('Sequence Length (aa)', fontsize=12, fontweight='bold')
ax1.set_ylabel('Frequency', fontsize=12, fontweight='bold')
ax1.set_title('Combined Dataset: Length Distribution', fontsize=14, fontweight='bold')
ax1.legend(fontsize=11)
remove_spines(ax1)

# Hydrophobicity distribution
ax2.hist(combined_stats['hydro_percentages'], bins=50, color=colors_orange, alpha=0.7, edgecolor='black')
ax2.axvline(combined_stats['mean_hydro'], color='darkred', linestyle='--', linewidth=2,
           label=f"Mean: {combined_stats['mean_hydro']:.1f}%")
ax2.set_xlabel('Hydrophobicity (%)', fontsize=12, fontweight='bold')
ax2.set_ylabel('Frequency', fontsize=12, fontweight='bold')
ax2.set_title('Combined Dataset: Hydrophobicity Distribution', fontsize=14, fontweight='bold')
ax2.legend(fontsize=11)
remove_spines(ax2)

# Amino acid composition
aa_order = sorted(combined_stats['aa_freq'].keys())
aa_values = [combined_stats['aa_freq'][aa] for aa in aa_order]
hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
colors_aa = [colors_orange if aa in hydrophobic else colors_grey for aa in aa_order]

bars = ax3.bar(range(len(aa_order)), aa_values, color=colors_aa, alpha=0.7, edgecolor='black')
ax3.set_xlabel('Amino Acid', fontsize=12, fontweight='bold')
ax3.set_ylabel('Frequency (%)', fontsize=12, fontweight='bold')
ax3.set_title('Combined Dataset: Amino Acid Composition', fontsize=14, fontweight='bold')
ax3.set_xticks(range(len(aa_order)))
ax3.set_xticklabels(aa_order)
remove_spines(ax3)

# Summary statistics table
ax4.axis('off')
summary_data = [
    ['Metric', 'Value'],
    ['Total Sequences', f"{combined_stats['count']:,}"],
    ['Original Dataset', '7,520 (80% soluble, 20% membrane)'],
    ['Balanced Dataset', '2,275 (60% membrane, 40% soluble)'],
    ['Mean Length', f"{combined_stats['mean_length']:.1f} aa"],
    ['Median Length', f"{combined_stats['median_length']:.1f} aa"],
    ['Length Range', f"{combined_stats['min_length']}-{combined_stats['max_length']} aa"],
    ['Std Deviation', f"{combined_stats['std_length']:.1f} aa"],
    ['Mean Hydrophobicity', f"{combined_stats['mean_hydro']:.1f}%"],
]

table = ax4.table(cellText=summary_data, cellLoc='left', loc='center',
                 colWidths=[0.6, 0.4])
table.auto_set_font_size(False)
table.set_fontsize(10)
table.scale(1, 2)

# Style header row
for i in range(2):
    table[(0, i)].set_facecolor('#4CAF50')
    table[(0, i)].set_text_props(weight='bold', color='white')

# Alternate row colors
for i in range(1, len(summary_data)):
    for j in range(2):
        if i % 2 == 0:
            table[(i, j)].set_facecolor('#F0F0F0')

ax4.set_title('Combined Training Data: Summary Statistics', fontsize=14, fontweight='bold', pad=20)

plt.tight_layout()
plt.savefig('training_data_figure3_combined_details.png', dpi=300, bbox_inches='tight')
print("✓ Saved training_data_figure3_combined_details.png")
plt.close()

# Create summary report
print("\nCreating summary report...")
with open('docs/archive/TRAINING_DATA_SUMMARY.md', 'w') as f:
    f.write("# Training Data Analysis Summary\n\n")
    f.write("**Date:** March 5, 2026\n")
    f.write("**Purpose:** Comprehensive analysis of all training datasets\n\n")
    f.write("---\n\n")
    
    for stats in all_stats:
        f.write(f"## {stats['name']}\n\n")
        f.write(f"- **Total Sequences:** {stats['count']:,}\n")
        f.write(f"- **Membrane-bound:** {stats['membrane_count']:,} ({stats['membrane_pct']:.1f}%)\n")
        f.write(f"- **Soluble:** {stats['soluble_count']:,} ({stats['soluble_pct']:.1f}%)\n")
        f.write(f"- **Mean Length:** {stats['mean_length']:.1f} aa\n")
        f.write(f"- **Median Length:** {stats['median_length']:.1f} aa\n")
        f.write(f"- **Length Range:** {stats['min_length']}-{stats['max_length']} aa\n")
        f.write(f"- **Std Deviation:** {stats['std_length']:.1f} aa\n")
        f.write(f"- **Mean Hydrophobicity:** {stats['mean_hydro']:.1f}%\n\n")
        
        # Top amino acids
        sorted_aa = sorted(stats['aa_freq'].items(), key=lambda x: x[1], reverse=True)[:10]
        f.write("**Top 10 Amino Acids:**\n")
        for i, (aa, freq) in enumerate(sorted_aa, 1):
            f.write(f"{i}. {aa}: {freq:.2f}%\n")
        f.write("\n---\n\n")
    
    f.write("## Dataset Composition\n\n")
    f.write("### Original Dataset (checkpoint-9000)\n")
    f.write("- 7,520 sequences\n")
    f.write("- 80% soluble, 20% membrane-bound\n")
    f.write("- Source: `reference_data_old/ndh2_train.txt`\n\n")
    
    f.write("### Balanced Dataset (current)\n")
    f.write("- 2,275 sequences\n")
    f.write("- 60% membrane-bound, 40% soluble\n")
    f.write("- Source: `ndh2_training_balanced.fasta`\n\n")
    
    f.write("### Combined Training Data\n")
    f.write("- **Total: 9,795 sequences**\n")
    f.write("- Combines both original and balanced datasets\n")
    f.write("- Provides comprehensive coverage of NDH-2 sequence space\n")
    f.write("- Used for training the GenSLM model (checkpoint-2500)\n\n")

print("✓ Saved docs/archive/TRAINING_DATA_SUMMARY.md")

print("\n" + "=" * 70)
print("TRAINING DATA ANALYSIS COMPLETE!")
print("=" * 70)
print()
print("Generated files:")
print("  1. training_data_figure1_classification.png")
print("  2. training_data_figure2_overview.png")
print("  3. training_data_figure3_combined_details.png")
print("  4. docs/archive/TRAINING_DATA_SUMMARY.md")
print()
print("Summary:")
print(f"  Original Dataset: {original_stats['count']:,} sequences ({original_stats['membrane_pct']:.1f}% membrane)")
print(f"  Balanced Dataset: {balanced_stats['count']:,} sequences ({balanced_stats['membrane_pct']:.1f}% membrane)")
print(f"  Combined Total: {combined_stats['count']:,} sequences ({combined_stats['membrane_pct']:.1f}% membrane)")
