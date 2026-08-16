#!/usr/bin/env python3
"""
Comprehensive analysis of 10K generated NDH-2 sequences
Includes: membrane-bound classification, codon usage, statistics, and figures
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO
from collections import Counter
import json

# Set style for better-looking plots
sns.set_style("whitegrid")
plt.rcParams['figure.figsize'] = (12, 8)
plt.rcParams['font.size'] = 10

def analyze_hydrophobicity(protein_seq):
    """Analyze hydrophobic properties of a protein sequence"""
    hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
    
    # Calculate overall hydrophobicity
    hydro_count = sum(1 for aa in protein_seq if aa in hydrophobic)
    hydro_percent = (hydro_count / len(protein_seq) * 100) if len(protein_seq) > 0 else 0
    
    # Find longest hydrophobic stretch
    max_stretch = 0
    current_stretch = 0
    for aa in protein_seq:
        if aa in hydrophobic:
            current_stretch += 1
            max_stretch = max(max_stretch, current_stretch)
        else:
            current_stretch = 0
    
    # C-terminal hydrophobicity (last 30 residues)
    if len(protein_seq) > 30:
        c_term = protein_seq[-30:]
        c_term_hydro = sum(1 for aa in c_term if aa in hydrophobic)
        c_term_percent = (c_term_hydro / 30) * 100
    else:
        c_term_percent = hydro_percent
    
    # N-terminal hydrophobicity (first 30 residues)
    if len(protein_seq) > 30:
        n_term = protein_seq[:30]
        n_term_hydro = sum(1 for aa in n_term if aa in hydrophobic)
        n_term_percent = (n_term_hydro / 30) * 100
    else:
        n_term_percent = hydro_percent
    
    return {
        'hydro_percent': hydro_percent,
        'max_stretch': max_stretch,
        'c_term_hydro': c_term_percent,
        'n_term_hydro': n_term_percent
    }

def classify_membrane_bound(hydro_analysis):
    """Classify as membrane-bound or soluble based on hydrophobic properties"""
    # Criteria: max hydrophobic stretch >= 20 OR C-terminal hydrophobicity >= 60%
    if hydro_analysis['max_stretch'] >= 20 or hydro_analysis['c_term_hydro'] >= 60:
        return 'membrane'
    else:
        return 'soluble'

def analyze_amino_acid_composition(sequences):
    """Analyze amino acid composition across all sequences"""
    aa_counts = Counter()
    total_aa = 0
    
    for seq in sequences:
        aa_counts.update(seq)
        total_aa += len(seq)
    
    aa_freq = {aa: (count / total_aa * 100) for aa, count in aa_counts.items()}
    return aa_freq, aa_counts, total_aa

def analyze_codon_usage(dna_file):
    """Analyze codon usage from DNA sequences"""
    codon_counts = Counter()
    total_codons = 0
    
    with open(dna_file, 'r') as f:
        for line in f:
            if not line.startswith('>'):
                codons = line.strip().split()
                codon_counts.update(codons)
                total_codons += len(codons)
    
    codon_freq = {codon: (count / total_codons * 100) for codon, count in codon_counts.items()}
    return codon_freq, codon_counts, total_codons

def load_real_dna_codon_usage():
    """Load codon usage from real DNA sequences if available"""
    try:
        # Try to load from the checkpoint we saved earlier
        real_dna_file = "ndh2_dna_checkpoint_3_203534.fasta"
        
        codon_counts = Counter()
        total_codons = 0
        
        for record in SeqIO.parse(real_dna_file, "fasta"):
            dna_seq = str(record.seq)
            # Analyze first 2000 codons to avoid entire genomes
            max_len = min(len(dna_seq), 6000)
            for i in range(0, max_len, 3):
                codon = dna_seq[i:i+3]
                if len(codon) == 3:
                    codon_counts[codon] += 1
                    total_codons += 1
        
        codon_freq = {codon: (count / total_codons * 100) for codon, count in codon_counts.items()}
        return codon_freq, codon_counts, total_codons
    except:
        return None, None, 0

def main():
    print("=" * 70)
    print("COMPREHENSIVE ANALYSIS OF 10K GENERATED NDH-2 SEQUENCES")
    print("=" * 70)
    
    # Load protein sequences
    print("\nLoading protein sequences...")
    protein_file = "ndh2_10k_generated_proteins.fasta"
    sequences = []
    seq_ids = []
    
    for record in SeqIO.parse(protein_file, "fasta"):
        sequences.append(str(record.seq))
        seq_ids.append(record.id)
    
    print(f"Loaded {len(sequences)} protein sequences")
    
    # Analyze each sequence
    print("\nAnalyzing sequences...")
    results = []
    
    for i, seq in enumerate(sequences):
        if (i + 1) % 1000 == 0:
            print(f"  Analyzed {i + 1}/{len(sequences)} sequences...")
        
        hydro = analyze_hydrophobicity(seq)
        classification = classify_membrane_bound(hydro)
        
        results.append({
            'seq_id': seq_ids[i],
            'length': len(seq),
            'hydro_percent': hydro['hydro_percent'],
            'max_stretch': hydro['max_stretch'],
            'c_term_hydro': hydro['c_term_hydro'],
            'n_term_hydro': hydro['n_term_hydro'],
            'classification': classification
        })
    
    df = pd.DataFrame(results)
    
    # Save detailed results
    df.to_csv("ndh2_10k_analysis_detailed.csv", index=False)
    print(f"✓ Saved detailed analysis to ndh2_10k_analysis_detailed.csv")
    
    # Classification summary
    print("\n" + "=" * 70)
    print("CLASSIFICATION SUMMARY")
    print("=" * 70)
    
    membrane_count = (df['classification'] == 'membrane').sum()
    soluble_count = (df['classification'] == 'soluble').sum()
    
    print(f"Membrane-bound: {membrane_count} ({membrane_count/len(df)*100:.1f}%)")
    print(f"Soluble: {soluble_count} ({soluble_count/len(df)*100:.1f}%)")
    
    # Length statistics
    print("\n" + "=" * 70)
    print("LENGTH STATISTICS")
    print("=" * 70)
    print(f"Mean: {df['length'].mean():.1f} aa")
    print(f"Median: {df['length'].median():.1f} aa")
    print(f"Min: {df['length'].min()} aa")
    print(f"Max: {df['length'].max()} aa")
    print(f"Std Dev: {df['length'].std():.1f} aa")
    
    # Hydrophobicity statistics
    print("\n" + "=" * 70)
    print("HYDROPHOBICITY STATISTICS")
    print("=" * 70)
    print(f"Mean overall hydrophobicity: {df['hydro_percent'].mean():.1f}%")
    print(f"Mean max hydrophobic stretch: {df['max_stretch'].mean():.1f} aa")
    print(f"Mean C-terminal hydrophobicity: {df['c_term_hydro'].mean():.1f}%")
    print(f"Mean N-terminal hydrophobicity: {df['n_term_hydro'].mean():.1f}%")
    
    # Amino acid composition
    print("\n" + "=" * 70)
    print("AMINO ACID COMPOSITION")
    print("=" * 70)
    aa_freq, aa_counts, total_aa = analyze_amino_acid_composition(sequences)
    
    sorted_aa = sorted(aa_freq.items(), key=lambda x: x[1], reverse=True)
    print("Top 10 amino acids:")
    for i, (aa, freq) in enumerate(sorted_aa[:10]):
        print(f"  {i+1:2d}. {aa}: {freq:5.2f}%")
    
    # Codon usage analysis
    print("\n" + "=" * 70)
    print("CODON USAGE ANALYSIS")
    print("=" * 70)
    
    dna_file = "ndh2_10k_generated_dna.txt"
    gen_codon_freq, gen_codon_counts, gen_total = analyze_codon_usage(dna_file)
    
    print(f"Total codons analyzed: {gen_total:,}")
    sorted_codons = sorted(gen_codon_freq.items(), key=lambda x: x[1], reverse=True)
    print("\nTop 20 codons in generated sequences:")
    for i, (codon, freq) in enumerate(sorted_codons[:20]):
        print(f"  {i+1:2d}. {codon}: {freq:5.2f}%")
    
    # Load real DNA codon usage
    real_codon_freq, real_codon_counts, real_total = load_real_dna_codon_usage()
    
    # Generate figures
    print("\n" + "=" * 70)
    print("GENERATING FIGURES")
    print("=" * 70)
    
    # Figure 1: Classification pie chart
    fig, ax = plt.subplots(1, 1, figsize=(8, 8))
    colors = ['#FF8C00', '#808080']  # Orange and grey
    ax.pie([membrane_count, soluble_count], 
           labels=['Membrane-bound', 'Soluble'],
           autopct='%1.1f%%',
           colors=colors,
           startangle=90)
    ax.set_title('Classification of 10K Generated NDH-2 Sequences', fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig('figure1_classification.png', dpi=300, bbox_inches='tight')
    print("✓ Saved figure1_classification.png")
    plt.close()
    
    # Figure 2: Length distribution
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    # Length histogram
    axes[0, 0].hist(df['length'], bins=50, color='#808080', alpha=0.7, edgecolor='black')
    axes[0, 0].set_xlabel('Sequence Length (aa)')
    axes[0, 0].set_ylabel('Frequency')
    axes[0, 0].set_title('Sequence Length Distribution')
    axes[0, 0].axvline(df['length'].mean(), color='#FF8C00', linestyle='--', label=f'Mean: {df["length"].mean():.1f}')
    axes[0, 0].legend()
    
    # Hydrophobicity distribution
    axes[0, 1].hist(df['hydro_percent'], bins=50, color='#FF8C00', alpha=0.7, edgecolor='black')
    axes[0, 1].set_xlabel('Overall Hydrophobicity (%)')
    axes[0, 1].set_ylabel('Frequency')
    axes[0, 1].set_title('Hydrophobicity Distribution')
    axes[0, 1].axvline(df['hydro_percent'].mean(), color='#505050', linestyle='--', label=f'Mean: {df["hydro_percent"].mean():.1f}%')
    axes[0, 1].legend()
    
    # Max hydrophobic stretch
    axes[1, 0].hist(df['max_stretch'], bins=50, color='#808080', alpha=0.7, edgecolor='black')
    axes[1, 0].set_xlabel('Max Hydrophobic Stretch (aa)')
    axes[1, 0].set_ylabel('Frequency')
    axes[1, 0].set_title('Maximum Hydrophobic Stretch Distribution')
    axes[1, 0].axvline(20, color='#FF8C00', linestyle='--', label='Membrane threshold (20 aa)')
    axes[1, 0].legend()
    
    # C-terminal hydrophobicity
    axes[1, 1].hist(df['c_term_hydro'], bins=50, color='#FF8C00', alpha=0.7, edgecolor='black')
    axes[1, 1].set_xlabel('C-terminal Hydrophobicity (%)')
    axes[1, 1].set_ylabel('Frequency')
    axes[1, 1].set_title('C-terminal Hydrophobicity Distribution')
    axes[1, 1].axvline(60, color='#505050', linestyle='--', label='Membrane threshold (60%)')
    axes[1, 1].legend()
    
    plt.tight_layout()
    plt.savefig('figure2_distributions.png', dpi=300, bbox_inches='tight')
    print("✓ Saved figure2_distributions.png")
    plt.close()
    
    # Figure 3: Amino acid composition
    fig, ax = plt.subplots(1, 1, figsize=(14, 6))
    aa_order = sorted(aa_freq.keys())
    aa_values = [aa_freq[aa] for aa in aa_order]
    
    bars = ax.bar(range(len(aa_order)), aa_values, color='#808080', alpha=0.7, edgecolor='black')
    ax.set_xlabel('Amino Acid')
    ax.set_ylabel('Frequency (%)')
    ax.set_title('Amino Acid Composition in Generated Sequences')
    ax.set_xticks(range(len(aa_order)))
    ax.set_xticklabels(aa_order)
    
    # Highlight hydrophobic amino acids
    hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
    for i, aa in enumerate(aa_order):
        if aa in hydrophobic:
            bars[i].set_color('#FF8C00')
    
    plt.tight_layout()
    plt.savefig('figure3_amino_acid_composition.png', dpi=300, bbox_inches='tight')
    print("✓ Saved figure3_amino_acid_composition.png")
    plt.close()
    
    # Figure 4: Codon usage comparison (if real data available)
    if real_codon_freq:
        print("\nComparing with real DNA codon usage...")
        
        # Get all unique codons
        all_codons = sorted(set(gen_codon_freq.keys()).union(set(real_codon_freq.keys())))
        
        gen_values = [gen_codon_freq.get(codon, 0) for codon in all_codons]
        real_values = [real_codon_freq.get(codon, 0) for codon in all_codons]
        
        fig, axes = plt.subplots(2, 1, figsize=(16, 10))
        
        # Top 30 codons comparison
        top_codons = sorted(gen_codon_freq.items(), key=lambda x: x[1], reverse=True)[:30]
        top_codon_names = [c[0] for c in top_codons]
        
        x = np.arange(len(top_codon_names))
        width = 0.35
        
        gen_top = [gen_codon_freq.get(c, 0) for c in top_codon_names]
        real_top = [real_codon_freq.get(c, 0) for c in top_codon_names]
        
        axes[0].bar(x - width/2, gen_top, width, label='Generated', color='#FF8C00', alpha=0.7)
        axes[0].bar(x + width/2, real_top, width, label='Real DNA', color='#808080', alpha=0.7)
        axes[0].set_xlabel('Codon')
        axes[0].set_ylabel('Frequency (%)')
        axes[0].set_title('Top 30 Codons: Generated vs Real DNA')
        axes[0].set_xticks(x)
        axes[0].set_xticklabels(top_codon_names, rotation=45, ha='right')
        axes[0].legend()
        axes[0].grid(axis='y', alpha=0.3)
        
        # Scatter plot: correlation
        axes[1].scatter(gen_values, real_values, alpha=0.5, s=50, color='#808080')
        axes[1].plot([0, max(max(gen_values), max(real_values))], 
                    [0, max(max(gen_values), max(real_values))], 
                    '--', color='#FF8C00', label='Perfect correlation')
        axes[1].set_xlabel('Generated Codon Frequency (%)')
        axes[1].set_ylabel('Real DNA Codon Frequency (%)')
        axes[1].set_title('Codon Usage Correlation: Generated vs Real DNA')
        axes[1].legend()
        axes[1].grid(alpha=0.3)
        
        # Calculate correlation
        from scipy.stats import pearsonr
        corr, p_value = pearsonr(gen_values, real_values)
        axes[1].text(0.05, 0.95, f'Pearson r = {corr:.3f}\np-value = {p_value:.2e}',
                    transform=axes[1].transAxes, verticalalignment='top',
                    bbox=dict(boxstyle='round', facecolor='#FFE4B5', alpha=0.5))
        
        plt.tight_layout()
        plt.savefig('figure4_codon_usage_comparison.png', dpi=300, bbox_inches='tight')
        print("✓ Saved figure4_codon_usage_comparison.png")
        plt.close()
        
        print(f"\nCodon usage correlation: r = {corr:.3f}, p = {p_value:.2e}")
    
    # Figure 5: Membrane vs Soluble comparison
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    membrane_df = df[df['classification'] == 'membrane']
    soluble_df = df[df['classification'] == 'soluble']
    
    # Length comparison
    axes[0, 0].hist([membrane_df['length'], soluble_df['length']], 
                    bins=30, label=['Membrane', 'Soluble'], 
                    color=['#FF8C00', '#808080'], alpha=0.6)
    axes[0, 0].set_xlabel('Sequence Length (aa)')
    axes[0, 0].set_ylabel('Frequency')
    axes[0, 0].set_title('Length Distribution by Classification')
    axes[0, 0].legend()
    
    # Hydrophobicity comparison
    axes[0, 1].hist([membrane_df['hydro_percent'], soluble_df['hydro_percent']], 
                    bins=30, label=['Membrane', 'Soluble'], 
                    color=['#FF8C00', '#808080'], alpha=0.6)
    axes[0, 1].set_xlabel('Overall Hydrophobicity (%)')
    axes[0, 1].set_ylabel('Frequency')
    axes[0, 1].set_title('Hydrophobicity by Classification')
    axes[0, 1].legend()
    
    # Max stretch comparison
    axes[1, 0].hist([membrane_df['max_stretch'], soluble_df['max_stretch']], 
                    bins=30, label=['Membrane', 'Soluble'], 
                    color=['#FF8C00', '#808080'], alpha=0.6)
    axes[1, 0].set_xlabel('Max Hydrophobic Stretch (aa)')
    axes[1, 0].set_ylabel('Frequency')
    axes[1, 0].set_title('Max Hydrophobic Stretch by Classification')
    axes[1, 0].legend()
    
    # Box plot comparison
    data_to_plot = [membrane_df['c_term_hydro'], soluble_df['c_term_hydro']]
    bp = axes[1, 1].boxplot(data_to_plot, labels=['Membrane', 'Soluble'], patch_artist=True)
    bp['boxes'][0].set_facecolor('#FF8C00')
    bp['boxes'][1].set_facecolor('#808080')
    axes[1, 1].set_ylabel('C-terminal Hydrophobicity (%)')
    axes[1, 1].set_title('C-terminal Hydrophobicity by Classification')
    axes[1, 1].grid(axis='y', alpha=0.3)
    
    plt.tight_layout()
    plt.savefig('figure5_membrane_vs_soluble.png', dpi=300, bbox_inches='tight')
    print("✓ Saved figure5_membrane_vs_soluble.png")
    plt.close()
    
    # Save summary report
    print("\n" + "=" * 70)
    print("SAVING SUMMARY REPORT")
    print("=" * 70)
    
    with open("ndh2_10k_analysis_summary.txt", "w") as f:
        f.write("=" * 70 + "\n")
        f.write("COMPREHENSIVE ANALYSIS OF 10K GENERATED NDH-2 SEQUENCES\n")
        f.write("=" * 70 + "\n\n")
        
        f.write("CLASSIFICATION SUMMARY\n")
        f.write("-" * 70 + "\n")
        f.write(f"Total sequences: {len(df)}\n")
        f.write(f"Membrane-bound: {membrane_count} ({membrane_count/len(df)*100:.1f}%)\n")
        f.write(f"Soluble: {soluble_count} ({soluble_count/len(df)*100:.1f}%)\n\n")
        
        f.write("LENGTH STATISTICS\n")
        f.write("-" * 70 + "\n")
        f.write(f"Mean: {df['length'].mean():.1f} aa\n")
        f.write(f"Median: {df['length'].median():.1f} aa\n")
        f.write(f"Min: {df['length'].min()} aa\n")
        f.write(f"Max: {df['length'].max()} aa\n")
        f.write(f"Std Dev: {df['length'].std():.1f} aa\n\n")
        
        f.write("HYDROPHOBICITY STATISTICS\n")
        f.write("-" * 70 + "\n")
        f.write(f"Mean overall hydrophobicity: {df['hydro_percent'].mean():.1f}%\n")
        f.write(f"Mean max hydrophobic stretch: {df['max_stretch'].mean():.1f} aa\n")
        f.write(f"Mean C-terminal hydrophobicity: {df['c_term_hydro'].mean():.1f}%\n")
        f.write(f"Mean N-terminal hydrophobicity: {df['n_term_hydro'].mean():.1f}%\n\n")
        
        f.write("MEMBRANE-BOUND SEQUENCES\n")
        f.write("-" * 70 + "\n")
        f.write(f"Count: {len(membrane_df)}\n")
        f.write(f"Mean length: {membrane_df['length'].mean():.1f} aa\n")
        f.write(f"Mean hydrophobicity: {membrane_df['hydro_percent'].mean():.1f}%\n")
        f.write(f"Mean max stretch: {membrane_df['max_stretch'].mean():.1f} aa\n\n")
        
        f.write("SOLUBLE SEQUENCES\n")
        f.write("-" * 70 + "\n")
        f.write(f"Count: {len(soluble_df)}\n")
        f.write(f"Mean length: {soluble_df['length'].mean():.1f} aa\n")
        f.write(f"Mean hydrophobicity: {soluble_df['hydro_percent'].mean():.1f}%\n")
        f.write(f"Mean max stretch: {soluble_df['max_stretch'].mean():.1f} aa\n\n")
        
        f.write("TOP 20 CODONS IN GENERATED SEQUENCES\n")
        f.write("-" * 70 + "\n")
        for i, (codon, freq) in enumerate(sorted_codons[:20]):
            f.write(f"{i+1:2d}. {codon}: {freq:5.2f}%\n")
        
        if real_codon_freq:
            f.write("\nCODON USAGE CORRELATION WITH REAL DNA\n")
            f.write("-" * 70 + "\n")
            f.write(f"Pearson correlation: r = {corr:.3f}\n")
            f.write(f"P-value: {p_value:.2e}\n")
    
    print("✓ Saved ndh2_10k_analysis_summary.txt")
    
    # Save separate FASTA files for membrane and soluble
    print("\nSaving classified sequences...")
    
    membrane_records = []
    soluble_records = []
    
    for record in SeqIO.parse(protein_file, "fasta"):
        seq_id = record.id
        classification = df[df['seq_id'] == seq_id]['classification'].values[0]
        
        if classification == 'membrane':
            membrane_records.append(record)
        else:
            soluble_records.append(record)
    
    SeqIO.write(membrane_records, "ndh2_10k_membrane_only.fasta", "fasta")
    SeqIO.write(soluble_records, "ndh2_10k_soluble_only.fasta", "fasta")
    
    print(f"✓ Saved {len(membrane_records)} membrane sequences to ndh2_10k_membrane_only.fasta")
    print(f"✓ Saved {len(soluble_records)} soluble sequences to ndh2_10k_soluble_only.fasta")
    
    print("\n" + "=" * 70)
    print("ANALYSIS COMPLETE!")
    print("=" * 70)
    print("\nGenerated files:")
    print("  - ndh2_10k_analysis_detailed.csv (detailed results)")
    print("  - ndh2_10k_analysis_summary.txt (summary report)")
    print("  - figure1_classification.png")
    print("  - figure2_distributions.png")
    print("  - figure3_amino_acid_composition.png")
    if real_codon_freq:
        print("  - figure4_codon_usage_comparison.png")
    print("  - figure5_membrane_vs_soluble.png")
    print("  - ndh2_10k_membrane_only.fasta")
    print("  - ndh2_10k_soluble_only.fasta")

if __name__ == "__main__":
    main()
