#!/usr/bin/env python3
"""
Comprehensive analysis of Tier 6 final candidates
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO
from pathlib import Path
import json

# Set style
sns.set_style("darkgrid")
sns.set_palette("husl")

def remove_spines(ax):
    """Remove top and right spines from plot"""
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

def analyze_sequences(fasta_file):
    """Analyze sequence characteristics"""
    sequences = {}
    for record in SeqIO.parse(fasta_file, "fasta"):
        seq_id = record.id
        seq = str(record.seq)
        
        # Calculate properties
        length = len(seq)
        
        # Amino acid composition
        hydrophobic = set('AILMFWYV')
        charged = set('DEKR')
        polar = set('STNQ')
        
        hydrophobic_count = sum(1 for aa in seq if aa in hydrophobic)
        charged_count = sum(1 for aa in seq if aa in charged)
        polar_count = sum(1 for aa in seq if aa in polar)
        
        hydrophobic_pct = (hydrophobic_count / length) * 100
        charged_pct = (charged_count / length) * 100
        polar_pct = (polar_count / length) * 100
        
        # Find longest hydrophobic stretch
        max_hydro_stretch = 0
        current_stretch = 0
        for aa in seq:
            if aa in hydrophobic:
                current_stretch += 1
                max_hydro_stretch = max(max_hydro_stretch, current_stretch)
            else:
                current_stretch = 0
        
        sequences[seq_id] = {
            'length': length,
            'hydrophobic_pct': hydrophobic_pct,
            'charged_pct': charged_pct,
            'polar_pct': polar_pct,
            'max_hydro_stretch': max_hydro_stretch,
            'sequence': seq
        }
    
    return sequences

def load_plddt_scores():
    """Load pLDDT scores from Tier 3"""
    plddt_file = "pipeline_results/tier3_plddt_scores.csv"
    if Path(plddt_file).exists():
        df = pd.read_csv(plddt_file)
        return dict(zip(df['sequence_id'], df['plddt']))
    return {}

def main():
    print("=" * 70)
    print("TIER 6 CANDIDATE ANALYSIS")
    print("=" * 70)
    
    # Load docking scores
    docking_file = "pipeline_results/tier6_docking_scores.csv"
    df_docking = pd.read_csv(docking_file)
    
    print(f"\nTotal candidates: {len(df_docking)}")
    print(f"\nDocking Score Summary:")
    print(df_docking[['nadh_energy', 'dhna_energy']].describe())
    
    # Load sequence data
    fasta_file = "pipeline_results/tier6_docking.fasta"
    sequences = analyze_sequences(fasta_file)
    
    # Load pLDDT scores
    plddt_scores = load_plddt_scores()
    
    # Combine all data
    analysis_data = []
    for _, row in df_docking.iterrows():
        seq_id = row['sequence_id']
        seq_data = sequences.get(seq_id, {})
        
        analysis_data.append({
            'sequence_id': seq_id,
            'nadh_energy': row['nadh_energy'],
            'dhna_energy': row['dhna_energy'],
            'combined_energy': row['nadh_energy'] + row['dhna_energy'],
            'length': seq_data.get('length', 0),
            'hydrophobic_pct': seq_data.get('hydrophobic_pct', 0),
            'charged_pct': seq_data.get('charged_pct', 0),
            'polar_pct': seq_data.get('polar_pct', 0),
            'max_hydro_stretch': seq_data.get('max_hydro_stretch', 0),
            'plddt': plddt_scores.get(seq_id, 0)
        })
    
    df_analysis = pd.DataFrame(analysis_data)
    
    # Rank candidates
    # Lower (more negative) energy is better
    df_analysis['nadh_rank'] = df_analysis['nadh_energy'].rank()
    df_analysis['dhna_rank'] = df_analysis['dhna_energy'].rank()
    df_analysis['combined_rank'] = df_analysis['combined_energy'].rank()
    df_analysis['plddt_rank'] = df_analysis['plddt'].rank(ascending=False)
    
    # Overall score (lower is better)
    df_analysis['overall_score'] = (
        df_analysis['nadh_rank'] + 
        df_analysis['dhna_rank'] + 
        df_analysis['plddt_rank']
    ) / 3
    
    df_analysis = df_analysis.sort_values('overall_score')
    
    # Save detailed analysis
    output_file = "pipeline_results/tier6_candidate_analysis.csv"
    df_analysis.to_csv(output_file, index=False)
    print(f"\n✓ Saved detailed analysis to: {output_file}")
    
    # Create visualizations
    fig = plt.figure(figsize=(16, 12))
    
    # 1. Binding energy scatter plot
    ax1 = plt.subplot(2, 3, 1)
    scatter = ax1.scatter(df_analysis['nadh_energy'], df_analysis['dhna_energy'], 
                         c=df_analysis['plddt'], cmap='viridis', s=100, alpha=0.7)
    ax1.axhline(y=-7.0, color='red', linestyle='--', alpha=0.5, label='DHNA threshold')
    ax1.axvline(x=-7.0, color='blue', linestyle='--', alpha=0.5, label='NADH threshold')
    ax1.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=11)
    ax1.set_ylabel('DHNA Binding Energy (kcal/mol)', fontsize=11)
    ax1.set_title('Binding Energy Profile', fontsize=12, fontweight='bold')
    ax1.legend()
    cbar = plt.colorbar(scatter, ax=ax1)
    cbar.set_label('pLDDT Score', fontsize=10)
    remove_spines(ax1)
    
    # 2. NADH binding distribution
    ax2 = plt.subplot(2, 3, 2)
    ax2.hist(df_analysis['nadh_energy'], bins=15, color='steelblue', alpha=0.7, edgecolor='black')
    ax2.axvline(x=-7.0, color='red', linestyle='--', linewidth=2, label='Threshold')
    ax2.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=11)
    ax2.set_ylabel('Count', fontsize=11)
    ax2.set_title('NADH Binding Distribution', fontsize=12, fontweight='bold')
    ax2.legend()
    remove_spines(ax2)
    
    # 3. DHNA binding distribution
    ax3 = plt.subplot(2, 3, 3)
    ax3.hist(df_analysis['dhna_energy'], bins=15, color='coral', alpha=0.7, edgecolor='black')
    ax3.axvline(x=-7.0, color='red', linestyle='--', linewidth=2, label='Threshold')
    ax3.set_xlabel('DHNA Binding Energy (kcal/mol)', fontsize=11)
    ax3.set_ylabel('Count', fontsize=11)
    ax3.set_title('DHNA Binding Distribution', fontsize=12, fontweight='bold')
    ax3.legend()
    remove_spines(ax3)
    
    # 4. Top 10 candidates
    ax4 = plt.subplot(2, 3, 4)
    top10 = df_analysis.head(10)
    x_pos = np.arange(len(top10))
    ax4.barh(x_pos, top10['nadh_energy'], alpha=0.7, label='NADH', color='steelblue')
    ax4.barh(x_pos, top10['dhna_energy'], alpha=0.7, label='DHNA', color='coral', left=top10['nadh_energy'])
    ax4.set_yticks(x_pos)
    ax4.set_yticklabels([sid.replace('ndh2_10k_generated_', '') for sid in top10['sequence_id']], fontsize=8)
    ax4.set_xlabel('Binding Energy (kcal/mol)', fontsize=11)
    ax4.set_title('Top 10 Candidates (Combined Energy)', fontsize=12, fontweight='bold')
    ax4.legend()
    ax4.invert_yaxis()
    remove_spines(ax4)
    
    # 5. Sequence properties
    ax5 = plt.subplot(2, 3, 5)
    ax5.scatter(df_analysis['hydrophobic_pct'], df_analysis['plddt'], 
               c=df_analysis['combined_energy'], cmap='coolwarm', s=100, alpha=0.7)
    ax5.set_xlabel('Hydrophobic Content (%)', fontsize=11)
    ax5.set_ylabel('pLDDT Score', fontsize=11)
    ax5.set_title('Sequence Properties vs Quality', fontsize=12, fontweight='bold')
    remove_spines(ax5)
    
    # 6. Length distribution
    ax6 = plt.subplot(2, 3, 6)
    ax6.hist(df_analysis['length'], bins=15, color='mediumpurple', alpha=0.7, edgecolor='black')
    ax6.set_xlabel('Sequence Length (aa)', fontsize=11)
    ax6.set_ylabel('Count', fontsize=11)
    ax6.set_title('Sequence Length Distribution', fontsize=12, fontweight='bold')
    remove_spines(ax6)
    
    plt.tight_layout()
    fig_file = "pipeline_results/tier6_candidate_analysis.png"
    plt.savefig(fig_file, dpi=300, bbox_inches='tight')
    print(f"✓ Saved visualization to: {fig_file}")
    
    # Print top candidates
    print("\n" + "=" * 70)
    print("TOP 10 CANDIDATES (Ranked by Overall Score)")
    print("=" * 70)
    print(f"{'Rank':<6}{'Sequence ID':<30}{'NADH':<8}{'DHNA':<8}{'pLDDT':<8}{'Length':<8}")
    print("-" * 70)
    
    for i, row in df_analysis.head(10).iterrows():
        seq_id_short = row['sequence_id'].replace('ndh2_10k_generated_', '')
        print(f"{int(row['overall_score']):<6}{seq_id_short:<30}{row['nadh_energy']:<8.2f}{row['dhna_energy']:<8.2f}{row['plddt']:<8.1f}{row['length']:<8}")
    
    # Summary statistics
    print("\n" + "=" * 70)
    print("SUMMARY STATISTICS")
    print("=" * 70)
    
    print(f"\nBinding Energy Ranges:")
    print(f"  NADH: {df_analysis['nadh_energy'].min():.2f} to {df_analysis['nadh_energy'].max():.2f} kcal/mol")
    print(f"  DHNA: {df_analysis['dhna_energy'].min():.2f} to {df_analysis['dhna_energy'].max():.2f} kcal/mol")
    
    print(f"\nStructural Quality:")
    print(f"  pLDDT range: {df_analysis['plddt'].min():.1f} to {df_analysis['plddt'].max():.1f}")
    print(f"  Mean pLDDT: {df_analysis['plddt'].mean():.1f}")
    
    print(f"\nSequence Properties:")
    print(f"  Length range: {df_analysis['length'].min()} to {df_analysis['length'].max()} aa")
    print(f"  Mean length: {df_analysis['length'].mean():.1f} aa")
    print(f"  Hydrophobic content: {df_analysis['hydrophobic_pct'].mean():.1f}% (±{df_analysis['hydrophobic_pct'].std():.1f}%)")
    
    # Categorize candidates
    excellent = df_analysis[(df_analysis['nadh_energy'] < -9.0) & (df_analysis['dhna_energy'] < -7.0)]
    good = df_analysis[(df_analysis['nadh_energy'] >= -9.0) & (df_analysis['nadh_energy'] < -8.0)]
    
    print(f"\nCandidate Categories:")
    print(f"  Excellent (NADH < -9.0): {len(excellent)} sequences")
    print(f"  Good (NADH -8.0 to -9.0): {len(good)} sequences")
    
    # Create summary report
    report = {
        'total_candidates': len(df_analysis),
        'nadh_energy_range': [float(df_analysis['nadh_energy'].min()), float(df_analysis['nadh_energy'].max())],
        'dhna_energy_range': [float(df_analysis['dhna_energy'].min()), float(df_analysis['dhna_energy'].max())],
        'mean_plddt': float(df_analysis['plddt'].mean()),
        'length_range': [int(df_analysis['length'].min()), int(df_analysis['length'].max())],
        'top_10_ids': df_analysis.head(10)['sequence_id'].tolist(),
        'excellent_count': len(excellent),
        'good_count': len(good)
    }
    
    report_file = "pipeline_results/tier6_summary_report.json"
    with open(report_file, 'w') as f:
        json.dump(report, f, indent=2)
    print(f"\n✓ Saved summary report to: {report_file}")
    
    print("\n" + "=" * 70)
    print("ANALYSIS COMPLETE")
    print("=" * 70)

if __name__ == "__main__":
    main()
