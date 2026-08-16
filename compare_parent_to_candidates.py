#!/usr/bin/env python3
"""
Compare parent enzyme binding energies to Tier 6 candidates
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# Set style
sns.set_style("darkgrid")
sns.set_palette("husl")

def main():
    print("=" * 70)
    print("PARENT ENZYME vs TIER 6 CANDIDATES COMPARISON")
    print("=" * 70)
    
    # Load parent enzyme data
    with open("pipeline_results/parent_analysis/nadh_energy.txt") as f:
        parent_nadh = float(f.read().strip())
    
    with open("pipeline_results/parent_analysis/dhna_energy.txt") as f:
        parent_dhna = float(f.read().strip())
    
    print(f"\nParent Enzyme (Lactobacillus plantarum NDH-2):")
    print(f"  NADH binding: {parent_nadh:.2f} kcal/mol")
    print(f"  DHNA binding: {parent_dhna:.2f} kcal/mol")
    print(f"  Combined:     {parent_nadh + parent_dhna:.2f} kcal/mol")
    print(f"  pLDDT:        84.78")
    
    # Load Tier 6 candidates
    df = pd.read_csv("pipeline_results/tier6_docking_scores.csv")
    
    print(f"\nTier 6 Candidates: {len(df)} sequences")
    print(f"  NADH range: {df['nadh_energy'].min():.2f} to {df['nadh_energy'].max():.2f} kcal/mol")
    print(f"  DHNA range: {df['dhna_energy'].min():.2f} to {df['dhna_energy'].max():.2f} kcal/mol")
    
    # Compare parent to candidates
    print(f"\n{'='*70}")
    print("COMPARISON ANALYSIS")
    print(f"{'='*70}")
    
    # NADH comparison
    better_nadh = df[df['nadh_energy'] < parent_nadh]
    equal_nadh = df[df['nadh_energy'] == parent_nadh]
    worse_nadh = df[df['nadh_energy'] > parent_nadh]
    
    print(f"\nNADH Binding (parent: {parent_nadh:.2f} kcal/mol):")
    print(f"  Better than parent:  {len(better_nadh)} sequences ({len(better_nadh)/len(df)*100:.1f}%)")
    print(f"  Equal to parent:     {len(equal_nadh)} sequences")
    print(f"  Worse than parent:   {len(worse_nadh)} sequences ({len(worse_nadh)/len(df)*100:.1f}%)")
    
    if len(better_nadh) > 0:
        best_nadh = better_nadh.nsmallest(3, 'nadh_energy')
        print(f"\n  Top 3 NADH binders (better than parent):")
        for i, (_, row) in enumerate(best_nadh.iterrows(), 1):
            improvement = parent_nadh - row['nadh_energy']
            print(f"    {i}. {row['sequence_id']}: {row['nadh_energy']:.2f} kcal/mol (Δ{improvement:+.2f})")
    
    # DHNA comparison
    better_dhna = df[df['dhna_energy'] < parent_dhna]
    equal_dhna = df[df['dhna_energy'] == parent_dhna]
    worse_dhna = df[df['dhna_energy'] > parent_dhna]
    
    print(f"\nDHNA Binding (parent: {parent_dhna:.2f} kcal/mol):")
    print(f"  Better than parent:  {len(better_dhna)} sequences ({len(better_dhna)/len(df)*100:.1f}%)")
    print(f"  Equal to parent:     {len(equal_dhna)} sequences")
    print(f"  Worse than parent:   {len(worse_dhna)} sequences ({len(worse_dhna)/len(df)*100:.1f}%)")
    
    if len(better_dhna) > 0:
        best_dhna = better_dhna.nsmallest(3, 'dhna_energy')
        print(f"\n  Top 3 DHNA binders (better than parent):")
        for i, (_, row) in enumerate(best_dhna.iterrows(), 1):
            improvement = parent_dhna - row['dhna_energy']
            print(f"    {i}. {row['sequence_id']}: {row['dhna_energy']:.2f} kcal/mol (Δ{improvement:+.2f})")
    
    # Combined binding
    df['combined_energy'] = df['nadh_energy'] + df['dhna_energy']
    parent_combined = parent_nadh + parent_dhna
    
    better_combined = df[df['combined_energy'] < parent_combined]
    
    print(f"\nCombined Binding (parent: {parent_combined:.2f} kcal/mol):")
    print(f"  Better than parent:  {len(better_combined)} sequences ({len(better_combined)/len(df)*100:.1f}%)")
    
    if len(better_combined) > 0:
        best_combined = better_combined.nsmallest(5, 'combined_energy')
        print(f"\n  Top 5 dual binders (better than parent):")
        for i, (_, row) in enumerate(best_combined.iterrows(), 1):
            improvement = parent_combined - row['combined_energy']
            print(f"    {i}. {row['sequence_id']}:")
            print(f"       NADH: {row['nadh_energy']:.2f}, DHNA: {row['dhna_energy']:.2f}, Combined: {row['combined_energy']:.2f} (Δ{improvement:+.2f})")
    
    # Statistical summary
    print(f"\n{'='*70}")
    print("STATISTICAL SUMMARY")
    print(f"{'='*70}")
    
    print(f"\nNADH Binding:")
    print(f"  Parent:     {parent_nadh:.2f} kcal/mol")
    print(f"  Candidates: {df['nadh_energy'].mean():.2f} ± {df['nadh_energy'].std():.2f} kcal/mol")
    print(f"  Best:       {df['nadh_energy'].min():.2f} kcal/mol")
    print(f"  Percentile: {(df['nadh_energy'] > parent_nadh).sum() / len(df) * 100:.1f}th percentile")
    
    print(f"\nDHNA Binding:")
    print(f"  Parent:     {parent_dhna:.2f} kcal/mol")
    print(f"  Candidates: {df['dhna_energy'].mean():.2f} ± {df['dhna_energy'].std():.2f} kcal/mol")
    print(f"  Best:       {df['dhna_energy'].min():.2f} kcal/mol")
    print(f"  Percentile: {(df['dhna_energy'] > parent_dhna).sum() / len(df) * 100:.1f}th percentile")
    
    # Create visualization
    fig = plt.figure(figsize=(16, 10))
    
    # 1. NADH comparison
    ax1 = plt.subplot(2, 3, 1)
    ax1.hist(df['nadh_energy'], bins=15, alpha=0.7, color='steelblue', edgecolor='black', label='Candidates')
    ax1.axvline(parent_nadh, color='red', linestyle='--', linewidth=3, label=f'Parent ({parent_nadh:.2f})')
    ax1.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax1.set_ylabel('Count', fontsize=11, fontweight='bold')
    ax1.set_title('NADH Binding: Parent vs Candidates', fontsize=12, fontweight='bold')
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    
    # 2. DHNA comparison
    ax2 = plt.subplot(2, 3, 2)
    ax2.hist(df['dhna_energy'], bins=15, alpha=0.7, color='coral', edgecolor='black', label='Candidates')
    ax2.axvline(parent_dhna, color='red', linestyle='--', linewidth=3, label=f'Parent ({parent_dhna:.2f})')
    ax2.set_xlabel('DHNA Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax2.set_ylabel('Count', fontsize=11, fontweight='bold')
    ax2.set_title('DHNA Binding: Parent vs Candidates', fontsize=12, fontweight='bold')
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    
    # 3. Scatter plot with parent
    ax3 = plt.subplot(2, 3, 3)
    ax3.scatter(df['nadh_energy'], df['dhna_energy'], s=100, alpha=0.6, color='steelblue', label='Candidates')
    ax3.scatter([parent_nadh], [parent_dhna], s=300, color='red', marker='*', 
                edgecolor='black', linewidth=2, label='Parent', zorder=10)
    ax3.axhline(parent_dhna, color='red', linestyle=':', alpha=0.3)
    ax3.axvline(parent_nadh, color='red', linestyle=':', alpha=0.3)
    ax3.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax3.set_ylabel('DHNA Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax3.set_title('Binding Energy Map', fontsize=12, fontweight='bold')
    ax3.legend()
    ax3.grid(True, alpha=0.3)
    
    # 4. Box plot comparison
    ax4 = plt.subplot(2, 3, 4)
    box_data = [df['nadh_energy'], [parent_nadh]]
    bp = ax4.boxplot(box_data, labels=['Candidates\n(n=31)', 'Parent'], patch_artist=True,
                     boxprops=dict(facecolor='lightblue', alpha=0.7),
                     medianprops=dict(color='red', linewidth=2))
    bp['boxes'][1].set_facecolor('lightcoral')
    ax4.set_ylabel('NADH Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax4.set_title('NADH Binding Distribution', fontsize=12, fontweight='bold')
    ax4.grid(True, alpha=0.3, axis='y')
    
    # 5. Box plot comparison DHNA
    ax5 = plt.subplot(2, 3, 5)
    box_data = [df['dhna_energy'], [parent_dhna]]
    bp = ax5.boxplot(box_data, labels=['Candidates\n(n=31)', 'Parent'], patch_artist=True,
                     boxprops=dict(facecolor='lightblue', alpha=0.7),
                     medianprops=dict(color='red', linewidth=2))
    bp['boxes'][1].set_facecolor('lightcoral')
    ax5.set_ylabel('DHNA Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax5.set_title('DHNA Binding Distribution', fontsize=12, fontweight='bold')
    ax5.grid(True, alpha=0.3, axis='y')
    
    # 6. Combined energy comparison
    ax6 = plt.subplot(2, 3, 6)
    ax6.hist(df['combined_energy'], bins=15, alpha=0.7, color='mediumpurple', edgecolor='black', label='Candidates')
    ax6.axvline(parent_combined, color='red', linestyle='--', linewidth=3, label=f'Parent ({parent_combined:.2f})')
    ax6.set_xlabel('Combined Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax6.set_ylabel('Count', fontsize=11, fontweight='bold')
    ax6.set_title('Combined Binding: Parent vs Candidates', fontsize=12, fontweight='bold')
    ax6.legend()
    ax6.grid(True, alpha=0.3)
    
    plt.tight_layout()
    fig_file = "pipeline_results/parent_vs_candidates_comparison.png"
    plt.savefig(fig_file, dpi=300, bbox_inches='tight')
    print(f"\n✓ Saved visualization to: {fig_file}")
    
    # Save comparison data
    comparison_data = {
        'parent_nadh': parent_nadh,
        'parent_dhna': parent_dhna,
        'parent_combined': parent_combined,
        'parent_plddt': 84.78,
        'candidates_nadh_mean': float(df['nadh_energy'].mean()),
        'candidates_dhna_mean': float(df['dhna_energy'].mean()),
        'candidates_better_nadh': len(better_nadh),
        'candidates_better_dhna': len(better_dhna),
        'candidates_better_combined': len(better_combined),
        'best_nadh_candidate': df.loc[df['nadh_energy'].idxmin(), 'sequence_id'],
        'best_nadh_energy': float(df['nadh_energy'].min()),
        'best_dhna_candidate': df.loc[df['dhna_energy'].idxmin(), 'sequence_id'],
        'best_dhna_energy': float(df['dhna_energy'].min())
    }
    
    import json
    with open("pipeline_results/parent_comparison_summary.json", 'w') as f:
        json.dump(comparison_data, f, indent=2)
    
    print(f"✓ Saved comparison summary to: pipeline_results/parent_comparison_summary.json")
    
    print(f"\n{'='*70}")
    print("ANALYSIS COMPLETE")
    print(f"{'='*70}")

if __name__ == "__main__":
    main()
