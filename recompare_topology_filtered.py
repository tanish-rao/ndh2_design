#!/usr/bin/env python3
"""
Compare topology-filtered homologs vs AI-generated sequences
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO

sns.set_style("darkgrid")
sns.set_palette("husl")

def main():
    print("=" * 70)
    print("TOPOLOGY-FILTERED HOMOLOGS vs GENERATED SEQUENCES COMPARISON")
    print("=" * 70)
    
    # Load topology-filtered homolog IDs
    print("\nLoading topology-filtered homologs...")
    topology_passed = {r.id for r in SeqIO.parse("pipeline_results/homologs_topology_passed.fasta", "fasta")}
    print(f"  Topology-filtered homologs: {len(topology_passed)}")
    
    # Load all homolog results
    print("\nLoading homolog results...")
    homolog_docking = pd.read_csv("pipeline_results/homolog_docking_scores.csv")
    homolog_plddt = pd.read_csv("pipeline_results/homolog_plddt_scores.csv")
    
    # Filter to topology-passed only
    homolog_docking = homolog_docking[homolog_docking['sequence_id'].isin(topology_passed)]
    homolog_plddt = homolog_plddt[homolog_plddt['sequence_id'].isin(topology_passed)]
    
    # Merge homolog data
    homologs = homolog_docking.merge(homolog_plddt, on='sequence_id')
    homologs['source'] = 'Natural Homolog (Topology-Filtered)'
    homologs['combined_energy'] = homologs['nadh_energy'] + homologs['dhna_energy']
    
    print(f"  After topology filter: {len(homologs)} sequences")
    
    # Load generated sequence results
    print("\nLoading generated sequence results...")
    generated_docking = pd.read_csv("pipeline_results/tier6_docking_scores.csv")
    generated_plddt = pd.read_csv("pipeline_results/tier3_plddt_scores.csv")
    
    # Merge generated data
    generated = generated_docking.merge(generated_plddt, on='sequence_id')
    generated['source'] = 'Generated (AI)'
    generated['combined_energy'] = generated['nadh_energy'] + generated['dhna_energy']
    
    print(f"  AI-generated sequences: {len(generated)}")
    
    # Load parent enzyme
    print("\nLoading parent enzyme results...")
    with open("pipeline_results/parent_analysis/nadh_energy.txt") as f:
        parent_nadh = float(f.read().strip())
    with open("pipeline_results/parent_analysis/dhna_energy.txt") as f:
        parent_dhna = float(f.read().strip())
    
    parent = pd.DataFrame([{
        'sequence_id': 'parent_ndh2_lactobacillus',
        'nadh_energy': parent_nadh,
        'dhna_energy': parent_dhna,
        'plddt': 84.78,
        'source': 'Parent (Wild-Type)',
        'combined_energy': parent_nadh + parent_dhna
    }])
    
    # Combine all data
    all_data = pd.concat([homologs, generated, parent], ignore_index=True)
    
    print(f"\n{'=' * 70}")
    print("STATISTICAL COMPARISON (TOPOLOGY-FILTERED)")
    print(f"{'=' * 70}")
    
    # Compare by source
    for source in ['Natural Homolog (Topology-Filtered)', 'Generated (AI)', 'Parent (Wild-Type)']:
        data = all_data[all_data['source'] == source]
        if len(data) == 0:
            continue
        
        print(f"\n{source} (n={len(data)}):")
        print(f"  NADH binding:  {data['nadh_energy'].mean():.2f} ± {data['nadh_energy'].std():.2f} kcal/mol")
        print(f"    Range: {data['nadh_energy'].min():.2f} to {data['nadh_energy'].max():.2f}")
        print(f"  DHNA binding:  {data['dhna_energy'].mean():.2f} ± {data['dhna_energy'].std():.2f} kcal/mol")
        print(f"    Range: {data['dhna_energy'].min():.2f} to {data['dhna_energy'].max():.2f}")
        print(f"  Combined:      {data['combined_energy'].mean():.2f} ± {data['combined_energy'].std():.2f} kcal/mol")
        print(f"  pLDDT:         {data['plddt'].mean():.2f} ± {data['plddt'].std():.2f}")
    
    # Find best sequences from each category
    print(f"\n{'=' * 70}")
    print("TOP 5 SEQUENCES FROM EACH CATEGORY (TOPOLOGY-FILTERED)")
    print(f"{'=' * 70}")
    
    for source in ['Natural Homolog (Topology-Filtered)', 'Generated (AI)']:
        data = all_data[all_data['source'] == source].copy()
        if len(data) == 0:
            continue
        
        # Rank by combined binding energy
        data = data.sort_values('combined_energy')
        
        print(f"\n{source}:")
        for i, (_, row) in enumerate(data.head(5).iterrows(), 1):
            print(f"  {i}. {row['sequence_id']}")
            print(f"     NADH: {row['nadh_energy']:.2f}, DHNA: {row['dhna_energy']:.2f}, Combined: {row['combined_energy']:.2f}")
            print(f"     pLDDT: {row['plddt']:.2f}")
    
    # Find sequences better than parent
    print(f"\n{'=' * 70}")
    print("SEQUENCES BETTER THAN PARENT (TOPOLOGY-FILTERED)")
    print(f"{'=' * 70}")
    
    better_nadh = all_data[all_data['nadh_energy'] < parent_nadh].sort_values('nadh_energy')
    better_dhna = all_data[all_data['dhna_energy'] < parent_dhna].sort_values('dhna_energy')
    better_combined = all_data[all_data['combined_energy'] < parent['combined_energy'].iloc[0]].sort_values('combined_energy')
    
    print(f"\nBetter NADH binding than parent ({parent_nadh:.2f}):")
    print(f"  Natural homologs (topology-filtered): {len(better_nadh[better_nadh['source']=='Natural Homolog (Topology-Filtered)'])}")
    print(f"  Generated:                          {len(better_nadh[better_nadh['source']=='Generated (AI)'])}")
    
    if len(better_nadh) > 0:
        print(f"\n  Top 3:")
        for i, (_, row) in enumerate(better_nadh.head(3).iterrows(), 1):
            print(f"    {i}. {row['sequence_id']} ({row['source']}): {row['nadh_energy']:.2f} kcal/mol")
    
    print(f"\nBetter DHNA binding than parent ({parent_dhna:.2f}):")
    print(f"  Natural homologs (topology-filtered): {len(better_dhna[better_dhna['source']=='Natural Homolog (Topology-Filtered)'])}")
    print(f"  Generated:                          {len(better_dhna[better_dhna['source']=='Generated (AI)'])}")
    
    if len(better_dhna) > 0:
        print(f"\n  Top 3:")
        for i, (_, row) in enumerate(better_dhna.head(3).iterrows(), 1):
            print(f"    {i}. {row['sequence_id']} ({row['source']}): {row['dhna_energy']:.2f} kcal/mol")
    
    print(f"\nBetter combined binding than parent ({parent['combined_energy'].iloc[0]:.2f}):")
    print(f"  Natural homologs (topology-filtered): {len(better_combined[better_combined['source']=='Natural Homolog (Topology-Filtered)'])}")
    print(f"  Generated:                          {len(better_combined[better_combined['source']=='Generated (AI)'])}")
    
    if len(better_combined) > 0:
        print(f"\n  Top 5:")
        for i, (_, row) in enumerate(better_combined.head(5).iterrows(), 1):
            print(f"    {i}. {row['sequence_id']} ({row['source']})")
            print(f"       NADH: {row['nadh_energy']:.2f}, DHNA: {row['dhna_energy']:.2f}, Combined: {row['combined_energy']:.2f}")
    
    # Create visualizations
    print(f"\n{'=' * 70}")
    print("GENERATING VISUALIZATIONS")
    print(f"{'=' * 70}")
    
    fig = plt.figure(figsize=(18, 12))
    
    # 1. NADH binding comparison
    ax1 = plt.subplot(2, 3, 1)
    for source in ['Natural Homolog (Topology-Filtered)', 'Generated (AI)', 'Parent (Wild-Type)']:
        data = all_data[all_data['source'] == source]['nadh_energy']
        if len(data) > 0:
            ax1.hist(data, bins=20, alpha=0.6, label=source, edgecolor='black')
    ax1.axvline(parent_nadh, color='red', linestyle='--', linewidth=2, label=f'Parent ({parent_nadh:.2f})')
    ax1.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax1.set_ylabel('Count', fontsize=11, fontweight='bold')
    ax1.set_title('NADH Binding Distribution (Topology-Filtered)', fontsize=12, fontweight='bold')
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    
    # 2. DHNA binding comparison
    ax2 = plt.subplot(2, 3, 2)
    for source in ['Natural Homolog (Topology-Filtered)', 'Generated (AI)', 'Parent (Wild-Type)']:
        data = all_data[all_data['source'] == source]['dhna_energy']
        if len(data) > 0:
            ax2.hist(data, bins=20, alpha=0.6, label=source, edgecolor='black')
    ax2.axvline(parent_dhna, color='red', linestyle='--', linewidth=2, label=f'Parent ({parent_dhna:.2f})')
    ax2.set_xlabel('DHNA Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax2.set_ylabel('Count', fontsize=11, fontweight='bold')
    ax2.set_title('DHNA Binding Distribution (Topology-Filtered)', fontsize=12, fontweight='bold')
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    
    # 3. Scatter plot
    ax3 = plt.subplot(2, 3, 3)
    colors = {'Natural Homolog (Topology-Filtered)': 'steelblue', 'Generated (AI)': 'coral', 'Parent (Wild-Type)': 'red'}
    markers = {'Natural Homolog (Topology-Filtered)': 'o', 'Generated (AI)': 's', 'Parent (Wild-Type)': '*'}
    for source in ['Natural Homolog (Topology-Filtered)', 'Generated (AI)', 'Parent (Wild-Type)']:
        data = all_data[all_data['source'] == source]
        if len(data) > 0:
            size = 300 if source == 'Parent (Wild-Type)' else 80
            ax3.scatter(data['nadh_energy'], data['dhna_energy'], 
                       s=size, alpha=0.6, color=colors[source], 
                       marker=markers[source], label=source, edgecolor='black', linewidth=1)
    ax3.axhline(parent_dhna, color='red', linestyle=':', alpha=0.3)
    ax3.axvline(parent_nadh, color='red', linestyle=':', alpha=0.3)
    ax3.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax3.set_ylabel('DHNA Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax3.set_title('Binding Energy Landscape (Topology-Filtered)', fontsize=12, fontweight='bold')
    ax3.legend()
    ax3.grid(True, alpha=0.3)
    
    # 4. pLDDT comparison
    ax4 = plt.subplot(2, 3, 4)
    plddt_data = [all_data[all_data['source']==s]['plddt'].values 
                  for s in ['Natural Homolog (Topology-Filtered)', 'Generated (AI)', 'Parent (Wild-Type)'] 
                  if len(all_data[all_data['source']==s]) > 0]
    labels = [s for s in ['Natural Homolog (Topology-Filtered)', 'Generated (AI)', 'Parent (Wild-Type)'] 
              if len(all_data[all_data['source']==s]) > 0]
    bp = ax4.boxplot(plddt_data, labels=labels, patch_artist=True)
    for patch, color in zip(bp['boxes'], ['lightblue', 'lightcoral', 'lightgreen']):
        patch.set_facecolor(color)
        patch.set_alpha(0.7)
    ax4.set_ylabel('pLDDT Score', fontsize=11, fontweight='bold')
    ax4.set_title('Structural Quality Comparison (Topology-Filtered)', fontsize=12, fontweight='bold')
    ax4.grid(True, alpha=0.3, axis='y')
    plt.setp(ax4.xaxis.get_majorticklabels(), rotation=15, ha='right')
    
    # 5. Combined binding
    ax5 = plt.subplot(2, 3, 5)
    for source in ['Natural Homolog (Topology-Filtered)', 'Generated (AI)', 'Parent (Wild-Type)']:
        data = all_data[all_data['source'] == source]['combined_energy']
        if len(data) > 0:
            ax5.hist(data, bins=20, alpha=0.6, label=source, edgecolor='black')
    ax5.axvline(parent['combined_energy'].iloc[0], color='red', linestyle='--', linewidth=2)
    ax5.set_xlabel('Combined Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax5.set_ylabel('Count', fontsize=11, fontweight='bold')
    ax5.set_title('Combined Binding Distribution (Topology-Filtered)', fontsize=12, fontweight='bold')
    ax5.legend()
    ax5.grid(True, alpha=0.3)
    
    # 6. Top candidates
    ax6 = plt.subplot(2, 3, 6)
    top_n = 10
    top_sequences = all_data.nsmallest(top_n, 'combined_energy')
    
    y_pos = np.arange(len(top_sequences))
    colors_list = [colors[s] for s in top_sequences['source']]
    
    ax6.barh(y_pos, top_sequences['combined_energy'], color=colors_list, alpha=0.7, edgecolor='black')
    ax6.set_yticks(y_pos)
    ax6.set_yticklabels([f"{row['sequence_id'][:20]}..." if len(row['sequence_id']) > 20 
                          else row['sequence_id'] 
                          for _, row in top_sequences.iterrows()], fontsize=8)
    ax6.axvline(parent['combined_energy'].iloc[0], color='red', linestyle='--', linewidth=2, label='Parent')
    ax6.set_xlabel('Combined Binding Energy (kcal/mol)', fontsize=11, fontweight='bold')
    ax6.set_title(f'Top {top_n} Candidates (Topology-Filtered)', fontsize=12, fontweight='bold')
    ax6.legend()
    ax6.grid(True, alpha=0.3, axis='x')
    ax6.invert_yaxis()
    
    plt.tight_layout()
    fig_file = "pipeline_results/homologs_vs_generated_topology_filtered_comparison.png"
    plt.savefig(fig_file, dpi=300, bbox_inches='tight')
    print(f"\n✓ Saved visualization to: {fig_file}")
    
    # Save combined results
    all_data.to_csv("pipeline_results/all_sequences_topology_filtered_comparison.csv", index=False)
    print(f"✓ Saved combined data to: pipeline_results/all_sequences_topology_filtered_comparison.csv")
    
    # Save top candidates
    top_homologs = homologs.nsmallest(10, 'combined_energy')
    top_generated = generated.nsmallest(10, 'combined_energy')
    
    top_homologs.to_csv("pipeline_results/top10_homologs_topology_filtered.csv", index=False)
    top_generated.to_csv("pipeline_results/top10_generated.csv", index=False)
    
    print(f"✓ Saved top 10 topology-filtered homologs to: pipeline_results/top10_homologs_topology_filtered.csv")
    print(f"✓ Saved top 10 generated to: pipeline_results/top10_generated.csv")
    
    print(f"\n{'=' * 70}")
    print("ANALYSIS COMPLETE")
    print(f"{'=' * 70}")

if __name__ == "__main__":
    main()
