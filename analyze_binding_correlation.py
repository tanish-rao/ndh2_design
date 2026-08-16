#!/usr/bin/env python3
"""
Analyze correlation between NADH and DHNA binding energies
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

# Set style
sns.set_style("darkgrid")
sns.set_palette("husl")

def remove_spines(ax):
    """Remove top and right spines from plot"""
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

def main():
    print("=" * 70)
    print("NADH vs DHNA BINDING ENERGY CORRELATION ANALYSIS")
    print("=" * 70)
    
    # Load docking scores
    df = pd.read_csv("pipeline_results/tier6_docking_scores.csv")
    
    print(f"\nTotal sequences analyzed: {len(df)}")
    
    # Calculate correlation
    pearson_r, pearson_p = stats.pearsonr(df['nadh_energy'], df['dhna_energy'])
    spearman_r, spearman_p = stats.spearmanr(df['nadh_energy'], df['dhna_energy'])
    
    print(f"\n{'='*70}")
    print("CORRELATION STATISTICS")
    print(f"{'='*70}")
    
    print(f"\nPearson Correlation:")
    print(f"  r = {pearson_r:.4f}")
    print(f"  p-value = {pearson_p:.4e}")
    print(f"  Interpretation: ", end="")
    if abs(pearson_r) < 0.3:
        print("Weak correlation")
    elif abs(pearson_r) < 0.7:
        print("Moderate correlation")
    else:
        print("Strong correlation")
    
    print(f"\nSpearman Correlation (rank-based):")
    print(f"  ρ = {spearman_r:.4f}")
    print(f"  p-value = {spearman_p:.4e}")
    
    # Statistical significance
    print(f"\nStatistical Significance:")
    if pearson_p < 0.001:
        print("  *** Highly significant (p < 0.001)")
    elif pearson_p < 0.01:
        print("  ** Very significant (p < 0.01)")
    elif pearson_p < 0.05:
        print("  * Significant (p < 0.05)")
    else:
        print("  Not statistically significant (p >= 0.05)")
    
    # R-squared (coefficient of determination)
    r_squared = pearson_r ** 2
    print(f"\nR² (coefficient of determination): {r_squared:.4f}")
    print(f"  → {r_squared*100:.1f}% of variance in DHNA binding explained by NADH binding")
    
    # Identify outliers
    print(f"\n{'='*70}")
    print("BINDING PATTERN ANALYSIS")
    print(f"{'='*70}")
    
    # Calculate residuals from linear fit
    slope, intercept = np.polyfit(df['nadh_energy'], df['dhna_energy'], 1)
    predicted_dhna = slope * df['nadh_energy'] + intercept
    residuals = df['dhna_energy'] - predicted_dhna
    
    # Find sequences with unusual binding patterns
    residual_std = residuals.std()
    unusual_threshold = 1.5 * residual_std
    
    strong_both = df[(df['nadh_energy'] < -9.5) & (df['dhna_energy'] < -7.2)]
    weak_dhna = df[(df['nadh_energy'] < -9.5) & (df['dhna_energy'] > -7.0)]
    unusual = df[abs(residuals) > unusual_threshold]
    
    print(f"\nBinding Patterns:")
    print(f"  Strong NADH + Strong DHNA (NADH < -9.5, DHNA < -7.2): {len(strong_both)} sequences")
    if len(strong_both) > 0:
        print(f"    Examples: {', '.join(strong_both['sequence_id'].head(3).str.replace('ndh2_10k_generated_', ''))}")
    
    print(f"  Strong NADH + Weak DHNA (NADH < -9.5, DHNA > -7.0): {len(weak_dhna)} sequences")
    if len(weak_dhna) > 0:
        print(f"    Examples: {', '.join(weak_dhna['sequence_id'].head(3).str.replace('ndh2_10k_generated_', ''))}")
    
    print(f"  Unusual patterns (residual > {unusual_threshold:.2f}): {len(unusual)} sequences")
    if len(unusual) > 0:
        for _, row in unusual.iterrows():
            seq_id = row['sequence_id'].replace('ndh2_10k_generated_', '')
            print(f"    {seq_id}: NADH={row['nadh_energy']:.2f}, DHNA={row['dhna_energy']:.2f}")
    
    # Create comprehensive visualization
    fig = plt.figure(figsize=(16, 10))
    
    # 1. Main scatter plot with regression line
    ax1 = plt.subplot(2, 3, 1)
    ax1.scatter(df['nadh_energy'], df['dhna_energy'], s=100, alpha=0.6, color='steelblue')
    
    # Add regression line
    x_line = np.array([df['nadh_energy'].min(), df['nadh_energy'].max()])
    y_line = slope * x_line + intercept
    ax1.plot(x_line, y_line, 'r--', linewidth=2, label=f'Linear fit (R²={r_squared:.3f})')
    
    # Add threshold lines
    ax1.axhline(y=-7.0, color='orange', linestyle=':', alpha=0.5, label='DHNA threshold')
    ax1.axvline(x=-7.0, color='green', linestyle=':', alpha=0.5, label='NADH threshold')
    
    ax1.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=12, fontweight='bold')
    ax1.set_ylabel('DHNA Binding Energy (kcal/mol)', fontsize=12, fontweight='bold')
    ax1.set_title(f'NADH vs DHNA Binding Energy\nPearson r = {pearson_r:.3f}, p = {pearson_p:.2e}', 
                  fontsize=13, fontweight='bold')
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    remove_spines(ax1)
    
    # 2. Residual plot
    ax2 = plt.subplot(2, 3, 2)
    ax2.scatter(df['nadh_energy'], residuals, s=100, alpha=0.6, color='coral')
    ax2.axhline(y=0, color='red', linestyle='--', linewidth=2)
    ax2.axhline(y=unusual_threshold, color='orange', linestyle=':', alpha=0.5)
    ax2.axhline(y=-unusual_threshold, color='orange', linestyle=':', alpha=0.5)
    ax2.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=12, fontweight='bold')
    ax2.set_ylabel('Residuals (kcal/mol)', fontsize=12, fontweight='bold')
    ax2.set_title('Residual Plot\n(Deviation from Linear Fit)', fontsize=13, fontweight='bold')
    ax2.grid(True, alpha=0.3)
    remove_spines(ax2)
    
    # 3. Hexbin density plot
    ax3 = plt.subplot(2, 3, 3)
    hexbin = ax3.hexbin(df['nadh_energy'], df['dhna_energy'], gridsize=10, cmap='YlOrRd', mincnt=1)
    ax3.plot(x_line, y_line, 'b--', linewidth=2, alpha=0.7)
    ax3.set_xlabel('NADH Binding Energy (kcal/mol)', fontsize=12, fontweight='bold')
    ax3.set_ylabel('DHNA Binding Energy (kcal/mol)', fontsize=12, fontweight='bold')
    ax3.set_title('Binding Energy Density', fontsize=13, fontweight='bold')
    plt.colorbar(hexbin, ax=ax3, label='Count')
    remove_spines(ax3)
    
    # 4. Distribution comparison
    ax4 = plt.subplot(2, 3, 4)
    ax4.hist(df['nadh_energy'], bins=15, alpha=0.6, label='NADH', color='steelblue', edgecolor='black')
    ax4.hist(df['dhna_energy'], bins=15, alpha=0.6, label='DHNA', color='coral', edgecolor='black')
    ax4.set_xlabel('Binding Energy (kcal/mol)', fontsize=12, fontweight='bold')
    ax4.set_ylabel('Frequency', fontsize=12, fontweight='bold')
    ax4.set_title('Binding Energy Distributions', fontsize=13, fontweight='bold')
    ax4.legend()
    remove_spines(ax4)
    
    # 5. Box plot comparison
    ax5 = plt.subplot(2, 3, 5)
    box_data = [df['nadh_energy'], df['dhna_energy']]
    bp = ax5.boxplot(box_data, labels=['NADH', 'DHNA'], patch_artist=True,
                     boxprops=dict(facecolor='lightblue', alpha=0.7),
                     medianprops=dict(color='red', linewidth=2))
    ax5.set_ylabel('Binding Energy (kcal/mol)', fontsize=12, fontweight='bold')
    ax5.set_title('Binding Energy Comparison', fontsize=13, fontweight='bold')
    ax5.grid(True, alpha=0.3, axis='y')
    remove_spines(ax5)
    
    # 6. Correlation strength visualization
    ax6 = plt.subplot(2, 3, 6)
    categories = ['Weak\n(|r|<0.3)', 'Moderate\n(0.3≤|r|<0.7)', 'Strong\n(|r|≥0.7)']
    values = [0.3, 0.4, 0.3]  # Boundaries
    colors = ['lightcoral', 'gold', 'lightgreen']
    
    # Determine which category our correlation falls into
    if abs(pearson_r) < 0.3:
        highlight_idx = 0
    elif abs(pearson_r) < 0.7:
        highlight_idx = 1
    else:
        highlight_idx = 2
    
    bar_colors = ['lightgray'] * 3
    bar_colors[highlight_idx] = colors[highlight_idx]
    
    bars = ax6.bar(categories, [1, 1, 1], color=bar_colors, alpha=0.7, edgecolor='black', linewidth=2)
    ax6.axhline(y=abs(pearson_r), color='red', linestyle='--', linewidth=3, 
                label=f'Our r = {abs(pearson_r):.3f}')
    ax6.set_ylabel('Correlation Strength', fontsize=12, fontweight='bold')
    ax6.set_title('Correlation Category', fontsize=13, fontweight='bold')
    ax6.set_ylim([0, 1])
    ax6.legend()
    remove_spines(ax6)
    
    plt.tight_layout()
    fig_file = "pipeline_results/nadh_dhna_correlation_analysis.png"
    plt.savefig(fig_file, dpi=300, bbox_inches='tight')
    print(f"\n✓ Saved visualization to: {fig_file}")
    
    # Save detailed results
    results = {
        'pearson_r': float(pearson_r),
        'pearson_p': float(pearson_p),
        'spearman_r': float(spearman_r),
        'spearman_p': float(spearman_p),
        'r_squared': float(r_squared),
        'slope': float(slope),
        'intercept': float(intercept),
        'n_sequences': len(df),
        'strong_both_count': len(strong_both),
        'weak_dhna_count': len(weak_dhna),
        'unusual_count': len(unusual)
    }
    
    import json
    with open("pipeline_results/binding_correlation_stats.json", 'w') as f:
        json.dump(results, f, indent=2)
    
    print(f"✓ Saved statistics to: pipeline_results/binding_correlation_stats.json")
    
    print(f"\n{'='*70}")
    print("INTERPRETATION")
    print(f"{'='*70}")
    
    if abs(pearson_r) < 0.3:
        print("\n⚠️  WEAK CORRELATION detected")
        print("   → NADH and DHNA binding are largely INDEPENDENT")
        print("   → Binding sites may be structurally distinct")
        print("   → Good NADH binding does NOT guarantee good DHNA binding")
        print("   → Select candidates based on BOTH binding energies")
    elif abs(pearson_r) < 0.7:
        print("\n✓  MODERATE CORRELATION detected")
        print("   → Some relationship between NADH and DHNA binding")
        print("   → Binding sites may share some structural features")
        print("   → Good NADH binding somewhat predicts DHNA binding")
        print("   → Still important to consider both energies separately")
    else:
        print("\n✓✓ STRONG CORRELATION detected")
        print("   → NADH and DHNA binding are highly related")
        print("   → Binding sites likely share structural features")
        print("   → Good NADH binding strongly predicts good DHNA binding")
        print("   → Can prioritize based on combined binding score")
    
    print(f"\n{'='*70}")
    print("ANALYSIS COMPLETE")
    print(f"{'='*70}")

if __name__ == "__main__":
    main()
