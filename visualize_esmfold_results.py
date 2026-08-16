#!/usr/bin/env python3
"""
Create visualization figures for ESMFold quality analysis
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# Set style
plt.style.use('default')
sns.set_palette("husl")

# Load the analysis data
df = pd.read_csv('pipeline_results/esmfold_quality_analysis.csv')

# Create figure directory
fig_dir = Path('pipeline_results/figures')
fig_dir.mkdir(exist_ok=True)

print("Creating ESMFold quality visualization figures...")

# Figure 1: pLDDT Distribution Histogram
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))

# Histogram
ax1.hist(df['mean_plddt'], bins=50, alpha=0.7, color='skyblue', edgecolor='black')
ax1.axvline(x=70, color='orange', linestyle='--', linewidth=2, label='pLDDT = 70 (threshold)')
ax1.axvline(x=90, color='red', linestyle='--', linewidth=2, label='pLDDT = 90 (high quality)')
ax1.set_xlabel('Mean pLDDT Score', fontsize=12)
ax1.set_ylabel('Number of Sequences', fontsize=12)
ax1.set_title('Distribution of ESMFold pLDDT Scores', fontsize=14, fontweight='bold')
ax1.legend()
ax1.grid(True, alpha=0.3)

# Box plot
ax2.boxplot(df['mean_plddt'], vert=True, patch_artist=True,
            boxprops=dict(facecolor='lightblue', alpha=0.7))
ax2.set_ylabel('Mean pLDDT Score', fontsize=12)
ax2.set_title('pLDDT Score Box Plot', fontsize=14, fontweight='bold')
ax2.grid(True, alpha=0.3)
ax2.set_xticklabels([''])

plt.tight_layout()
plt.savefig(fig_dir / 'plddt_distribution.png', dpi=300, bbox_inches='tight')
plt.close()

# Figure 2: Quality Categories Pie Chart
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))

# Define quality categories
high_quality = (df['mean_plddt'] >= 90).sum()
good_quality = ((df['mean_plddt'] >= 70) & (df['mean_plddt'] < 90)).sum()
moderate_quality = ((df['mean_plddt'] >= 50) & (df['mean_plddt'] < 70)).sum()
low_quality = (df['mean_plddt'] < 50).sum()

# Pie chart
labels = ['High (≥90)', 'Good (70-90)', 'Moderate (50-70)', 'Low (<50)']
sizes = [high_quality, good_quality, moderate_quality, low_quality]
colors = ['#2ecc71', '#3498db', '#f39c12', '#e74c3c']

ax1.pie(sizes, labels=labels, colors=colors, autopct='%1.1f%%', startangle=90)
ax1.set_title('Quality Distribution of Predicted Structures', fontsize=14, fontweight='bold')

# Bar chart
ax2.bar(labels, sizes, color=colors, alpha=0.7)
ax2.set_ylabel('Number of Sequences', fontsize=12)
ax2.set_title('Quality Distribution (Bar Chart)', fontsize=14, fontweight='bold')
ax2.grid(True, alpha=0.3, axis='y')

# Add value labels on bars
for i, v in enumerate(sizes):
    ax2.text(i, v + 20, str(v), ha='center', fontweight='bold')

plt.tight_layout()
plt.savefig(fig_dir / 'quality_distribution.png', dpi=300, bbox_inches='tight')
plt.close()

# Figure 3: Length vs pLDDT Scatter Plot
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))

# Scatter plot with density
scatter = ax1.scatter(df['length'], df['mean_plddt'], 
                     c=df['mean_plddt'], cmap='viridis', alpha=0.6, s=10)
ax1.set_xlabel('Protein Length (amino acids)', fontsize=12)
ax1.set_ylabel('Mean pLDDT Score', fontsize=12)
ax1.set_title('Protein Length vs pLDDT Score', fontsize=14, fontweight='bold')
ax1.grid(True, alpha=0.3)
plt.colorbar(scatter, ax=ax1, label='pLDDT Score')

# Add correlation line
z = np.polyfit(df['length'], df['mean_plddt'], 1)
p = np.poly1d(z)
ax1.plot(df['length'], p(df['length']), "r--", alpha=0.8, 
         label=f'Correlation: {df["length"].corr(df["mean_plddt"]):.3f}')
ax1.legend()

# Length distribution histogram
ax2.hist(df['length'], bins=30, alpha=0.7, color='lightcoral', edgecolor='black')
ax2.set_xlabel('Protein Length (amino acids)', fontsize=12)
ax2.set_ylabel('Number of Sequences', fontsize=12)
ax2.set_title('Distribution of Protein Lengths', fontsize=14, fontweight='bold')
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(fig_dir / 'length_vs_plddt.png', dpi=300, bbox_inches='tight')
plt.close()

# Figure 4: Summary Statistics
fig, ax = plt.subplots(1, 1, figsize=(12, 8))

# Create summary statistics table
stats_data = [
    ['Total Sequences', len(df)],
    ['Mean pLDDT', f'{df["mean_plddt"].mean():.1f}'],
    ['Median pLDDT', f'{df["mean_plddt"].median():.1f}'],
    ['Std Dev pLDDT', f'{df["mean_plddt"].std():.1f}'],
    ['Min pLDDT', f'{df["mean_plddt"].min():.1f}'],
    ['Max pLDDT', f'{df["mean_plddt"].max():.1f}'],
    ['High Quality (≥90)', f'{high_quality} ({100*high_quality/len(df):.1f}%)'],
    ['Good Quality (70-90)', f'{good_quality} ({100*good_quality/len(df):.1f}%)'],
    ['Pass Threshold (≥70)', f'{high_quality + good_quality} ({100*(high_quality + good_quality)/len(df):.1f}%)']
]

# Hide axes
ax.axis('tight')
ax.axis('off')

# Create table
table = ax.table(cellText=stats_data, 
                colLabels=['Metric', 'Value'],
                cellLoc='left',
                loc='center',
                colWidths=[0.6, 0.4])

table.auto_set_font_size(False)
table.set_fontsize(12)
table.scale(1, 2)

# Style the table
for i in range(len(stats_data) + 1):
    for j in range(2):
        cell = table[(i, j)]
        if i == 0:  # Header row
            cell.set_facecolor('#40466e')
            cell.set_text_props(weight='bold', color='white')
        else:
            cell.set_facecolor('#f1f1f2' if i % 2 == 0 else 'white')

plt.title('ESMFold Quality Summary Statistics', fontsize=16, fontweight='bold', pad=20)
plt.savefig(fig_dir / 'summary_statistics.png', dpi=300, bbox_inches='tight')
plt.close()

print(f"Figures saved to {fig_dir}/")
print("\nGenerated figures:")
print("  - plddt_distribution.png: pLDDT score distribution")
print("  - quality_distribution.png: Quality categories breakdown")
print("  - length_vs_plddt.png: Length vs pLDDT correlation")
print("  - summary_statistics.png: Summary statistics table")
