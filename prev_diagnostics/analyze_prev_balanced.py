#!/usr/bin/env python3
import os
import sys
import re
from collections import Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read_fasta_protein(path):
    name = None
    seq = []
    with open(path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(seq)
                name = line[1:].strip()
                seq = []
            else:
                seq.append(re.sub(r'\s+', '', line))
        if name is not None:
            yield name, ''.join(seq)


def kmerset(seq, k):
    return set(seq[i:i+k] for i in range(len(seq) - k + 1)) if len(seq) >= k else set()


def jaccard(a, b):
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    inter = len(a & b)
    union = len(a | b)
    return inter / union if union else 0.0


def load_parent_protein(path):
    try:
        for h, s in read_fasta_protein(path):
            return h, s
    except FileNotFoundError:
        return None, None
    return None, None


def main():
    # Args: [protein_fasta] [parent_protein_fasta] [strict_metrics_tsv] [out_dir]
    protein_fasta = sys.argv[1] if len(sys.argv) > 1 else 'prev_diagnostics/ndh2_training_balanced.fasta'
    parent_prot_path = sys.argv[2] if len(sys.argv) > 2 else 'parent_info/parent_enzyme.fasta'
    strict_metrics_tsv = sys.argv[3] if len(sys.argv) > 3 else 'acquire_homologs/outputs_strict_hmm/per_sequence_metrics.tsv'
    out_dir = sys.argv[4] if len(sys.argv) > 4 else 'prev_diagnostics/plots'

    os.makedirs(out_dir, exist_ok=True)

    # Load parent protein
    pp_h, pp_seq = load_parent_protein(parent_prot_path)
    parent_kset = kmerset(pp_seq, 3) if pp_seq else set()

    # Load previous balanced protein dataset
    prev = []  # (header, aa_len, jaccard3_to_parent)
    total = 0
    for h, s in read_fasta_protein(protein_fasta):
        total += 1
        s = s.upper().replace('*', '')
        aa_len = len(s)
        pjac = jaccard(kmerset(s, 3), parent_kset) if parent_kset else float('nan')
        prev.append((h, aa_len, pjac))

    # Write per-sequence metrics for prev dataset
    with open(os.path.join(os.path.dirname(out_dir), 'prev_balanced_per_sequence_metrics.tsv'), 'w') as f:
        f.write('header\taa_len\tjaccard_k3_to_parent_protein\n')
        for h, aa, pjac in prev:
            f.write(f'{h}\t{aa}\t{("%.5f" % pjac) if (pjac==pjac) else ""}\n')

    # Histograms for prev dataset
    aa_vals_prev = [x[1] for x in prev]
    pjac_vals_prev = [x[2] for x in prev if (x[2]==x[2])]

    plt.figure(figsize=(6,4))
    plt.hist(aa_vals_prev, bins=40, color='#4C78A8', edgecolor='black', alpha=0.8)
    plt.xlabel('AA length')
    plt.ylabel('Count')
    plt.title('Prev balanced set: AA length')
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, 'prev_aa_length_hist.png'), dpi=200)
    plt.close()

    if pjac_vals_prev:
        plt.figure(figsize=(6,4))
        plt.hist(pjac_vals_prev, bins=40, color='#B279A2', edgecolor='black', alpha=0.8)
        plt.xlabel('Jaccard similarity to parent protein (k=3)')
        plt.ylabel('Count')
        plt.title('Prev balanced set: Protein similarity')
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, 'prev_protein_similarity_jaccard_k3.png'), dpi=200)
        plt.close()

    # Load strict set metrics for comparison (if available)
    strict_aa = []
    strict_pjac = []
    try:
        with open(strict_metrics_tsv, 'r') as f:
            header = next(f, None)
            for line in f:
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 7:
                    continue
                try:
                    aa = int(parts[2])
                except:
                    continue
                strict_aa.append(aa)
                try:
                    pjac = float(parts[6]) if parts[6] else float('nan')
                except:
                    pjac = float('nan')
                if pjac == pjac:
                    strict_pjac.append(pjac)
    except FileNotFoundError:
        pass

    # Comparison plots
    if strict_aa:
        plt.figure(figsize=(6,4))
        plt.hist(strict_aa, bins=40, color='#72B7B2', edgecolor='black', alpha=0.6, label='Strict+HMM (1.3k)')
        plt.hist(aa_vals_prev, bins=40, color='#4C78A8', edgecolor='black', alpha=0.6, label='Prev balanced')
        plt.xlabel('AA length')
        plt.ylabel('Count')
        plt.title('AA length: Prev balanced vs Strict+HMM')
        plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, 'compare_aa_length_hist.png'), dpi=200)
        plt.close()

    if strict_pjac and pjac_vals_prev:
        plt.figure(figsize=(6,4))
        plt.hist(strict_pjac, bins=40, color='#72B7B2', edgecolor='black', alpha=0.6, label='Strict+HMM (1.3k)')
        plt.hist(pjac_vals_prev, bins=40, color='#B279A2', edgecolor='black', alpha=0.6, label='Prev balanced')
        plt.xlabel('Jaccard similarity to parent protein (k=3)')
        plt.ylabel('Count')
        plt.title('Protein similarity: Prev balanced vs Strict+HMM')
        plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, 'compare_protein_similarity_jaccard_k3.png'), dpi=200)
        plt.close()

    print(f"[analysis] Processed {len(prev)} sequences from {protein_fasta}. Plots written to {out_dir}")


if __name__ == '__main__':
    main()
