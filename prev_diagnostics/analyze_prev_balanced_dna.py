#!/usr/bin/env python3
import os
import sys
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read_codon_token_file(path):
    # Returns list of (name, dna)
    out = []
    with open(path, 'r') as f:
        i = 0
        for line in f:
            line = line.strip()
            if not line or line.startswith('>'):
                continue
            dna = line.replace(' ', '').upper().replace('U', 'T')
            dna = re.sub(r'[^ACGT]', '', dna)
            out.append((f'seq_{i}', dna))
            i += 1
    return out


def read_fasta_na(path):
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


def load_parent_cds(path):
    try:
        for h, s in read_fasta_na(path):
            s = s.upper().replace('U', 'T')
            s = re.sub(r'[^ACGT]', '', s)
            return h, s
    except FileNotFoundError:
        return None, None
    return None, None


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


def gc_pct(dna):
    if not dna:
        return float('nan')
    gc = sum(1 for c in dna if c in ('G', 'C'))
    return 100.0 * gc / len(dna)


def main():
    # Args: [balanced_codon_txt] [out_dir] [parent_cds_fasta] [strict_metrics_tsv]
    codon_txt = sys.argv[1] if len(sys.argv) > 1 else 'ndh2_balanced_for_genslm.txt'
    out_dir = sys.argv[2] if len(sys.argv) > 2 else 'prev_diagnostics/plots'
    parent_cds = sys.argv[3] if len(sys.argv) > 3 else ''
    strict_metrics_tsv = sys.argv[4] if len(sys.argv) > 4 else 'acquire_homologs/outputs_strict_hmm/per_sequence_metrics.tsv'

    os.makedirs(out_dir, exist_ok=True)

    # Load data
    codon_entries = read_codon_token_file(codon_txt)

    # Parent CDS for DNA Jaccard
    pc_h, pc_seq = load_parent_cds(parent_cds) if parent_cds else (None, None)
    parent_jset = kmerset(pc_seq, 9) if pc_seq else set()

    # Compute per-seq metrics
    dna_metrics = []  # (name, nt_len, gc, djac)
    for h, dna in codon_entries:
        nt = len(dna)
        g = gc_pct(dna)
        dj = jaccard(kmerset(dna, 9), parent_jset) if parent_jset else float('nan')
        dna_metrics.append((h, nt, g, dj))

    # Write TSV
    with open(os.path.join(os.path.dirname(out_dir), 'prev_balanced_dna_metrics.tsv'), 'w') as f:
        f.write('header\tnt_len\tgc_pct\tjaccard_k9_to_parent_DNA\n')
        for h, nt, g, dj in dna_metrics:
            f.write(f'{h}\t{nt}\t{g:.3f}\t{(("%.5f" % dj) if (dj==dj) else "")}\n')

    # Plots for balanced set
    gc_vals = [row[2] for row in dna_metrics]
    plt.figure(figsize=(6,4))
    plt.hist(gc_vals, bins=40, color='#F58518', edgecolor='black', alpha=0.8)
    plt.xlabel('GC%')
    plt.ylabel('Count')
    plt.title('Prev balanced set: GC% (from codon tokens)')
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, 'prev_gc_pct_hist.png'), dpi=200)
    plt.close()

    if parent_jset:
        dj_vals = [row[3] for row in dna_metrics if (row[3]==row[3])]
        plt.figure(figsize=(6,4))
        plt.hist(dj_vals, bins=40, color='#72B7B2', edgecolor='black', alpha=0.8)
        plt.xlabel('Jaccard similarity to parent CDS (k=9)')
        plt.ylabel('Count')
        plt.title('Prev balanced set: DNA similarity')
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, 'prev_dna_similarity_jaccard_k9.png'), dpi=200)
        plt.close()

    # Compare against Strict+HMM if available
    strict_gc = []
    strict_dj = []
    try:
        with open(strict_metrics_tsv, 'r') as f:
            header = next(f, None)
            for line in f:
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 7:
                    continue
                try:
                    gcv = float(parts[3]) if parts[3] else float('nan')
                except:
                    gcv = float('nan')
                if gcv == gcv:
                    strict_gc.append(gcv)
                try:
                    dj = float(parts[5]) if parts[5] else float('nan')
                except:
                    dj = float('nan')
                if dj == dj:
                    strict_dj.append(dj)
    except FileNotFoundError:
        pass

    if strict_gc:
        plt.figure(figsize=(6,4))
        plt.hist(strict_gc, bins=40, color='#72B7B2', edgecolor='black', alpha=0.6, label='Strict+HMM (1.3k)')
        plt.hist(gc_vals, bins=40, color='#F58518', edgecolor='black', alpha=0.6, label='Prev balanced')
        plt.xlabel('GC%')
        plt.ylabel('Count')
        plt.title('GC%: Prev balanced vs Strict+HMM')
        plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, 'compare_gc_pct_hist.png'), dpi=200)
        plt.close()

    if strict_dj and parent_jset:
        dj_vals = [row[3] for row in dna_metrics if (row[3]==row[3])]
        plt.figure(figsize=(6,4))
        plt.hist(strict_dj, bins=40, color='#72B7B2', edgecolor='black', alpha=0.6, label='Strict+HMM (1.3k)')
        plt.hist(dj_vals, bins=40, color='#4C78A8', edgecolor='black', alpha=0.6, label='Prev balanced')
        plt.xlabel('Jaccard similarity to parent CDS (k=9)')
        plt.ylabel('Count')
        plt.title('DNA similarity: Prev balanced vs Strict+HMM')
        plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, 'compare_dna_similarity_jaccard_k9.png'), dpi=200)
        plt.close()

    print(f"[analysis-dna] Processed {len(dna_metrics)} sequences from {codon_txt}. Plots written to {out_dir}")


if __name__ == '__main__':
    main()
