"""
Re-fold sequences with full ESMFold v1.

Tier 3 and the Tier 5 structure step both used
`esm.pretrained.esmfold_structure_module_only_150M()` - the structure module
alone, driven by a 150M-parameter language model. That is not ESMFold. Its
models across Tier 3 had a mean pLDDT of 50.9 and a maximum of 58.8, contain
steric clashes and outright chain breaks, and for the parent sequence disagree
with a template-built model by 30.6 A Ca RMSD.

Full ESMFold v1 (3B language model + folding trunk) is already cached locally,
so this simply uses it.

Resume-safe: existing PDBs are skipped, so an array job can be re-run after a
timeout without losing work.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import time
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np
import torch
from Bio import SeqIO


def mean_plddt(pdb_text: str) -> Tuple[float, float]:
    """Mean pLDDT over all atoms and over CA atoms, read from the B-factor column."""
    all_b, ca_b = [], []
    for line in pdb_text.split("\n"):
        if not line.startswith("ATOM"):
            continue
        try:
            b = float(line[60:66])
        except ValueError:
            continue
        all_b.append(b)
        if line[12:16].strip() == "CA":
            ca_b.append(b)
    return (float(np.mean(all_b)) if all_b else 0.0,
            float(np.mean(ca_b)) if ca_b else 0.0)


def load_model(chunk_size: Optional[int], half_precision: bool):
    import esm
    print("Loading ESMFold v1 (3B)...", flush=True)
    model = esm.pretrained.esmfold_v1()
    model = model.eval()
    if torch.cuda.is_available():
        model = model.cuda()
        if half_precision:
            # Halving the language model is the standard memory saving for
            # long sequences; the folding trunk stays in fp32.
            model.esm = model.esm.half()
        print(f"  device: {torch.cuda.get_device_name(0)} "
              f"({torch.cuda.get_device_properties(0).total_memory / 2**30:.0f} GiB)", flush=True)
    else:
        print("  WARNING: no GPU visible; this will be very slow", flush=True)
    if chunk_size:
        model.set_chunk_size(chunk_size)
        print(f"  chunk_size: {chunk_size}", flush=True)
    return model


def main():
    parser = argparse.ArgumentParser(description="Re-fold sequences with full ESMFold v1.")
    parser.add_argument("--input", required=True, help="Input FASTA")
    parser.add_argument("--out_dir", required=True, help="Directory for output PDBs")
    parser.add_argument("--scores_file", default=None, help="CSV of pLDDT per sequence")
    parser.add_argument("--chunk_size", type=int, default=64,
                        help="Axial attention chunk size; lower uses less memory (default 64)")
    parser.add_argument("--no_half", action="store_true",
                        help="Keep the language model in fp32")
    parser.add_argument("--max_len", type=int, default=None, help="Skip sequences longer than this")
    parser.add_argument("--chunk_index", type=int, default=None)
    parser.add_argument("--num_chunks", type=int, default=None)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    records = list(SeqIO.parse(args.input, "fasta"))
    total = len(records)
    if args.chunk_index is not None and args.num_chunks:
        per = int(math.ceil(total / float(args.num_chunks)))
        start, end = args.chunk_index * per, min((args.chunk_index + 1) * per, total)
        records = records[start:end]
        print(f"Chunk {args.chunk_index}/{args.num_chunks}: [{start}:{end}) of {total}", flush=True)

    model = load_model(args.chunk_size, not args.no_half)

    rows: List[dict] = []
    for i, record in enumerate(records, start=1):
        out_pdb = out_dir / f"{record.id}.pdb"
        sequence = str(record.seq)

        if out_pdb.exists() and out_pdb.stat().st_size > 0 and not args.overwrite:
            text = out_pdb.read_text()
            all_b, ca_b = mean_plddt(text)
            rows.append({"sequence_id": record.id, "length": len(sequence),
                         "plddt_all": round(all_b, 2), "plddt_ca": round(ca_b, 2),
                         "seconds": "", "status": "cached"})
            print(f"  [{i}/{len(records)}] {record.id}: cached (pLDDT {ca_b:.1f})", flush=True)
            continue

        if args.max_len and len(sequence) > args.max_len:
            rows.append({"sequence_id": record.id, "length": len(sequence),
                         "plddt_all": "", "plddt_ca": "", "seconds": "",
                         "status": "too_long"})
            continue

        started = time.time()
        try:
            with torch.no_grad():
                pdb_text = model.infer_pdb(sequence)
        except RuntimeError as exc:
            torch.cuda.empty_cache() if torch.cuda.is_available() else None
            rows.append({"sequence_id": record.id, "length": len(sequence),
                         "plddt_all": "", "plddt_ca": "", "seconds": round(time.time() - started, 1),
                         "status": f"failed: {str(exc)[:100]}"})
            print(f"  [{i}/{len(records)}] {record.id}: FAILED {str(exc)[:120]}", flush=True)
            continue

        out_pdb.write_text(pdb_text)
        all_b, ca_b = mean_plddt(pdb_text)
        elapsed = time.time() - started
        rows.append({"sequence_id": record.id, "length": len(sequence),
                     "plddt_all": round(all_b, 2), "plddt_ca": round(ca_b, 2),
                     "seconds": round(elapsed, 1), "status": "ok"})
        print(f"  [{i}/{len(records)}] {record.id}: len={len(sequence)} "
              f"pLDDT(CA)={ca_b:.1f} in {elapsed:.0f}s", flush=True)

    if args.scores_file:
        os.makedirs(os.path.dirname(os.path.abspath(args.scores_file)) or ".", exist_ok=True)
        with open(args.scores_file, "w", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=["sequence_id", "length", "plddt_all", "plddt_ca",
                                    "seconds", "status"])
            writer.writeheader()
            writer.writerows(rows)
        print(f"\npLDDT written to {args.scores_file}", flush=True)

    done = [r for r in rows if r["status"] in ("ok", "cached")]
    if done:
        values = [float(r["plddt_ca"]) for r in done if r["plddt_ca"] != ""]
        print(f"Folded {len(done)}/{len(records)}; "
              f"mean pLDDT(CA) {np.mean(values):.1f} (min {min(values):.1f}, max {max(values):.1f})")


if __name__ == "__main__":
    main()
