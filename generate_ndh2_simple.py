"""
Simple NDH-2 sequence generation script using HuggingFace checkpoint.
Bypasses GenSLM-TrpB dependencies and uses transformers directly.
"""
from Bio.Seq import Seq
import torch
import argparse
from transformers import AutoModelForCausalLM, AutoTokenizer
from pathlib import Path


def generate_samples(model, tokenizer, prompt, num_sequences, num_sequences_per_batch, device, temperature=1.0, top_p=0.95):
    """Generate sequences in batches."""
    gen_lst = []
    batches = num_sequences // num_sequences_per_batch
    remainder = num_sequences % num_sequences_per_batch
    
    for i in range(batches):
        print(f"Generating batch {i+1}/{batches}...")
        tokens = model.generate(
            prompt,
            max_new_tokens=511,
            do_sample=True,
            top_k=50,
            top_p=top_p,
            num_return_sequences=num_sequences_per_batch,
            remove_invalid_values=True,
            use_cache=True,
            pad_token_id=tokenizer.pad_token_id,
            temperature=temperature,
        )
        gen_lst.extend(tokens)
    
    if remainder > 0:
        print(f"Generating final batch ({remainder} sequences)...")
        tokens = model.generate(
            prompt,
            max_new_tokens=511,
            do_sample=True,
            top_k=50,
            top_p=top_p,
            num_return_sequences=remainder,
            remove_invalid_values=True,
            use_cache=True,
            pad_token_id=tokenizer.pad_token_id,
            temperature=temperature,
        )
        gen_lst.extend(tokens)
    
    return [tokenizer.decode(output, skip_special_tokens=True) for output in gen_lst]


def main():
    parser = argparse.ArgumentParser(description="Generate NDH-2 sequences using fine-tuned checkpoint.")
    parser.add_argument("--total_seq", type=int, default=1000, help="Total number of sequences to generate")
    parser.add_argument("--num_seq_per_batch", type=int, default=100, help="Number of sequences per batch")
    parser.add_argument("--checkpoint", required=True, help="Path to HuggingFace checkpoint directory")
    parser.add_argument("--tokenizer", default=None, help="Path to tokenizer (if different from checkpoint)")
    parser.add_argument("--output_fasta", required=True, help="Output FASTA file to store generated sequences")
    parser.add_argument("--gpu", type=int, default=0, help="GPU device to use (default: 0)")
    parser.add_argument("--temperature", type=float, default=1.0, help="Generation temperature (0.8-1.2, default: 1.0)")
    parser.add_argument("--top_p", type=float, default=0.95, help="Nucleus sampling threshold (0.8-0.95, default: 0.95)")
    args = parser.parse_args()

    # Set device
    if args.gpu >= 0 and torch.cuda.is_available():
        device = torch.device(f"cuda:{args.gpu}")
        print(f"Using GPU {args.gpu}")
    else:
        device = torch.device("cpu")
        if args.gpu >= 0:
            print("GPU requested but not available, using CPU (this will be slow)")
        else:
            print("Using CPU (forced)")

    # Load model and tokenizer
    print(f"Loading model from {args.checkpoint}...")
    model = AutoModelForCausalLM.from_pretrained(args.checkpoint).to(device)
    tokenizer_path = args.tokenizer if args.tokenizer else args.checkpoint
    print(f"Loading tokenizer from {tokenizer_path}...")
    tokenizer = AutoTokenizer.from_pretrained(tokenizer_path)
    model.eval()

    # Generate sequences
    print(f"Generating {args.total_seq} sequences...")
    print(f"Parameters: temperature={args.temperature}, top_p={args.top_p}")
    prompt = tokenizer.encode("ATG", return_tensors="pt").to(device)
    sequences = generate_samples(
        model, 
        tokenizer, 
        prompt, 
        args.total_seq, 
        args.num_seq_per_batch,
        device,
        temperature=args.temperature,
        top_p=args.top_p
    )

    # Write to FASTA (translate DNA to protein)
    print(f"Writing sequences to {args.output_fasta}...")
    with open(args.output_fasta, "w") as fasta_file:
        for i, seq in enumerate(sequences):
            cleaned_seq = seq.replace(" ", "")
            try:
                amino_seq = str(Seq(cleaned_seq).translate(to_stop=True))
                if len(amino_seq) > 0:  # Only write non-empty sequences
                    fasta_file.write(f">NDH2_generated_{i}\n{amino_seq}\n")
            except Exception as e:
                print(f"Warning: Could not translate sequence {i}: {e}")
                continue

    print("Done!")


if __name__ == "__main__":
    main()
