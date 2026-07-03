# scripts/fasta_parser.py
# Author: Boris Djagou
# Date: July 3, 2026
# Description: Parse a multi-FASTA file and export GC stats to CSV

import csv


def parse_fasta(filepath):
    """Parse a multi-FASTA file.
    Returns a dict: {sequence_id: sequence_string}
    """
    sequences = {}
    current_id = None
    current_seq = []

    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id:
                    sequences[current_id] = "".join(current_seq)
                # Extract ID and full header
                parts = line[1:].split(None, 1)
                current_id = parts[0]
                current_seq = []
            else:
                current_seq.append(line.upper())
        if current_id:
            sequences[current_id] = "".join(current_seq)

    return sequences


def count_nucleotides(sequence):
    """Count A, T, G, C in a sequence."""
    counts = {"A": 0, "T": 0, "G": 0, "C": 0, "N": 0, "other": 0}
    for base in sequence:
        if base in counts:
            counts[base] += 1
        else:
            counts["other"] += 1
    return counts


def compute_gc(sequence):
    """Return GC% of a sequence."""
    counts = count_nucleotides(sequence)
    total = len(sequence)
    if total == 0:
        return 0.0
    return (counts["G"] + counts["C"]) / total * 100


def find_orfs(sequence, min_length=300):
    """Find ORFs (ATG → stop codon) of minimum length."""
    stop_codons = {"TAA", "TAG", "TGA"}
    orfs = []
    i = 0
    while i < len(sequence) - 2:
        if sequence[i:i+3] == "ATG":
            for j in range(i + 3, len(sequence) - 2, 3):
                if sequence[j:j+3] in stop_codons:
                    length = j + 3 - i
                    if length >= min_length:
                        orfs.append((i, j + 3, length))
                    break
        i += 1
    return orfs


def export_to_csv(results, output_path):
    """Export analysis results to CSV file."""
    fieldnames = ["sequence_id", "length_bp", "gc_percent",
                  "at_percent", "count_A", "count_T",
                  "count_G", "count_C", "orf_count"]
    with open(output_path, "w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for row in results:
            writer.writerow(row)
    print(f"Results saved to: {output_path}")


def main():
    genome_path = "data/pfalciparum_3D7_genome.fna"
    output_path = "results/day3_genome_analysis.csv"

    print("Parsing FASTA file...")
    sequences = parse_fasta(genome_path)
    print(f"Found {len(sequences)} sequences\n")

    results = []
    print(f"{'ID':<15} {'Length':>12} {'GC%':>8} {'AT%':>8} {'ORFs':>6}")
    print("-" * 55)

    for seq_id, seq in sequences.items():
        counts = count_nucleotides(seq)
        gc = compute_gc(seq)
        at = (counts["A"] + counts["T"]) / len(seq) * 100
        orfs = find_orfs(seq, min_length=300)

        print(f"{seq_id:<15} {len(seq):>12,} {gc:>8.2f} {at:>8.2f} {len(orfs):>6}")

        results.append({
            "sequence_id": seq_id,
            "length_bp": len(seq),
            "gc_percent": round(gc, 2),
            "at_percent": round(at, 2),
            "count_A": counts["A"],
            "count_T": counts["T"],
            "count_G": counts["G"],
            "count_C": counts["C"],
            "orf_count": len(orfs),
        })

    export_to_csv(results, output_path)


if __name__ == "__main__":
    main()
