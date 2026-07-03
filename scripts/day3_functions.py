# scripts/day3_functions.py

def count_nucleotides(sequence):
    """Count each nucleotide in a DNA sequence.
    Returns a dictionary with counts of A, T, G, C.
    """
    counts = {"A": 0, "T": 0, "G": 0, "C": 0}
    for base in sequence.upper():
        if base in counts:
            counts[base] += 1
    return counts


def compute_gc(sequence):
    """Compute GC content as a percentage."""
    counts = count_nucleotides(sequence)
    total = sum(counts.values())
    if total == 0:
        return 0.0
    return (counts["G"] + counts["C"]) / total * 100


def find_orfs(sequence, min_length=100):
    """Find all Open Reading Frames starting with ATG and ending with stop codon.
    Stop codons: TAA, TAG, TGA.
    Returns list of (start, end, length) tuples.
    """
    stop_codons = {"TAA", "TAG", "TGA"}
    orfs = []
    seq = sequence.upper()
    i = 0
    while i < len(seq) - 2:
        if seq[i:i+3] == "ATG":
            # Found start codon — search for stop codon
            for j in range(i + 3, len(seq) - 2, 3):
                codon = seq[j:j+3]
                if codon in stop_codons:
                    orf_length = j + 3 - i
                    if orf_length >= min_length:
                        orfs.append((i, j + 3, orf_length))
                    break
        i += 1
    return orfs


# Test your functions
if __name__ == "__main__":
    test_seq = "ATGCGATAGCTAGCTAGCTAGATGCGATCGATCGATCGATCGATCGATCGATCGTAA"
    print("Counts:", count_nucleotides(test_seq))
    print("GC%:", round(compute_gc(test_seq), 2))
    print("ORFs found:", len(find_orfs(test_seq, min_length=10)))
