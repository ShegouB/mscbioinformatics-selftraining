# Day 2 exercise — upgraded with real P. falciparum data
# File: ~/bioinformatics/week1/day2_exercise.py

genome_file = "project1/data/pfalciparum_3D7_genome.fna"

chromosomes = {}
current_chr = None
current_seq = []

with open(genome_file, "r") as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            # Save previous chromosome
            if current_chr:
                chromosomes[current_chr] = "".join(current_seq)
            # Start new chromosome
            current_chr = line.split()[0][1:]  # extract accession ID
            current_seq = []
        else:
            current_seq.append(line.upper())
    # Save last chromosome
    if current_chr:
        chromosomes[current_chr] = "".join(current_seq)

# Now analyse each chromosome
print(f"{'Chromosome':<15} {'Length (bp)':<15} {'GC%':<10} {'AT%':<10}")
print("-" * 50)

for chrom, seq in chromosomes.items():
    length = len(seq)
    counts = {"A": 0, "T": 0, "G": 0, "C": 0}
    for base in seq:
        if base in counts:
            counts[base] += 1
    gc = (counts["G"] + counts["C"]) / length * 100
    at = (counts["A"] + counts["T"]) / length * 100
    print(f"{chrom:<15} {length:<15} {gc:<10.2f} {at:<10.2f}")
