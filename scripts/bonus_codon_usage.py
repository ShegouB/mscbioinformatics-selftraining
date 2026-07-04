# scripts/bonus_codon_usage.py
# Author: Boris Djagou
# Date: July 4, 2026
# Bonus Project — Codon Usage Bias Analyzer for M. tuberculosis H37Rv

import csv
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from collections import defaultdict


# ── GENETIC CODE ─────────────────────────────────────────────────────────────

GENETIC_CODE = {
    "TTT": "Phe", "TTC": "Phe", "TTA": "Leu", "TTG": "Leu",
    "CTT": "Leu", "CTC": "Leu", "CTA": "Leu", "CTG": "Leu",
    "ATT": "Ile", "ATC": "Ile", "ATA": "Ile", "ATG": "Met",
    "GTT": "Val", "GTC": "Val", "GTA": "Val", "GTG": "Val",
    "TCT": "Ser", "TCC": "Ser", "TCA": "Ser", "TCG": "Ser",
    "CCT": "Pro", "CCC": "Pro", "CCA": "Pro", "CCG": "Pro",
    "ACT": "Thr", "ACC": "Thr", "ACA": "Thr", "ACG": "Thr",
    "GCT": "Ala", "GCC": "Ala", "GCA": "Ala", "GCG": "Ala",
    "TAT": "Tyr", "TAC": "Tyr", "TAA": "Stop","TAG": "Stop",
    "CAT": "His", "CAC": "His", "CAA": "Gln", "CAG": "Gln",
    "AAT": "Asn", "AAC": "Asn", "AAA": "Lys", "AAG": "Lys",
    "GAT": "Asp", "GAC": "Asp", "GAA": "Glu", "GAG": "Glu",
    "TGT": "Cys", "TGC": "Cys", "TGA": "Stop","TGG": "Trp",
    "CGT": "Arg", "CGC": "Arg", "CGA": "Arg", "CGG": "Arg",
    "AGT": "Ser", "AGC": "Ser", "AGA": "Arg", "AGG": "Arg",
    "GGT": "Gly", "GGC": "Gly", "GGA": "Gly", "GGG": "Gly",
}


# ── STEP 1: PARSE FASTA ──────────────────────────────────────────────────────

def parse_fasta(filepath):
    """Parse FASTA file. Returns {seq_id: sequence}."""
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
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line.upper())
        if current_id:
            sequences[current_id] = "".join(current_seq)
    return sequences


# ── STEP 2: FIND ORFs ────────────────────────────────────────────────────────

def find_orfs(sequence, min_length=300):
    """Find all ORFs (ATG to stop codon) of minimum length."""
    stop_codons = {"TAA", "TAG", "TGA"}
    orfs = []
    for i in range(len(sequence) - 2):
        if sequence[i:i+3] == "ATG":
            for j in range(i + 3, len(sequence) - 2, 3):
                codon = sequence[j:j+3]
                if codon in stop_codons:
                    length = j + 3 - i
                    if length >= min_length:
                        orfs.append(sequence[i:j+3])
                    break
    return orfs


# ── STEP 3: COUNT CODONS ─────────────────────────────────────────────────────

def count_codons(orf_list):
    """Count all codon occurrences across all ORFs."""
    codon_counts = defaultdict(int)
    for orf in orf_list:
        for i in range(0, len(orf) - 2, 3):
            codon = orf[i:i+3]
            if len(codon) == 3 and codon in GENETIC_CODE:
                codon_counts[codon] += 1
    return dict(codon_counts)


# ── STEP 4: COMPUTE RSCU ─────────────────────────────────────────────────────

def compute_rscu(codon_counts):
    """Compute Relative Synonymous Codon Usage (RSCU).
    RSCU = observed / expected if all synonymous codons used equally.
    RSCU > 1 = preferred codon. RSCU < 1 = avoided codon.
    """
    # Group codons by amino acid
    aa_codons = defaultdict(list)
    for codon, aa in GENETIC_CODE.items():
        if aa != "Stop":
            aa_codons[aa].append(codon)

    rscu = {}
    for aa, codons in aa_codons.items():
        total = sum(codon_counts.get(c, 0) for c in codons)
        n = len(codons)
        if total == 0:
            continue
        for codon in codons:
            observed = codon_counts.get(codon, 0)
            expected = total / n
            rscu[codon] = round(observed / expected, 3) if expected > 0 else 0

    return rscu


# ── STEP 5: EXPORT CSV ───────────────────────────────────────────────────────

def export_csv(data, filepath, fieldnames):
    """Export list of dicts to CSV."""
    with open(filepath, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(data)
    print(f"  Saved: {filepath}")


# ── STEP 6: PLOT ─────────────────────────────────────────────────────────────

def plot_codon_usage(rscu, codon_counts, output_path):
    """Plot top 20 preferred and top 20 avoided codons by RSCU."""
    # Build rows — exclude stop codons
    rows = []
    for codon, score in rscu.items():
        aa = GENETIC_CODE.get(codon, "?")
        if aa == "Stop":
            continue
        rows.append({
            "codon": codon,
            "aa": aa,
            "rscu": score,
            "count": codon_counts.get(codon, 0),
            "label": f"{codon}\n({aa})"
        })

    # Sort by RSCU
    rows.sort(key=lambda x: x["rscu"], reverse=True)
    top20_preferred = rows[:20]
    top20_avoided   = sorted(rows, key=lambda x: x["rscu"])[:20]

    fig, axes = plt.subplots(1, 2, figsize=(16, 7))
    fig.patch.set_facecolor("#0D1B2A")
    fig.suptitle(
        "Mycobacterium tuberculosis H37Rv — Codon Usage Bias (RSCU)",
        color="white", fontsize=14, fontweight="bold", y=1.01
    )

    for ax, data, title, color in [
        (axes[0], top20_preferred, "Top 20 Preferred Codons (RSCU > 1)", "#0D9488"),
        (axes[1], top20_avoided,   "Top 20 Avoided Codons (RSCU < 1)",   "#E63946"),
    ]:
        ax.set_facecolor("#1E293B")
        labels = [r["label"] for r in data]
        values = [r["rscu"]  for r in data]

        bars = ax.barh(labels, values, color=color, edgecolor="#0D1B2A",
                       height=0.65)

        # Value labels
        for bar, val in zip(bars, values):
            ax.text(val + 0.02, bar.get_y() + bar.get_height() / 2,
                    f"{val:.2f}", va="center", fontsize=8,
                    color="white", fontweight="bold")

        # Reference line at RSCU = 1
        ax.axvline(1.0, color="#F59E0B", linestyle="--",
                   linewidth=1.2, label="RSCU = 1 (no bias)")

        ax.set_xlabel("RSCU Score", color="white", fontsize=10)
        ax.set_title(title, color="white", fontsize=11,
                     fontweight="bold", pad=10)
        ax.tick_params(colors="white", labelsize=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#475569")
        ax.spines["bottom"].set_color("#475569")
        ax.legend(facecolor="#1E293B", labelcolor="white", fontsize=8)
        ax.invert_yaxis()

    plt.tight_layout(pad=2.0)
    plt.savefig(output_path, dpi=150,
                bbox_inches="tight", facecolor="#0D1B2A")
    print(f"  Saved: {output_path}")
    plt.close()


# ── MAIN ─────────────────────────────────────────────────────────────────────

def main():
    genome_path = "data/mtb_H37Rv_genome.fna"
    csv_codons  = "results/bonus_codon_counts.csv"
    csv_rscu    = "results/bonus_rscu_scores.csv"
    chart_path  = "results/bonus_codon_usage_chart.png"

    print("\n🦠 BONUS PROJECT — Codon Usage Bias · M. tuberculosis H37Rv")
    print("=" * 58)

    # 1. Parse
    print("\n[1/5] Parsing genome...")
    sequences = parse_fasta(genome_path)
    seq_id = list(sequences.keys())[0]
    seq    = sequences[seq_id]
    print(f"      Genome: {seq_id} — {len(seq):,} bp")

    # 2. Find ORFs
    print("\n[2/5] Finding ORFs (min 300 bp)...")
    orfs = find_orfs(seq, min_length=300)
    print(f"      Found {len(orfs):,} candidate ORFs")

    # 3. Count codons
    print("\n[3/5] Counting codons across all ORFs...")
    codon_counts = count_codons(orfs)
    total_codons = sum(codon_counts.values())
    print(f"      Total codons counted: {total_codons:,}")

    # 4. Compute RSCU
    print("\n[4/5] Computing RSCU scores...")
    rscu = compute_rscu(codon_counts)

    # Print top 10 preferred and top 10 avoided
    sorted_rscu = sorted(rscu.items(), key=lambda x: x[1], reverse=True)
    print("\n  Top 10 PREFERRED codons (RSCU > 1 = used more than expected):")
    print(f"  {'Codon':<8} {'Amino Acid':<12} {'RSCU':>6} {'Count':>8}")
    print("  " + "-" * 38)
    for codon, score in sorted_rscu[:10]:
        aa    = GENETIC_CODE.get(codon, "?")
        count = codon_counts.get(codon, 0)
        print(f"  {codon:<8} {aa:<12} {score:>6.3f} {count:>8,}")

    print("\n  Top 10 AVOIDED codons (RSCU < 1 = used less than expected):")
    print(f"  {'Codon':<8} {'Amino Acid':<12} {'RSCU':>6} {'Count':>8}")
    print("  " + "-" * 38)
    for codon, score in sorted(rscu.items(), key=lambda x: x[1])[:10]:
        aa    = GENETIC_CODE.get(codon, "?")
        count = codon_counts.get(codon, 0)
        print(f"  {codon:<8} {aa:<12} {score:>6.3f} {count:>8,}")

    # Export CSVs
    print("\n[5/5] Exporting results...")
    codon_rows = [
        {"codon": c, "amino_acid": GENETIC_CODE.get(c,"?"),
         "count": codon_counts.get(c, 0)}
        for c in sorted(GENETIC_CODE.keys())
        if GENETIC_CODE.get(c) != "Stop"
    ]
    export_csv(codon_rows, csv_codons,
               ["codon", "amino_acid", "count"])

    rscu_rows = [
        {"codon": c, "amino_acid": GENETIC_CODE.get(c,"?"),
         "rscu": rscu.get(c, 0),
         "count": codon_counts.get(c, 0)}
        for c in sorted(rscu.keys())
    ]
    export_csv(rscu_rows, csv_rscu,
               ["codon", "amino_acid", "rscu", "count"])

    # Plot
    plot_codon_usage(rscu, codon_counts, chart_path)

    print("\n✅ Bonus Project complete!")
    print(f"   CSV   → {csv_codons}")
    print(f"   CSV   → {csv_rscu}")
    print(f"   Chart → {chart_path}")
    print("=" * 58)


if __name__ == "__main__":
    main()
