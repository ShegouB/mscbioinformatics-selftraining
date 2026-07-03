# scripts/project1_gc_scanner.py
# Author: Boris Djagou
# Date: July 4, 2026
# Project #1 — Malaria Genome GC-Content Scanner
# Description: Parse P. falciparum 3D7 genome, compute GC% per chromosome,
#              detect top 10 AT-rich regions, export CSV + bar chart

import csv
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches


# ── STEP 1: PARSE FASTA ─────────────────────────────────────────────────────

def parse_fasta(filepath):
    """Parse a multi-FASTA file. Returns {seq_id: sequence}."""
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


# ── STEP 2: COMPUTE GC / AT ─────────────────────────────────────────────────

def compute_stats(sequence):
    """Return dict with nucleotide counts, GC%, AT%."""
    counts = {"A": 0, "T": 0, "G": 0, "C": 0, "N": 0}
    for base in sequence:
        if base in counts:
            counts[base] += 1
    total = len(sequence)
    gc = (counts["G"] + counts["C"]) / total * 100
    at = (counts["A"] + counts["T"]) / total * 100
    return {"counts": counts, "gc": round(gc, 2),
            "at": round(at, 2), "length": total}


# ── STEP 3: FIND TOP 10 AT-RICH WINDOWS ─────────────────────────────────────

def find_top_at_windows(sequence, seq_id, window=10000, top_n=10):
    """Slide a window across the sequence and find top AT-rich regions."""
    results = []
    for i in range(0, len(sequence) - window, window):
        segment = sequence[i:i + window]
        a = segment.count("A")
        t = segment.count("T")
        at_pct = (a + t) / window * 100
        results.append({
            "chr": seq_id,
            "start": i,
            "end": i + window,
            "at_percent": round(at_pct, 2),
            "gc_percent": round(100 - at_pct, 2),
        })
    # Return top N most AT-rich windows
    results.sort(key=lambda x: x["at_percent"], reverse=True)
    return results[:top_n]


# ── STEP 4: EXPORT CSV ───────────────────────────────────────────────────────

def export_csv(data, filepath, fieldnames):
    """Export a list of dicts to CSV."""
    with open(filepath, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(data)
    print(f"  Saved: {filepath}")


# ── STEP 5: BAR CHART ────────────────────────────────────────────────────────

def plot_gc_barchart(results, output_path):
    """Generate a bar chart of GC% per chromosome."""
    # Short chromosome labels
    labels = [f"Chr {i+1}" for i in range(len(results))]
    gc_vals = [r["gc_percent"] for r in results]
    at_vals = [r["at_percent"] for r in results]
    lengths = [r["length_bp"] for r in results]

    # Color by GC% (lower = more red, higher = more teal)
    colors = ["#E63946" if g < 19.5 else "#0D9488" for g in gc_vals]

    fig, axes = plt.subplots(2, 1, figsize=(14, 10))
    fig.patch.set_facecolor("#0D1B2A")

    # ── Plot 1: GC% per chromosome ──
    ax1 = axes[0]
    ax1.set_facecolor("#1E293B")
    bars = ax1.bar(labels, gc_vals, color=colors, edgecolor="#0D1B2A", width=0.65)

    # Add value labels on bars
    for bar, val in zip(bars, gc_vals):
        ax1.text(bar.get_x() + bar.get_width() / 2,
                 bar.get_height() + 0.1,
                 f"{val}%", ha="center", va="bottom",
                 fontsize=9, color="white", fontweight="bold")

    # Reference line at genome average
    avg_gc = sum(gc_vals) / len(gc_vals)
    ax1.axhline(avg_gc, color="#F59E0B", linestyle="--",
                linewidth=1.2, label=f"Genome avg GC: {avg_gc:.2f}%")

    ax1.set_ylim(17, 22)
    ax1.set_ylabel("GC Content (%)", color="white", fontsize=11)
    ax1.set_title("Plasmodium falciparum 3D7 — GC Content per Chromosome",
                  color="white", fontsize=13, fontweight="bold", pad=12)
    ax1.tick_params(colors="white")
    ax1.spines["bottom"].set_color("#475569")
    ax1.spines["left"].set_color("#475569")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(facecolor="#1E293B", labelcolor="white", fontsize=9)

    # Highlight most AT-rich chromosomes
    min_gc = min(gc_vals)
    for bar, val in zip(bars, gc_vals):
        if val == min_gc:
            bar.set_edgecolor("#F59E0B")
            bar.set_linewidth(2.5)

    # ── Plot 2: Chromosome lengths ──
    ax2 = axes[1]
    ax2.set_facecolor("#1E293B")
    length_mb = [l / 1_000_000 for l in lengths]
    bars2 = ax2.bar(labels, length_mb, color="#0EA5E9",
                    edgecolor="#0D1B2A", width=0.65, alpha=0.85)

    for bar, val in zip(bars2, length_mb):
        ax2.text(bar.get_x() + bar.get_width() / 2,
                 bar.get_height() + 0.02,
                 f"{val:.2f}", ha="center", va="bottom",
                 fontsize=8, color="white")

    ax2.set_ylabel("Chromosome Length (Mb)", color="white", fontsize=11)
    ax2.set_title("Chromosome Sizes",
                  color="white", fontsize=13, fontweight="bold", pad=12)
    ax2.tick_params(colors="white")
    ax2.spines["bottom"].set_color("#475569")
    ax2.spines["left"].set_color("#475569")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Legend patches
    teal_patch = mpatches.Patch(color="#0D9488", label="GC ≥ 19.5%")
    red_patch  = mpatches.Patch(color="#E63946", label="GC < 19.5% (AT-rich)")
    ax1.legend(handles=[teal_patch, red_patch] +
               ax1.get_legend_handles_labels()[0],
               facecolor="#1E293B", labelcolor="white", fontsize=9)

    plt.tight_layout(pad=2.5)
    plt.savefig(output_path, dpi=150,
                bbox_inches="tight", facecolor="#0D1B2A")
    print(f"  Saved: {output_path}")
    plt.close()


# ── MAIN ─────────────────────────────────────────────────────────────────────

def main():
    genome_path  = "data/pfalciparum_3D7_genome.fna"
    csv_chr      = "results/project1_chromosomes.csv"
    csv_at       = "results/project1_top10_AT_windows.csv"
    chart_path   = "results/project1_gc_chart1.png"

    print("\n PROJECT #1 — Malaria Genome GC-Content Scanner")
    print("=" * 55)

    # Parse
    print("\n[1/4] Parsing FASTA...")
    sequences = parse_fasta(genome_path)
    print(f"      Found {len(sequences)} chromosomes")

    # Analyse per chromosome
    print("\n[2/4] Computing GC/AT stats...")
    chr_results = []
    all_at_windows = []

    print(f"\n  {'ID':<15} {'Length (bp)':>12} {'GC%':>7} {'AT%':>7}")
    print("  " + "-" * 45)

    for seq_id, seq in sequences.items():
        stats = compute_stats(seq)
        chr_label = f"Chromosome {list(sequences.keys()).index(seq_id)+1}"

        print(f"  {seq_id:<15} {stats['length']:>12,} "
              f"{stats['gc']:>7.2f} {stats['at']:>7.2f}")

        chr_results.append({
            "sequence_id":  seq_id,
            "chromosome":   chr_label,
            "length_bp":    stats["length"],
            "gc_percent":   stats["gc"],
            "at_percent":   stats["at"],
            "count_A":      stats["counts"]["A"],
            "count_T":      stats["counts"]["T"],
            "count_G":      stats["counts"]["G"],
            "count_C":      stats["counts"]["C"],
        })

        # Find top AT-rich windows for this chromosome
        windows = find_top_at_windows(seq, seq_id, window=10000, top_n=10)
        all_at_windows.extend(windows)

    # Keep global top 10 AT-rich windows
    all_at_windows.sort(key=lambda x: x["at_percent"], reverse=True)
    top10 = all_at_windows[:10]

    print("\n  Top 10 most AT-rich 10kb windows:")
    print(f"  {'Chr':<15} {'Start':>10} {'End':>12} {'AT%':>8}")
    print("  " + "-" * 48)
    for w in top10:
        print(f"  {w['chr']:<15} {w['start']:>10,} "
              f"{w['end']:>12,} {w['at_percent']:>8.2f}%")

    # Export CSVs
    print("\n[3/4] Exporting CSV files...")
    export_csv(chr_results, csv_chr,
               ["sequence_id", "chromosome", "length_bp",
                "gc_percent", "at_percent",
                "count_A", "count_T", "count_G", "count_C"])
    export_csv(top10, csv_at,
               ["chr", "start", "end", "at_percent", "gc_percent"])

    # Plot
    print("\n[4/4] Generating bar chart...")
    plot_gc_barchart(chr_results, chart_path)

    print("\n Project #1 complete!")
    print(f"   CSV  → {csv_chr}")
    print(f"   CSV  → {csv_at}")
    print(f"   Plot → {chart_path}")
    print("=" * 55)


if __name__ == "__main__":
    main()
