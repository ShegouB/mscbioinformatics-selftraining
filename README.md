# Week 1 — Bioinformatics Training

## Overview
This Week 1 workspace contains the first bioinformatics exercises for the MSc self-training program. The focus is on working with genomic FASTA data, using Linux command line tools, writing Python scripts to parse sequence files, and computing GC/AT content for the Plasmodium falciparum 3D7 reference genome.

## Contents
- `README_Week1_Day1_Day2.md` — detailed Day 1 and Day 2 summary, commands, and lessons learned.
- `day2_exercise.py` — Day 2 Python exercise for parsing the P. falciparum genome and computing GC/AT statistics per chromosome.
- `scripts/project1_gc_scanner.py` — extended GC-content scanner that parses FASTA, computes genome statistics, exports CSV, and creates a GC bar chart.
- `scripts/fasta_parser.py` — reusable FASTA parser with nucleotide counting, GC calculation, ORF detection, and CSV export.
- `scripts/bonus_codon_usage.py` — bonus codon usage bias analyzer for M. tuberculosis H37Rv.
- `data/pfalciparum_3D7_genome.fna` — P. falciparum 3D7 reference genome FASTA file used for analysis.
- `data/mtb_H37Rv_genome.fna` — Mycobacterium tuberculosis H37Rv genome FASTA file used by the bonus project.
- `mtb_dataset/` — local Mycobacterium tuberculosis dataset files.
- `ncbi_dataset.zip` — downloaded NCBI dataset archive.
- `results/` — generated result files for Week 1 analyses.

## Result files
- `results/gc_content_per_chromosome.txt` — GC and AT content results from `day2_exercise.py`.
- `results/project1_chromosomes.csv` — per-chromosome GC/AT statistics exported by `scripts/project1_gc_scanner.py`.
- `results/project1_top10_AT_windows.csv` — top AT-rich windows found by `scripts/project1_gc_scanner.py`.
- `results/project1_gc_chart1.png` — GC content bar chart created by `scripts/project1_gc_scanner.py`.
- `results/day3_genome_analysis.csv` — genome analysis output from `scripts/fasta_parser.py`.
- `results/bonus_codon_counts.csv` — codon counts exported by `scripts/bonus_codon_usage.py`.
- `results/bonus_rscu_scores.csv` — codon RSCU scores exported by `scripts/bonus_codon_usage.py`.
- `results/bonus_codon_usage_chart.png` — codon usage bias chart exported by `scripts/bonus_codon_usage.py`.

## Getting Started
- `data/` contains the input FASTA genome files used by the scripts.
- `results/` stores generated outputs such as CSV summaries and charts.
- Run scripts from the repository root so relative paths like `data/...` and `results/...` resolve correctly.
- If a result file is missing, re-run the corresponding script to regenerate it.

## Bonus Project
The bonus project performs codon usage bias analysis on the Mycobacterium tuberculosis H37Rv genome.
- `scripts/bonus_codon_usage.py` parses the M. tuberculosis FASTA genome, finds open reading frames (ORFs), counts codons, computes Relative Synonymous Codon Usage (RSCU), and plots preferred/avoided codons.
- `data/mtb_H37Rv_genome.fna` is the input genome used for the bonus codon usage analysis.
- Output files in `results/` include codon counts, RSCU scores, and a codon usage bias chart.

## How to run
1. Make sure Python 3 is installed.
2. Install required Python packages for the chart script:
   ```bash
   python3 -m pip install matplotlib
   ```
3. Run the Day 2 exercise:
   ```bash
   python3 day2_exercise.py
   ```
4. Run the extended scanner script:
   ```bash
   python3 scripts/project1_gc_scanner.py
   ```
5. Run the FASTA parser and genome analysis script:
   ```bash
   python3 scripts/fasta_parser.py
   ```

## Notes
- All scripts expect the P. falciparum genome file at `data/pfalciparum_3D7_genome.fna`.
- Use `README_Week1_Day1_Day2.md` for a full narrative of the Week 1 exercises and command history.
- The scripts demonstrate core bioinformatics workflows: FASTA parsing, nucleotide counting, GC/AT calculation, and result export.
