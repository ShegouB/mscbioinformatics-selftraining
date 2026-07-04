# Project #1 — Malaria Genome GC-Content Scanner
**Author:** Boris Djagou  
**Date:** July 4, 2026  
**Program:** MSc Bioinformatics Self-Training · Igbega X · Cotonou, Bénin

## Problem Solved
Researchers studying *Plasmodium falciparum* need rapid GC% profiling
of gene sets to identify genomic islands and AT-rich regions linked to virulence.

## Data
- **Organism:** *Plasmodium falciparum* 3D7 (reference strain)
- **Source:** NCBI RefSeq — GCF_000002765.6
- **Genome size:** 23,892,622 bp across 14 chromosomes

## Results
| Metric | Value |
|---|---|
| Chromosomes analysed | 14 |
| Average GC content | 19.50% |
| Average AT content | 80.50% |
| Most AT-rich window | Chr 4 pos 640,000–650,000 → 87.95% AT |
| Most AT-rich chromosome | Chr 14 → 81.56% AT |

## Key Finding
The most AT-rich 10kb windows concentrate near subtelomeric regions,
where *P. falciparum* virulence genes (*var* genes encoding PfEMP1) cluster.
This extreme AT-richness contributes to antigenic variation and immune evasion.

## Output Files
- `project1_chromosomes.csv` — GC/AT stats per chromosome
- `project1_top10_AT_windows.csv` — top 10 most AT-rich 10kb windows
- `project1_gc_chart.png` — bar chart of GC% and chromosome sizes

## Tools
Python 3 · matplotlib · no external bioinformatics libraries
