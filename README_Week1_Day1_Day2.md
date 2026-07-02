# 🧬 Week 1 — Day 1 & 2 Summary
## MSc Bioinformatics Self-Training Program · Igbega X
**Boris Djagou · Cotonou, Bénin · July 1–2, 2026**

---

## 📅 Day 1 — Wednesday July 1, 2026

### Topic: Linux CLI + NCBI FTP + Genome Download

#### What you learned
- Linux terminal navigation (filesystem, bash commands)
- How NCBI FTP is structured for genomic data
- How to download a reference genome without logging in
- The `wget` command as the standard tool for bioinformatics data retrieval

#### Key concepts
| Concept | Explanation |
|---|---|
| NCBI FTP | Public server hosting all reference genomes — anonymous access |
| RefSeq | NCBI's curated, non-redundant reference sequence database |
| FASTA format | Text format for biological sequences — `>header` then sequence |
| .fna.gz | Compressed nucleotide FASTA file — gunzip to decompress |
| `>` in FASTA | Every line starting with `>` is a sequence header (chromosome name) |

#### Commands used

```bash
# 1. Attempted FTP login (incorrect — website account does not work here)
ftp ftp.ncbi.nlm.nih.gov
# Name: anonymous  ← correct login
# Password: (press Enter or type your email)

# 2. Correct method — download with wget (no login required)
wget ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/protozoa/Plasmodium_falciparum/reference/GCF_000002765.6/GCF_000002765.6_GCA_000002765_genomic.fna.gz

# 3. NCBI Datasets CLI (modern replacement for FTP)
curl -o datasets 'https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets'
chmod +x datasets
./datasets download genome accession GCF_000002765.6 --include genome
unzip ncbi_dataset.zip

# 4. Verify the download — list sequences in FASTA
grep "^>" ncbi_dataset/data/GCF_000002765.6/GCF_000002765.6_GCA_000002765_genomic.fna

# 5. Count sequences (chromosomes)
grep -c "^>" ncbi_dataset/data/GCF_000002765.6/GCF_000002765.6_GCA_000002765_genomic.fna

# 6. Set up project folder structure
mkdir -p ~/bioinformatics/week1/project1/data
mkdir -p ~/bioinformatics/week1/project1/scripts
mkdir -p ~/bioinformatics/week1/project1/results

# 7. Move genome to project folder
cp ncbi_dataset/data/GCF_000002765.6/GCF_000002765.6_GCA_000002765_genomic.fna \
   ~/bioinformatics/week1/project1/data/pfalciparum_3D7_genome.fna

# 8. Initialize GitHub repository
cd ~/bioinformatics/week1
git init
echo "# Project 1 — Malaria Genome GC-Content Scanner" > README.md
echo "data/*.fna" > .gitignore
git add README.md .gitignore
git commit -m "init: project 1 structure"
```

#### Result
```
Downloaded: Plasmodium falciparum 3D7 reference genome
File: pfalciparum_3D7_genome.fna
Sequences: 14 chromosomes (NC_004325.2 → NC_037283.1)
```

#### Lesson learned
> NCBI FTP anonymous login uses `anonymous` as username — NOT your website account.
> Always prefer `wget` or `datasets` CLI over interactive FTP for bioinformatics downloads.

---

## 📅 Day 2 — Thursday July 2, 2026

### Topic: Python — Data Types, Lists, Dicts, Loops + Real Genomic Analysis

#### What you learned
- Python core structures applied to biological data
- How DNA sequences are stored and processed as strings
- How to parse a multi-FASTA file line by line
- How to compute GC content — a fundamental genomics metric

#### Key concepts
| Concept | Explanation |
|---|---|
| Dictionary (dict) | `{"A": 0, "T": 0, "G": 0, "C": 0}` — perfect for nucleotide counting |
| `str.startswith()` | Used to detect FASTA header lines starting with `>` |
| `str.strip()` | Removes newline characters `\n` from each line |
| `str.upper()` | Standardizes sequence to uppercase before counting |
| GC content | `(G + C) / total_bases × 100` — key genome quality metric |
| AT-richness | P. falciparum is ~80% AT — most AT-rich eukaryote genome known |

#### Script: `day2_exercise.py`

```python
# Day 2 exercise — GC content per chromosome from real P. falciparum data
# Author: Boris Djagou
# Date: July 2, 2026

genome_file = "project1/data/pfalciparum_3D7_genome.fna"

chromosomes = {}
current_chr = None
current_seq = []

# Parse the multi-FASTA file
with open(genome_file, "r") as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            # Save previous chromosome before starting new one
            if current_chr:
                chromosomes[current_chr] = "".join(current_seq)
            # Extract accession ID from header
            current_chr = line.split()[0][1:]
            current_seq = []
        else:
            current_seq.append(line.upper())
    # Save the last chromosome
    if current_chr:
        chromosomes[current_chr] = "".join(current_seq)

# Analyse and print results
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
```

#### Commands used

```bash
# 1. Fix file path error (wrong path → correct path)
sed -i 's|ncbi_dataset/data/.../genomic.fna|project1/data/pfalciparum_3D7_genome.fna|' day2_exercise.py

# 2. Run the script
python3 day2_exercise.py

# 3. Save results to file
python3 day2_exercise.py > project1/results/gc_content_per_chromosome.txt

# 4. View saved results
cat project1/results/gc_content_per_chromosome.txt

# 5. Commit progress to GitHub
git add day2_exercise.py project1/results/gc_content_per_chromosome.txt
git commit -m "day2: GC content analysis of P. falciparum 3D7 - 14 chromosomes"
git push
```

#### Result

```
Chromosome      Length (bp)     GC%        AT%
--------------------------------------------------
NC_004325.2     640851          20.50      79.50
NC_037280.1     947102          19.75      80.25
NC_000521.4     1067971         20.06      79.94
NC_004318.2     1200490         20.51      79.49
NC_004326.2     1343557         19.33      80.67
NC_004327.3     1418242         19.79      80.21
NC_004328.3     1445207         19.85      80.15
NC_004329.3     1472805         19.57      80.43
NC_004330.2     1541735         19.02      80.98
NC_037281.1     1687656         19.64      80.36
NC_037282.1     2038340         18.99      81.01
NC_037284.1     2271494         19.30      80.70
NC_004331.3     2925236         18.95      81.05
NC_037283.1     3291936         18.44      81.56
```

#### Biological interpretation
| Finding | Meaning |
|---|---|
| Average GC = 19.5% | P. falciparum is one of the most AT-rich eukaryote genomes known |
| Chr 1 smallest (640 kb) | Chromosomes increase in size from 1 to 14 |
| Chr 14 largest (3.29 Mb) | Contains the densest concentration of var genes (antigenic variation) |
| GC decreases as size increases | Larger chromosomes have more subtelomeric AT-rich repetitive regions |

#### Lesson learned
> Always check your file paths before running a script.
> `FileNotFoundError` is the most common beginner error — verify with `ls` first.

---

## 📁 Project Folder Structure (end of Day 2)

```
~/bioinformatics/week1/
├── day2_exercise.py
└── project1/
    ├── data/
    │   └── pfalciparum_3D7_genome.fna      ← 23 MB genome
    ├── scripts/
    ├── results/
    │   └── gc_content_per_chromosome.txt   ← your first result
    └── README.md
```

---

## ✅ Progress Tracker

| Day | Topic | Status |
|---|---|---|
| Day 1 — Jul 1 | Linux CLI + NCBI FTP + genome download | ✅ Done |
| Day 2 — Jul 2 | Python dicts/loops + GC content analysis | ✅ Done |
| Day 3 — Jul 3 | Python functions + file I/O + FASTA parser from scratch | ⏳ Tomorrow |
| Day 4 — Jul 4 | BioPython: SeqIO, Seq objects, reading GenBank | ⏳ |
| Day 5 — Jul 5 | Genome databases: NCBI, UniProt, Entrez API | ⏳ |
| **Saturday Jul 5** | **PROJECT #1 — Malaria Genome GC-Content Scanner** | 📦 |

---

## 🔗 Resources Used

| Resource | URL |
|---|---|
| NCBI Datasets CLI | https://www.ncbi.nlm.nih.gov/datasets/docs/v2/ |
| P. falciparum genome | GCF_000002765.6 on NCBI |
| PlasmoDB | https://plasmodb.org |
| Rosalind problems | https://rosalind.info (solve DNA, RNA, GC today) |
| Python docs | https://docs.python.org/3/ |

---

*Igbega X Bioinformatics Group · Cotonou, Bénin · 2026*
