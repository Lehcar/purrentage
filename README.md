# Purrentage

*Parentage, but for cats.* Compare the whole-genome DNA of two cats on your own computer. These scripts help answer:

- **Are they related, and how closely?** They also show how inbred each cat is.
- **Do they carry any published disease variants?** This covers about 150 health variants, plus coat traits and predicted blood type.
- **Could they share a mother?** Mitochondrial DNA can rule this out, but can't prove it.

The project started with two rescue cats, Venus and Mars. Their own reports are kept private.

> **This is not a veterinary test.** Confirm anything that would affect a cat's care with a vet or a veterinary genetics lab, especially blood type before a transfusion.

## What you need

**DNA files for two cats, from whole-genome sequencing**

| File | Needed for | Requirements |
|---|---|---|
| gVCF (`.gvcf.gz`) and its index (`.tbi`) | Everything except step 3 | felCat9 genome, one cat per file, chromosomes named `1` to `19` (A1 to F2, then X) |
| Raw reads (`.fastq.gz`) | Step 3, and more reliable results in step 2 | Read pairs interleaved: read 1, then read 2, in the same file |

An ordinary VCF won't work, because it leaves out the places where a cat matches the reference. Results from marker-based tests, such as many consumer cat DNA kits, won't work either.

If your reads come as separate `_R1` and `_R2` files, interleave them first, for example with `seqtk mergepe R1.fastq.gz R2.fastq.gz | gzip > cat1.fastq.gz`.

**A Mac or Linux computer.** The scripts were tested on a Mac with 8 cores and 16 GB of memory, but not yet on Linux. Allow about 20 GB of free disk space for the full health check.

## Set up

1. Install the tools with [conda](https://docs.conda.io/):

   ```bash
   conda env create -f environment.yml
   conda activate cat-dna
   ```

2. Put your files in a folder named `dna/`, which git ignores.

3. Copy the example settings, then edit `cats.json` with your cats' names, sexes and file locations:

   ```bash
   cp cats.example.json cats.json
   ```

   - `fastq` is optional. Leave it out if you don't have raw reads.
   - `age_years` is optional, and only step 4 uses it. Knowing the age gap helps narrow down the relationship: for example, cats of the same age can't be parent and child. An estimate is fine, but leave it out if you're unsure, because a wrong age can skew the odds. If either age is missing, step 4 considers any gap of up to 6 years, with either cat being the older one.

## Check that it works

The test makes a small, made-up cat family with known answers, runs the tool on it, and compares the results. It uses no real cat's DNA and doesn't touch your `cats.json`.

```bash
tests/run_tests.sh quick   # relatedness only, no downloads, about 2 minutes
tests/run_tests.sh         # every step, about 5 minutes
```

The first full run also downloads the cat genome (about 800 MB) and builds an index, so it takes longer. Look for `ALL CHECKS PASSED` at the end. Each run gets its own folder, `output/test-DATE-TIME`, which you can delete afterwards.

## Run

Start with step 1. Steps 4 and 5 need its output; steps 2 and 3 can be run on their own.

| Command | What it does | Time |
|---|---|---|
| `scripts/1_relatedness.sh` | Measures shared DNA, inbreeding and overall similarity | About 3 minutes |
| `scripts/2_health.sh` | Checks published variants and about 70 heart and clotting genes | A few minutes, or 30 to 60 with raw reads |
| `scripts/3_mitochondria.sh` | Compares DNA inherited only from the mother | About 15 to 30 minutes |
| `scripts/4_simulate_relationship.sh` | Estimates the odds of each relationship in a small, inbred group | About 1 minute |
| `scripts/5_king.sh` | Cross-checks the relationship with [KING](https://www.kingrelatedness.com/) | A few minutes |

Results are saved in `output/`. Clear that folder before switching to different cats, because steps 2 and 3 reuse the reads they have already extracted.

**Options**
- `RAW=0 scripts/2_health.sh` skips the raw reads.
- `SAME_MT=1 scripts/4_simulate_relationship.sh` tells the simulation that step 3 found matching mitochondrial DNA.
- `MT_MATCH=0.12` changes the chance that two unrelated cats match. The default, 0.012, comes from comparing 133 complete cat mitochondrial genomes in GenBank. Use a higher value if your cats come from an area or breed where one maternal line is common.

## Reading the results

**Relatedness (`sharing.txt`).** "Share none" is the part of the genome where the cats have no inherited copy in common. When the parents aren't related, expect roughly:

| Relationship | Share none | Share both copies |
|---|---|---|
| Parent and child | 0% | 0% |
| Full siblings | 25% | 25% |
| Half siblings, or aunt/uncle and niece/nephew | 50% | 0% |
| Unrelated | 100% | 0% |

**Inbreeding blurs these categories.** Inbred relatives share more than the table suggests, and both the standard kinship score and KING's relationship labels can be wrong. Step 4 is meant for that case. It simulates millions of cat pairs and keeps the ones that look most like yours, under five different assumptions about how the group bred. Trust what the five agree on, treat the exact odds as a rough guide, and don't use them for cats from a large, mixed population.

**Health (`health.txt`)**
- **Clear** means that exact published variant is absent. It doesn't rule out the disease.
- **Found, 1 copy** often means a healthy carrier. Look up the variant on [OMIA](https://omia.org/) to see how it is inherited and how strong the evidence is.
- **Not tested** means there was too little data, or the change is too large for this method. `health_large_deletions.txt` shows read depth for some of the largest ones.

**Mitochondrial DNA (`mitochondria.txt`).** Clear differences rule out a shared mother. A match only shows a shared maternal line, which could also mean sisters, aunts or grandmothers.

## Privacy

Your cats' DNA stays on your computer. Step 2 downloads the cat genome, gene positions and published variant lists; step 3 downloads the genome if it isn't there yet. Neither uploads any of your data.

Git ignores `dna/`, `cats.json`, `output/`, `results/` and common DNA file types. Use `results/` for reports or saved output you want to keep private.

## What's in this repo

| Folder | Contents |
|---|---|
| `scripts/` | The five steps above, with their supporting code in `lib/` |
| `tests/` | The made-up cat family and the checks |
| `results/` | Your own reports and saved output (ignored by git, so not included) |

## Sources

- Genome and gene positions: [UCSC Genome Browser](https://genome.ucsc.edu/) (felCat9, and Fca126 for variant positions)
- Published variants: [OMIA, Online Mendelian Inheritance in Animals](https://omia.org/)
- Domestic cat recombination rates for each chromosome (~1.9 cM/Mb sex-averaged, ~2.51 cM/Mb female, ~1.47 cM/Mb male, ~0.85 cM/Mb on X outside the pseudoautosomal region): Li et al. (2016), *A High-Resolution SNP Array-Based Linkage Map Anchors a New Domestic Cat Draft Genome Assembly and Provides Detailed Patterns of Recombination*, *G3: Genes|Genomes|Genetics* 6(6):1607–1616 ([doi:10.1534/g3.116.028746](https://doi.org/10.1534/g3.116.028746)), consistent with the earlier microsatellite map of Menotti-Raymond et al. (2009), *Genomics* (4,370 cM autosomal total).

The scripts and reports were written with [Claude Code](https://claude.com/claude-code).

## License

The code is under the [MIT License](LICENSE). Data downloaded from UCSC and OMIA has its own terms.
