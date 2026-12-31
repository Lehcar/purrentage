# Purrentage

*Parentage, but for cats.* Compare the whole-genome DNA of two cats on your own computer. These scripts help answer:

- **Are they related, and how closely?** They also show how inbred each cat is.
- **Do they carry any published disease variants?** This covers about 150 health variants, plus coat traits and predicted blood type.
- **Could they share a mother?** Mitochondrial DNA can rule this out, but can't prove it.
- **How does each cat compare with the standard cat genome?** This includes inbreeding, changes predicted to break genes, and whether the cat is closely related to the reference cat.

The project started with two rescue cats, Venus and Mars. Their own reports are kept private.

> **This is not a veterinary test.** Confirm anything that would affect a cat's care with a vet or a veterinary genetics lab, especially blood type before a transfusion.

## What you need

**DNA files for two cats, from whole-genome sequencing**

| File | Needed for | Requirements |
|---|---|---|
| gVCF (`.gvcf.gz`) and its index (`.tbi`) | Steps 1, 2, 4 and 5 | felCat9 genome, one cat per file, chromosomes named `1` to `19` (A1 to F2, then X) |
| Raw reads (`.fastq.gz`) | Step 3, more reliable results in step 2, and making aligned reads | Read pairs interleaved: read 1, then read 2, in the same file |
| **Aligned reads** (`.fca126.bam`) and their index (`.csi` or `.bai`) | Step 6 | Aligned to the Fca126 genome (GCF_018350175.1), with NCBI chromosome names |

**Put the aligned reads in `dna/`, next to each cat's gVCF.** If you don't have them, you can [make them from the raw reads](#aligned-reads), but that takes hours. Everything except step 6 works without them.

An ordinary VCF won't work, because it leaves out the places where a cat matches the reference. Results from marker-based tests, such as many consumer cat DNA kits, won't work either.

If your reads come as separate `_R1` and `_R2` files, interleave them first, for example with `seqtk mergepe R1.fastq.gz R2.fastq.gz | gzip > cat1.fastq.gz`.

**A computer that can run Docker, or a Mac or Linux computer with conda.** It was tested on a Mac with 8 cores and 16 GB of memory, both directly and in Docker. Allow about 30 GB of free disk space, plus much more if you need to align reads. Docker needs at least 7.5 GB of memory, which is the default on a 16 GB Mac.

## Set up

1. Install the tools, either way:

   **Docker (easiest).** Install [Docker Desktop](https://docs.docker.com/get-started/get-docker/), then run this in the project folder:

   ```bash
   docker compose build
   ```

   Put `docker compose run --rm purrentage` in front of every command in this README, for example:

   ```bash
   docker compose run --rm purrentage scripts/1_relatedness.sh
   ```

   Docker shares the project folder, so your files stay where they are and results appear in `output/` as usual. Your DNA is never copied into the Docker image.

   **conda.** This is a little faster, and better for aligning reads because it can use all of your memory:

   ```bash
   conda env create -f environment.yml
   conda activate cat-dna
   ```

2. Put your files in a folder named `dna/`, which git ignores. For example:

   ```
   dna/cat1/cat1.gvcf.gz
   dna/cat1/cat1.gvcf.gz.tbi
   dna/cat1/cat1.fastq.gz          raw reads (optional)
   dna/cat1/cat1.fca126.bam        aligned reads (optional, for step 6)
   dna/cat1/cat1.fca126.bam.csi
   ```

3. Copy the example settings, then edit `cats.json` with your cats' names, sexes and file locations:

   ```bash
   cp cats.example.json cats.json
   ```

   - `fastq` is optional. Leave it out if you don't have raw reads.
   - `aligned` is optional. It's only needed if the aligned reads aren't named after the gVCF, as in the example above.
   - `age_years` is optional, and only step 4 uses it. Knowing the age gap helps narrow down the relationship: for example, cats of the same age can't be parent and child. An estimate is fine, but leave it out if you're unsure, because a wrong age can skew the odds. If either age is missing, step 4 considers any gap of up to 6 years, with either cat being the older one.

## Aligned reads

Step 6 needs each cat's reads matched to the standard cat genome. Labs often provide this as a BAM file, but check which genome they used: it must be **GCF_018350175.1** (F.catus_Fca126_mat1.0). A BAM aligned to felCat9 won't work.

If you only have raw reads, this makes the file and saves it next to the gVCF:

```bash
scripts/align_reads.sh          # both cats
scripts/align_reads.sh Cat1     # or just one
```

> **Warning: this takes a very long time.** Expect several hours per cat, and often an overnight run. Two real cats (28 and 43 reads per spot) took at least 2 to 3 hours each on an 8-core Mac, and much longer when memory ran short.

- **Memory:** about 12 GB. Docker Desktop often allows less, so raise it under **Settings > Resources > Memory**, or use conda for this step. The script checks first and tells you if there isn't enough.
- **Disk:** up to 200 GB free per cat while it runs. The finished file is about 35 to 45 GB.
- **Keep the computer plugged in and awake.** On a Mac, `caffeinate -i scripts/align_reads.sh` does this if you use conda.
- **You only do it once.** If it's interrupted, run the same command again and it carries on from the last finished piece.

## Check that it works

The test makes a small, made-up cat family with known answers, runs the tool on it, and compares the results. It uses no real cat's DNA and doesn't touch your `cats.json`.

```bash
tests/run_tests.sh quick   # no downloads, about 4 minutes
tests/run_tests.sh         # every step, about 10 minutes
```

The first full run also downloads the cat genome (about 800 MB) and builds an index, so it takes longer. Look for `ALL CHECKS PASSED` and no `FAIL` lines. Each run gets its own folder, `output/test-DATE-TIME`, which you can delete afterwards.

## Run

To run everything your files allow:

```bash
scripts/run_all.sh
```

It tells you at the start if aligned reads are missing, and skips step 6 for those cats. With raw and aligned reads for two cats, allow several hours.

You can also run one step at a time. Start with step 1. Steps 4 and 5 need its output; the others can be run on their own.

| Command | What it does | Time |
|---|---|---|
| `scripts/1_relatedness.sh` | Measures shared DNA, inbreeding and overall similarity | About 3 minutes |
| `scripts/2_health.sh` | Checks published variants and about 70 heart and clotting genes | A few minutes, or 30 to 60 with raw reads |
| `scripts/3_mitochondria.sh` | Compares DNA inherited only from the mother | About 15 to 30 minutes |
| `scripts/4_simulate_relationship.sh` | Estimates the odds of each relationship in a small, inbred group. See [when to use it](#when-to-use-the-simulation-step-4) | About 1 minute |
| `scripts/5_king.sh` | Cross-checks the relationship with [KING](https://www.kingrelatedness.com/) | A few minutes |
| `scripts/6_compare_to_standard.sh` | Compares each cat with the standard cat genome. Needs [aligned reads](#aligned-reads) | About an hour per cat |

Results are saved in `output/`. Clear that folder before switching to different cats, because steps 2, 3 and 6 reuse work they have already done.

**Options**
- `RAW=0 scripts/2_health.sh` skips the raw reads.
- `SAME_MT=1 scripts/4_simulate_relationship.sh` tells the simulation that step 3 found matching mitochondrial DNA.
- `MT_MATCH=0.12` changes the chance that two unrelated cats match. The default, 0.012, comes from comparing 133 complete cat mitochondrial genomes in GenBank. Use a higher value if your cats come from an area or breed where one maternal line is common.
- `MIXED=0.8` is the highest share of litters with two fathers. This is the default, and it covers both rural and crowded urban cats. Use a lower number for fewer, or `0` to give every litter one father.
- Step 4 also lets you describe the colony, if you know something about it. These are the defaults:

  | Setting | Default | Meaning |
  |---|---|---|
  | `START_CATS` | `2-5` | Unrelated cats the group started with |
  | `COLONY_SIZE` | `6-24` | Max cats living there at once |
  | `LITTER_SIZE` | `1-4` | Average kittens per litter that survive |
  | `DEATH_RATE` | `0.1` | Chance that a cat dies each year |
  | `YEARS_TO_SIMULATE` | `6-12` | How long the group has been breeding |
  | `MAX_AGE` | `10` | Age no cat lives past |

  For example, `START_CATS=3 COLONY_SIZE=20-40 scripts/4_simulate_relationship.sh`. With Docker, put `-e` before each one: `docker compose run --rm -e START_CATS=3 -e COLONY_SIZE=20-40 purrentage scripts/4_simulate_relationship.sh`. [More about these settings](docs/simulation.md#changing-the-assumptions).

### Run it with Claude

This repo includes a skill that teaches [Claude Code](https://claude.com/claude-code) how to run the tool and explain the results. Open Claude Code in the project folder and ask, for example, "Are my two cats related?", or type `/purrentage`.

The scripts still run on your computer, but Claude reads the results to explain them, so whatever it reads is sent to Anthropic.

## Reading the results

**Relatedness (`sharing.txt`).** "Share none" is the part of the genome where the cats have no inherited copy in common. When the parents aren't related, expect roughly:

| Relationship | Share none | Share both copies |
|---|---|---|
| Parent and child | 0% | 0% |
| Full siblings | 25% | 25% |
| Half siblings, or aunt/uncle and niece/nephew | 50% | 0% |
| Unrelated | 100% | 0% |

**Inbreeding blurs these categories.** Inbred relatives share more than the table suggests, and both the standard kinship score and KING's relationship labels can be wrong. Step 4 is meant for that case: see [when to use it](#when-to-use-the-simulation-step-4).

**Health (`health.txt`)**
- **Clear** means that exact published variant is absent. It doesn't rule out the disease.
- **Found, 1 copy** often means a healthy carrier. Look up the variant on [OMIA](https://omia.org/) to see how it is inherited and how strong the evidence is.
- **Not tested** means there was too little data, or the change is too large for this method. `health_large_deletions.txt` shows read depth for some of the largest ones.

**Mitochondrial DNA (`mitochondria.txt`).** Clear differences rule out a shared mother. A match only shows a shared maternal line, which could also mean sisters, aunts or grandmothers.

**Standard genome (`standard_NAME.txt`)**
- **The reference is one cat, not a healthy ideal.** Most differences are harmless, and sometimes the reference has the unusual version.
- **Inbreeding** is the share of the genome where both copies are the same. The kitten of a brother and sister averages 25%.
- **Changes predicted to break genes** are computer guesses. Every cat has many of them. Don't treat one as a diagnosis.
- **Related to the reference cat?** can show a close relative, but not the exact relationship.

### When to use the simulation (step 4)

Run step 1 first, then look at `sharing.txt`. It shows how inbred each cat is and how much they share.

| Run it when | Skip it, or ignore its odds, when |
|---|---|
| The cats probably come from the same small, closed group, such as a feral colony, a hoarding case or a barn | The cats come from a large, mixed population, or from separate groups |
| Step 1 shows inbreeding in one or both cats | Neither cat is inbred, and their sharing clearly fits a row in the relatedness table above |
| Their sharing falls between two rows in that table, or fits more than one | "Share none" is close to 100%, so they look unrelated |

**It always gives an answer, even when it doesn't apply.** It assumes both cats were born in the same small colony, and has no separate result for "unrelated". `run_all.sh` runs it for every pair, so check this table before using its odds.

There is no exact inbreeding cutoff. If you're unsure, run it (it takes about a minute) and see whether its five breeding scenarios agree. Trust what they agree on, and treat the exact odds as a rough guide.

**For a suspected parent and kitten, step 1 is usually enough.** They share at least one copy everywhere, so "share none" should be about 0%, even if they are inbred. Clearly more than that, spread over many stretches, rules it out. Run step 4 only if the figure is very low but not quite 0%, because very inbred full siblings can look similar. To tell which cat is the parent, use their ages. Step 3 can rule out a mother, but not a father.

It works better with more information: add both cats' ages to `cats.json` if you know them, and set `SAME_MT=1` if step 3 found a match (`run_all.sh` does that for you).

[How the simulation works](docs/simulation.md) explains the method, its assumptions and how accurate it is.

## Privacy

Your cats' DNA stays on your computer. Step 2 downloads the cat genome, gene positions and published variant lists; steps 3 and 6 download genomes if they aren't there yet. None of them uploads your data. If you [use Claude](#run-it-with-claude), the results it reads are sent to Anthropic.

Git ignores `dna/`, `cats.json`, `output/`, `results/` and common DNA file types. Use `results/` for reports or saved output you want to keep private.

## What's in this repo

| Folder | Contents |
|---|---|
| `scripts/` | The six steps above, `run_all.sh` and `align_reads.sh`, with their supporting code in `lib/` |
| `tests/` | The made-up cats and the checks |
| `Dockerfile`, `compose.yaml` | The Docker setup |
| `results/` | Your own reports and saved output (ignored by git, so not included) |
| `.claude/skills/purrentage/` | Instructions for Claude Code |
| `docs/` | [How the simulation works](docs/simulation.md) |

## Sources

- Genome and gene positions: [UCSC Genome Browser](https://genome.ucsc.edu/) (felCat9, and Fca126 for variant positions)
- Standard genome and its genes: [NCBI, GCF_018350175.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_018350175.1/) (Fca126)
- Published variants: [OMIA, Online Mendelian Inheritance in Animals](https://omia.org/)
- Domestic cat recombination rates for each chromosome (~1.9 cM/Mb sex-averaged, ~2.51 cM/Mb female, ~1.47 cM/Mb male, ~0.85 cM/Mb on X outside the pseudoautosomal region): Li et al. (2016), *A High-Resolution SNP Array-Based Linkage Map Anchors a New Domestic Cat Draft Genome Assembly and Provides Detailed Patterns of Recombination*, *G3: Genes|Genomes|Genetics* 6(6):1607–1616 ([doi:10.1534/g3.116.028746](https://doi.org/10.1534/g3.116.028746)), consistent with the earlier microsatellite map of Menotti-Raymond et al. (2009), *Genomics* (4,370 cM autosomal total).
- How often litters have more than one father (0–22% rural, 70–83% urban): Say, Pontier and Natoli (1999), *High variation in multiple paternity of domestic cats (Felis catus L.) in relation to environmental conditions*, *Proceedings of the Royal Society B* 266(1433):2071–2074 ([doi:10.1098/rspb.1999.0889](https://doi.org/10.1098/rspb.1999.0889)).

The scripts and reports were written with [Claude Code](https://claude.com/claude-code).

## License

The code is under the [MIT License](LICENSE). Data downloaded from UCSC and OMIA has its own terms.
