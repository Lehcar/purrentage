---
name: purrentage
description: Run Purrentage, this repo's tool for comparing the whole-genome DNA of two cats, and explain its results. Use when someone wants to know whether two cats are related and how closely, how inbred they are, whether they carry published disease variants, what their predicted blood type is, whether they could share a mother, or how a cat compares with the standard cat genome. Also use for setting up cats.json or Docker, making aligned reads, running the tests, or reading files in output/.
---

# Running Purrentage

`README.md` has the full instructions, and `docs/simulation.md` explains step 4. Read the relevant part before answering a detailed question. This file covers what to check, what order to work in, and how not to overstate the results.

## Ground rules

- **Never send results to anyone unless the user asks.** That includes vets, labs, email, messages, and posting or publishing them online.
- **DNA is private.** Never upload DNA files, reports or `cats.json`, or put a cat's or owner's details in a web search. Never commit `dna/`, `cats.json`, `output/`, `results/` or `reference/`. Don't use `git add -f` on them.
- **DNA files are hard to replace.** Never delete, move or overwrite anything in `dna/` unless asked.
- **This is not a veterinary test.** Suggest that the user confirms anything affecting care with a vet or a veterinary genetics lab, especially blood type before a transfusion.
- **Ask before starting `align_reads.sh`.** It takes hours, about 12 GB of memory and up to 200 GB of disk per cat.

## 1. Check the setup

1. **Tools.** Use whichever is available:
   - Docker: if `docker image ls purrentage` lists no image, run `docker compose build` once. Then put `docker compose run --rm purrentage` before each command. Pass options with `-e`, before the word `purrentage`: `docker compose run --rm -e SAME_MT=1 purrentage scripts/4_simulate_relationship.sh`.
   - conda: `conda env create -f environment.yml`, then `conda activate cat-dna`.
2. **Settings.** If there is no `cats.json`, copy `cats.example.json` and fill it in with the user. It needs exactly two cats. `sex` must be `F` or `M`. `age_years` is optional: use an estimate, but leave it out rather than guess.
3. **Files.** Look at what is in `dna/` to see which steps can run:

| The user has | Steps that work |
|---|---|
| gVCF and `.tbi` for both cats (felCat9, chromosomes named 1 to 19) | 1, 2, 4, 5 |
| Raw reads (`.fastq.gz`, read pairs interleaved) for both cats as well | 3, and a more reliable step 2 |
| Aligned reads (`.fca126.bam`, aligned to GCF_018350175.1) for a cat | 6, for that cat |

An ordinary VCF or a marker-based test (most consumer kits) won't work. A BAM aligned to felCat9 won't work for step 6.

If aligned reads are missing, tell the user where the file should go (`dna/`, next to the gVCF). They can ask the lab for it or run `scripts/align_reads.sh NAME`. Say clearly how long that takes. Everything except step 6 works without it.

## 2. Run it

`scripts/run_all.sh` runs everything the files allow. Or run single steps, starting with step 1:

| Command | Answers | Time |
|---|---|---|
| `scripts/1_relatedness.sh` | How much DNA they share, and how inbred each cat is | 3 minutes |
| `scripts/2_health.sh` | Published variants, blood type, coat, heart and clotting genes | Minutes, or 30 to 60 with raw reads |
| `scripts/3_mitochondria.sh` | Could they share a mother? | 15 to 30 minutes |
| `scripts/4_simulate_relationship.sh` | Odds of each relationship, for small inbred groups. Needs step 1 | 1 minute |
| `scripts/5_king.sh` | A cross-check. Needs step 1 | Minutes |
| `scripts/6_compare_to_standard.sh` | Each cat against the standard genome | About an hour per cat |

- **Run anything over a few minutes in the background**, and check its output rather than assuming it is working.
- **Don't run the heavy steps (2, 3, 6, aligning) at the same time.** Running out of memory makes them far slower.
- **A sleeping computer pauses the work.** Tell the user to keep it plugged in and awake, with a laptop's lid open. On a Mac without Docker, `caffeinate -i COMMAND` helps.
- **Steps 2, 3 and 6 reuse earlier work**, so they can be run again after an interruption. For different cats, use a new output folder, such as `CATS_OUTPUT=output/other-cats` (with `-e` in Docker), so old results aren't mixed in.
- **Set `SAME_MT=1` for step 4** only if step 3 found no differences. `run_all.sh` does this itself.
- `RAW=0` makes step 2 skip the raw reads.

### Settings for step 4

If the user knows something about the group the cats came from, turn it into these settings. Keep the default for anything they don't know, and never adjust one to get a preferred answer.

| Setting | Default | Allowed | What the user might say |
|---|---|---|---|
| `START_CATS` | `2-5` | 2 to 50, whole numbers | "It began with 3 cats" (only count unrelated ones) |
| `COLONY_SIZE` | `6-24` | 3 to 100, whole numbers. Must go higher than `START_CATS` | "Never more than 20 at once" |
| `LITTER_SIZE` | `1-4` | 0.1 to 10 | "Two or three kittens survived from each litter" (survivors, not births) |
| `YEARS_TO_SIMULATE` | `6-12` | 2 to 30, whole numbers. Must go higher than the cats' age gap | "They'd been breeding for about 10 years" |
| `DEATH_RATE` | `0.1` | 0 to 0.5, one number | "About a fifth died each year" is `0.2` |
| `MAX_AGE` | `10` | 5 to 25, one whole number | "None lived past 12" |
| `MIXED` | `0.8` | 0 to 1, one number | The highest share of litters with two fathers. `0` means one father each |
| `MT_MATCH` | `0.012` | 0 to 1, one number | Chance that unrelated cats have matching mitochondrial DNA. Only matters with `SAME_MT=1` |

- The first four take a range (`8-12`) or one number. For "about 10", use a range.
- **Earlier results are kept.** The newest is always `simulation.txt`. Step 4 renames the one before it by date and time, such as `simulation_20270115-093000.txt`, so there's no need to copy it. Tell the user where it is, and compare the two if they changed a setting.
- Example: `START_CATS=3 YEARS_TO_SIMULATE=8-12 scripts/4_simulate_relationship.sh`. With Docker, each setting needs its own `-e`: `docker compose run --rm -e START_CATS=3 -e YEARS_TO_SIMULATE=8-12 purrentage scripts/4_simulate_relationship.sh`.
- Tell the user which settings you used and what each one was based on.

If something looks broken, run `tests/run_tests.sh quick` (about 4 minutes, no downloads, no real cat's DNA). Look for `ALL CHECKS PASSED`.

## 3. Read the results

Results are in `output/`. Start with these files.

### `sharing.txt`: are they related?

Use the first block of results (`cutoffs opp>0.01`) and its summary line, which gives "share none", kinship and how inbred each cat is.

| Relationship, if the parents are unrelated | Share none | Share both copies |
|---|---|---|
| Parent and child | 0% | 0% |
| Full siblings | 25% | 25% |
| Half siblings, or aunt/uncle and niece/nephew | 50% | 0% |
| Unrelated | 100% | 0% |

- **Inbreeding breaks this table**, except for one rule: a parent and kitten share at least one copy everywhere, so "share none" stays near 0%. Clearly more than that, over many stretches, rules out parent and child.
- **Half siblings and aunt/uncle look almost the same.** DNA sharing alone often can't separate them. Say so.
- **Check the sexes.** On the `X het fraction` line, a male should be clearly lower than a female. If they don't match `cats.json`, the samples may be mislabelled. Stop and tell the user.

### `simulation.txt`: step 4's odds

- **Check that it applies first.** It is for cats that probably come from the same small, closed group, when step 1 shows inbreeding. It always gives an answer and has no "unrelated" result, so ignore it for cats from a large, mixed population.
- The main figure is **after DNA**, at the closest 0.02%.
- Give a range across the five breeding scenarios, not one number. Say when they disagree.
- The odds depend on assumed litter sizes, death rates and colony sizes. The split between same mother and same father is especially sensitive to them.
- The settings used are on the second line of the file. `SAME_MT` isn't listed there, so say whether you used it.

### `mitochondria.txt`

Differences rule out a shared mother. No differences means only a shared maternal line: it could be the same mother, or sisters, an aunt or a grandmother.

### `king.txt`

The standard KING score comes out too low for inbred cats, and its relationship labels can be wrong. Don't let it overrule steps 1 and 4.

### `health.txt`

- **Clear:** that exact published variant is absent. It doesn't rule out the disease.
- **Found, 2 copies, or in a male's only X:** the most important findings. Always mention these, even if the user asked about something else.
- **Found, 1 copy:** often a healthy carrier, but not always. For some variants, such as PKD1 (polycystic kidney disease), one copy can cause the disease.
- **Look up every finding you explain before you answer, even a well-known one. Don't rely on memory.**
  1. Find its row by the `c.` name: `grep -F 'c.9864C>A' reference/panel/omia_variants.tsv`. It gives the OMIA ID, breeds, evidence rating and PubMed IDs. "Not currently evaluated" means nobody has rated the evidence, so say so.
  2. Open the OMIA page. `OMIA:000807-9685` is at `https://omia.org/OMIA000807/9685/`. Check how it is inherited and what one or two copies do.
  3. Link the page in your answer. If you can't open it, say which parts are from memory.
  Look up only the variant or disease name. Never include the cat's or owner's details.
- **Not tested:** too little data, or the change is too large. Never report this as clear.
- `health_heart_clotting_*.txt` lists changes in heart and clotting genes. Most are harmless. Don't link one to a cat's illness without published evidence.

### `standard_NAME.txt`

The reference is one cat, not a healthy ideal. Changes "predicted to break genes" are computer guesses, and every cat has many. Don't present one as a diagnosis.

## 4. Tell the user

- Start with the answer and how sure it is, in plain words. Only give percentages the tool produced. If it has none for the question, say that instead of estimating your own.
- Explain a term the first time you use it.
- Separate what the DNA shows, what the simulation estimates, and what can't be known.
- Mention steps that were skipped, and why.
- Put any written report in `results/`, which git ignores. Don't change existing reports there unless asked.

## Changing the code

Run `tests/run_tests.sh quick` after a change, or `tests/run_tests.sh` for steps 2, 3 or 6. If the breeding rules in `scripts/lib/relationship_sim.c` change, update `docs/simulation.md` too.
