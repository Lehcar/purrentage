# How the simulation works

Step 4 (`scripts/4_simulate_relationship.sh`) estimates how two cats are related when they come from a small, inbred group.

In such a group, the usual rules break down. Inbred half siblings can share as much DNA as ordinary full siblings, so there is no fixed table to look the answer up in. Instead, step 4:

1. **Breeds** many thousands of made-up cat colonies, passing DNA from parents to kittens.
2. **Measures** how much DNA each pair of simulated cats shares, the same way step 1 measures your cats.
3. **Keeps** the simulated pairs that look most like your two cats.
4. **Counts** how those pairs are really related. Those counts are the odds.

This approach is called *approximate Bayesian computation*. The code is in [`relationship_sim.c`](../scripts/lib/relationship_sim.c) (steps 1 to 3) and [`relationship_summary.py`](../scripts/lib/relationship_summary.py) (steps 3 and 4).

> **The colony rules below are assumptions, not measurements.** Litter size, death rate, colony size and the number of starting cats were chosen as plausible values. They were not fitted to a real colony, and the odds depend on them. See [Assumptions](#assumptions) and [Caveats](#caveats).

## The colony

Each simulated colony draws its own settings at random. You can [change them](#changing-the-assumptions):

| Setting | Range |
|---|---|
| Starting cats | 2 to 5, always including a male and a female, all unrelated and not inbred |
| Length | 6 to 12 years |
| Room | 6 to 24 living cats |
| Average litter size | 1 to 4 kittens (2.5 on average across colonies) |
| Litters where the mother mates with two males | 0% to 80% |

### What happens each year

1. **An outside male may join**, in one of the five scenarios only.
2. **Deaths.** Every cat has a 10% chance of dying, whatever its age. Any cat that reaches 10 years old dies.
3. **Check for parents.** Cats can breed from age 1. If there is no adult male or no adult female, the colony stops there.
4. **Births.** Each adult female has at most one litter, with one or [two fathers](#litters-with-two-fathers). Its size is the colony's average, rounded up or down at random. Births stop when the colony is full, so a litter may be cut short or not happen at all.

Each kitten has an equal chance of being male or female.

### Five ways of breeding

Nobody usually knows how a real group bred, so step 4 runs five scenarios and reports each one separately:

| Scenario | Who the mother mates with first |
|---|---|
| Random fathers | Any adult male, picked at random for each litter |
| A new dominant male each year | The same male for every litter that year |
| One long-term dominant male | The same male for every litter until he dies |
| Random fathers, and an unrelated male sometimes joins | Any adult male. A new, unrelated 2-year-old male joins in about 3 years out of 10 |
| Random fathers, avoiding close relatives | Any adult male who is not the female's parent, son, or full or half brother, if there is one |

### Litters with two fathers

Female cats can have kittens by several males in one litter. **The rate** is the share of litters where the mother mates with two males. Each colony draws its own rate at random, from 0% to 80%.

That range comes from a DNA study of 312 kittens and their mothers in two real populations ([Say et al., 1999](https://doi.org/10.1098/rspb.1999.0889)):

| Population | Litters with more than one father |
|---|---|
| Rural (234 cats per km²) | 0–22% |
| Crowded urban (2,091 cats per km²) | 70–83% |

Nobody usually knows which is closer to the group your cats came from, so the simulation covers both.

- **Who the second father is:** picked at random from the other suitable males. If there isn't one, the litter has one father.
- **Which kittens are his:** each kitten has an equal chance of either father.
- **Dominant males:** the rate applies in all five scenarios, so a dominant male fathers most kittens rather than all of them.

**The match with the study isn't exact.** The study counted litters shown to have several fathers. The simulation's rate counts litters where the mother mated with two males, and small litters can still end up with one father by chance: a litter of two does so half the time. Simulated colonies therefore have fewer true two-father litters than their rate suggests.

`MIXED` sets the highest rate. The default is `MIXED=0.8`. Lower it if you think few litters had two fathers, or use `MIXED=0` to give every litter one father.

## Births and deaths per year

These are results of the rules above, not settings. They are averages over about 25,000 colonies per scenario:

| Per colony, per year | Closed colony (four scenarios) | Unrelated male sometimes joins |
|---|---|---|
| Kittens born | 2.5 | 2.3 |
| Cats that die | 1.3 | 1.4 |
| Cats that join | 0 | 0.3 |
| **Net growth** (births and arrivals, minus deaths) | **+1.2** | **+1.2** |
| Living cats at the end of the year, after deaths and births | 13 | 13 |
| Kittens per adult female | 0.48 | 0.46 |

**The average hides a growth phase.** Colonies grow quickly and then fill up. After that, births mostly replace deaths. For random fathers:

| Year | Kittens born | Deaths | Living cats at year end |
|---|---|---|---|
| 1 | 3.4 | 0.4 | 6.6 |
| 2 | 4.6 | 0.7 | 11.0 |
| 3 | 3.3 | 1.1 | 13.3 |
| 4 | 2.2 | 1.3 | 14.3 |
| 6 | 1.6 | 1.5 | 14.9 |
| 9 | 1.5 | 1.5 | 15.2 |
| 10 | 2.7 | 2.8 | 15.1 |

Deaths jump in year 10 because the surviving starting cats all reach the age limit together. That frees up room, so births rise too.

About 15% of colonies stop early because they run out of adult males or adult females. Those colonies count only for the years they ran.

### How this compares with real cats

[Nutter et al. (2004)](https://doi.org/10.2460/javma.2004.225.1399) studied free-roaming cats, including managed feral colonies:

| | Real cats | Simulation |
|---|---|---|
| Litters per female per year | 1.4 on average | At most 1 |
| Kittens per litter | Median 3, range 1 to 6 | 2.5 on average before the room limit, 1.9 after it |
| Kittens dead or missing before 6 months | 75% | No extra kitten deaths; 10% a year at every age |

The simulation has far fewer births, but its kittens survive much more often. Its "births" are best read as **kittens that live long enough to matter to the family tree**. As a rough check, the published figures give about 1 surviving kitten per female per year (1.4 × 3 × 25%). The simulation allows up to 2.5 on average when there is room, and gives about 0.5 once the room limit is included.

### Is it conservative?

For births, yes. For inbreeding, not necessarily:

- **Raises inbreeding:** colonies start with only 2 to 5 cats, and four of the five scenarios never let a new cat in.
- **Lowers inbreeding:** the starting cats are assumed to be unrelated and not inbred, which may not be true of a real group.

By the end, living cats average about 10% to 17% inbred, depending on the scenario. For comparison, the kitten of a brother and sister is 25%.

## How much inbred DNA is typical?

"Inbred DNA" here means stretches where a cat's two copies are the same because both came from one shared ancestor.

| The cat's parents are | Expected average | Usual range for one cat | Where the range comes from |
|---|---|---|---|
| Unrelated | 0% in theory, about 2% measured | 0% to 11% | **Real cats:** 150 strays in Germany |
| Half siblings | 12.5% | About 6% to 20% | **Simulation**, not real cats |
| Full siblings | 25% | About 18% to 33% | **Simulation**, not real cats |

> **What these numbers are based on**
> - **The 0%, 12.5% and 25% averages are genetic theory**, not simulation results or human data. They follow from each parent passing on a random half of its DNA ([Wright, 1922](https://doi.org/10.1086/279872)), which works the same way in cats, people and other mammals. They assume the siblings' own parents were unrelated and not inbred.
> - **The unrelated range was measured in real cats** ([Zhang et al., 2022](https://doi.org/10.1038/s41598-022-22155-7)). It is the lowest and highest of 150 strays. Their parents weren't known, so a few may have had related parents.
> - **The half and full sibling ranges are simulated.** They cover the middle 95% of 4,000 made-up kittens per row, using the published cat recombination map. We found no study that measured this in cats whose parents were known to be siblings.

**Only compare percentages measured the same way.** Studies of ordinary, non-pedigree cats give very different averages, largely because they count different things:

| Study | Average | What it counts |
|---|---|---|
| [Zhang et al., 2022](https://doi.org/10.1038/s41598-022-22155-7), German strays | 2% | Mostly longer stretches, 4 Mb on average |
| [Irving McGrath et al., 2021](https://doi.org/10.3390/genes12101619), UK domestic shorthairs | About 12% | Also very old, short stretches |
| [Nieto-Blázquez et al., 2024](https://doi.org/10.1371/journal.pone.0308724), domestic cats | 21% | Stretches as short as 0.1 Mb |

Step 1 counts whole 1 Mb windows with almost no differences between a cat's two copies. It misses most shorter stretches, but isn't identical to any of these methods.

**A percentage doesn't tell you who the parents were.** The ranges overlap, so a cat at 19% could have half siblings or full siblings as parents. In a group that has been inbred for generations, smaller amounts also add up, and a cat can reach 25% without its parents being siblings. This isn't rare even outside closed colonies: the UK study found signs of recent inbreeding in 19% of 840 non-pedigree cats.

## The DNA

- **Genome.** The 18 ordinary chromosomes and X are cut into 5 million base (5 Mb) blocks, 460 of them on the ordinary chromosomes.
- **Tracking ancestry.** Each starting cat's two copies of every block get their own label. If two cats carry the same label, they inherited that block from the same ancestor.
- **Inheritance.** A parent passes on one copy of each chromosome, switching between its two copies at random points. The switching rate follows the published cat map for each chromosome ([Li et al., 2016](https://doi.org/10.1534/g3.116.028746)), and is higher in mothers than in fathers.
- **X chromosome.** Fathers pass their single X whole to daughters. Sons get their X from their mother.
- **Mitochondrial DNA.** Kittens get their mother's. Two unrelated starting cats match by chance 1.2% of the time by default (`MT_MATCH`).

## Comparing with your cats

### Which pairs count

Every simulated pair must fit what is known about your cats:

- **Sex:** the same as your two cats.
- **Age gap:** the same as yours if both ages are in `cats.json`. Otherwise, any gap up to 6 years either way.
- **Born in the colony:** starting cats and males that joined are left out.
- **Mitochondrial DNA:** if you set `SAME_MT=1`, only pairs that match.

### What is compared

| Measurement | What it captures |
|---|---|
| 12 fractions of the genome | Whether each cat is inbred there, and whether they share 0, 1 or 2 copies |
| 5 segment counts | How many separate stretches the sharing and inbreeding fall into. A few long stretches point to closer or more recent shared ancestors than many short ones |
| X match | For a male and a female: how much of his X matches one of hers |

These are combined into one distance: a Hellinger distance on the fractions, so rare but telling patterns still count, plus the segment counts and X match at lower weight.

### From pairs to odds

The closest 0.02% of pairs are kept (at least 200), and closer pairs count for more. The odds are the share of that weighted count for each relationship. A wider 0.1% cut is shown as well.

Each line of the output has three figures:

| Figure | Meaning |
|---|---|
| **Before DNA** | How common the relationship is among simulated pairs of the right sex and age gap |
| **After DNA** | The estimated odds. This is the main result |
| **If all equally likely beforehand** | What the DNA says if you ignore how common each relationship is in these colonies |

**When to trust it.** Be cautious if the five scenarios disagree, if the 0.02% and 0.1% cuts disagree, or if "distance up to" is much larger in one scenario, because then few simulated cats looked like yours.

## Relationship names

If a pair is related in more than one way, which is common in inbred groups, it gets the first name that fits in this order: parent and child, full siblings, half siblings (same mother), half siblings (same father), grandparent, full aunt or uncle, half aunt or uncle, other. "Half siblings" can therefore include cats whose other parents are also closely related.

## How well it works

[`tests/check_simulation.py`](../tests/check_simulation.py) hides the true relationship of 300 simulated pairs and asks step 4 to work it out:

| Scenario | Right answer ranked first | Always guessing the most common |
|---|---|---|
| Random fathers | 80% | 32% |
| A new dominant male each year | 78% | 36% |
| One long-term dominant male | 80% | 25% |
| An unrelated male sometimes joins | 80% | 34% |
| Avoiding close relatives | 70% | 27% |

When it claimed at least 80% confidence, it was right 93% to 97% of the time. When less sure, it was right about as often as it claimed, or somewhat more often: with random fathers, it claimed 58% and was right 68% of the time.

These tests used a female and a male with a 4-year age gap. They also used colonies bred by the same rules, so they show the method works **if the assumptions hold**. They can't show that the assumptions fit a real group. The standard test run checks only the random fathers scenario.

## Assumptions

Some rules come from published research. Others are plausible values chosen for this tool, with no study behind the exact numbers.

| Assumption | Basis |
|---|---|
| Kittens inherit DNA in long stretches, at cat-specific rates that differ between mothers and fathers | **Published, in cats:** [Li et al., 2016](https://doi.org/10.1534/g3.116.028746) |
| 0% to 80% of litters have a mother who mated with two males | **Published range, in cats:** [Say et al., 1999](https://doi.org/10.1098/rspb.1999.0889). Drawing evenly from the range is our choice |
| Unrelated cats have matching mitochondrial DNA 1.2% of the time | **Measured for this tool** from 133 complete cat sequences in GenBank. Your area or breed may differ |
| Males and females are born equally often | Standard genetics |
| 2 to 5 starting cats, room for 6 to 24 cats | **Our choice.** [You can change these](#changing-the-assumptions) |
| Colonies run for 6 to 12 years | **Our choice.** [You can change this](#changing-the-assumptions) |
| 1 to 4 kittens per litter on average, at most one litter a year | **Our choice.** Meant to count kittens that survive: see [how this compares with real cats](#how-this-compares-with-real-cats). [You can change the litter size](#changing-the-assumptions) |
| 10% of cats die each year, and none live past 10 | **Our choice.** [You can change both](#changing-the-assumptions) |
| Cats breed from age 1 and are equally fertile until they die | **Our choice** |
| Starting cats, and males that join, are unrelated and not inbred | **Our choice.** Often untrue of real groups |
| The five ways of breeding, including how often an outside male joins | **Our choice**, to cover different possibilities |

## Caveats

**About the method**

- **The odds are estimates, not proof.** Comparing explanations through summary figures, as this does, can favor the wrong one. [Robert et al. (2011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3174657) advise treating such results as exploratory.
- **It hasn't been tested on real cats with a known family tree.** The [accuracy figures](#how-well-it-works) come from simulated cats that follow the same rules, so real accuracy could be lower.
- **It always gives an answer.** It assumes both cats were born in the same small colony, and has no result for "unrelated".
- **The odds shift with the assumptions.** In one test, allowing colonies to run for up to 20 years instead of 12 moved the odds of half siblings by up to about 7 percentage points.
- **They also shift between runs.** Expect a few points of difference even with the same settings. Don't read much into small gaps.

**About the colonies**

- **Only for small, inbred groups.** Don't use it for cats from a large, mixed population.
- **One closed history.** It can't represent cats from two separate groups, or starting cats that were already related.
- **Simplified lives.** There are no seasons, no extra kitten deaths, no litters with three or more fathers and no higher risk for older cats. When room runs out, older females get their litters first.

**About the DNA**

- **Simulated DNA is perfect.** Real sequencing has errors and gaps, which the simulation doesn't copy.
- **Fine detail is lost.** DNA is tracked in 5 Mb blocks, so shorter shared stretches are missed.
- **Reshuffling is simplified.** Each switch between a parent's two copies happens independently. In real animals, one switch makes another nearby less likely.

**About your cats**

- **A wrong age or sex gives wrong odds**, because only simulated pairs that match them are counted.
- **Other relatives' DNA would help more than more simulation.** DNA from a parent or littermate can settle what two cats alone can't.

## Changing the assumptions

You can change these when you run step 4. The defaults are used for anything you leave out:

| Setting | Default | Allowed | Meaning |
|---|---|---|---|
| `START_CATS` | `2-5` | Whole numbers, 2 to 50 | Unrelated cats the colony starts with |
| `COLONY_SIZE` | `6-24` | Whole numbers, 3 to 100 | Most living cats it can hold |
| `LITTER_SIZE` | `1-4` | 0.1 to 10 | Average kittens per litter |
| `DEATH_RATE` | `0.1` | 0 to 0.5, one number | Chance that each cat dies in a year |
| `YEARS_TO_SIMULATE` | `6-12` | Whole numbers, 2 to 30 | How many years the colony breeds |
| `MAX_AGE` | `10` | Whole number, 5 to 25 | Age at which every cat dies |
| `MIXED` | `0.8` | 0 to 1, one number | Highest share of litters with two fathers |
| `MT_MATCH` | `0.012` | 0 to 1, one number | Chance that two unrelated cats have matching mitochondrial DNA |

```bash
START_CATS=3 COLONY_SIZE=20-40 scripts/4_simulate_relationship.sh
```

- **Ranges:** with `2-5`, each colony draws its own value from the range. A single number, such as `3`, gives every colony the same value. Use a range unless you really know the value, so the odds reflect what you're unsure about.
- **`COLONY_SIZE` must go higher than `START_CATS`**, or there's no room for kittens.
- **`YEARS_TO_SIMULATE` must go higher than your cats' age gap**, or no simulated pair could match them.
- **`LITTER_SIZE` means kittens that survive**, because the simulation has no extra kitten deaths. See [how this compares with real cats](#how-this-compares-with-real-cats).
- **The settings used are saved** at the top of `simulation.txt`.
- **The figures in this document use the defaults.** Births, inbreeding and accuracy will differ with other settings.

To see how much your answer depends on a guess, run step 4 with a low and a high value and compare the odds. The newest result is always `simulation.txt`. Earlier ones are kept beside it, named by date and time, such as `simulation_20270115-093000.txt`.

The other rules, such as breeding from age 1 and at most one litter a year, are in the main loop of [`relationship_sim.c`](../scripts/lib/relationship_sim.c). If you change the code, run `tests/run_tests.sh quick` and update the figures in this document.
