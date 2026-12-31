"""Does step 4 recognise simulated pairs whose relationship is known? Mostly inbred pairs, unlike the made-up family.
Usage: check_simulation.py RELATIONSHIP_SIM WORK_DIR [SECONDS] [MODE]"""
import math, os, subprocess, sys
from collections import defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts", "lib"))
import relationship_summary as rs
SIM, W = sys.argv[1:3]; SECS = sys.argv[3] if len(sys.argv) > 3 else "30"; MODE = sys.argv[4] if len(sys.argv) > 4 else "0"
N = 300; bad = 0
sim = lambda target, seed, secs: [SIM, target, "F", "M", str(seed), secs, "4", "4", MODE]
truth, stats = zip(*(l.split(" ", 1) for l in subprocess.run(sim(f"sample:{N}", 99, "0"), capture_output=True, text=True, check=True).stdout.splitlines()))
open(W + "/known_pairs.txt", "w").writelines(s + "\n" for s in stats)
files = [f"{W}/known.{i}" for i in range(6)]
ps = [subprocess.Popen(sim(W + "/known_pairs.txt", i + 1, SECS), stdout=open(f, "w")) for i, f in enumerate(files)]
if any(p.wait() for p in ps): sys.exit("relationship_sim failed")
total, eligible, pairs = rs.load(files); Z = sum(total.values()); right = score = prior = 0; claims = defaultdict(list)
for t, r in enumerate(truth):
    c, _, _ = rs.closest(pairs[t], eligible, rs.KEEP[0]); z = sum(c.values())
    p = {k: (c[k] + .5 * total[k] / Z) / (z + .5) for k in total}; best = max(p, key=p.get)
    right += best == r; score += math.log(p[r]); prior += math.log(max(total[r], 1) / Z); claims[p[best] >= .8].append((p[best], best == r))
def check(name, ok, detail):
    global bad; bad += not ok; print(("PASS  " if ok else "FAIL  ") + f"simulation: {name}  ({detail})")
guess = max(truth.count(r) for r in set(truth)) / N
check("picks the true relationship of inbred pairs", right / N > .62, f"{right / N:.0%} right; always guessing the commonest gives {guess:.0%}")
check("better odds than knowing nothing", score / N > prior / N + .6, f"log score {score / N:.2f}, without DNA {prior / N:.2f}")
for sure, x in sorted(claims.items()):
    said, was = sum(a for a, _ in x) / len(x), sum(b for _, b in x) / len(x)
    check(f"is right as often as it claims, when {'confident' if sure else 'unsure'}", abs(said - was) < 3 * math.sqrt(.25 / len(x)) , f"claims {said:.0%}, right {was:.0%} of {len(x)}")
# cats born to one mother in the same year are littermates, so they are half siblings only if the litter had two fathers
def litter(mixed):
    out = subprocess.run([SIM, "sample:5000", "F", "M", "5", "0", "0", "0", "0", "0", "0.012", mixed], capture_output=True, text=True, check=True).stdout.split()
    return out.count("half_sibling_same_mother"), out.count("full_sibling")
one, two = litter("0"), litter("0.8")
check("litters have two fathers only when allowed", one[0] == 0 and one[1] > 0 and two[0] > 0, f"half-sibling littermates: {one[0]} with MIXED=0, {two[0]} of {sum(two)} with 0.8")
# the colony settings: MIXED START_CATS COLONY_SIZE LITTER_SIZE DEATH_RATE YEARS_TO_SIMULATE MAX_AGE
def colony(*x, target="sample:400", mode="0"):
    return subprocess.run([SIM, target, "F", "M", "5", "0", "0", "4", mode, "0", "0.012", *x], capture_output=True, text=True)
usual = ["0.8", "2-5", "6-24", "1-4", "0.1", "6-12", "10"]; base = colony().stdout
check("the documented colony settings are the defaults", base and colony(*usual).stdout == base, " ".join(usual))
for i, name, new in ((1, "START_CATS", "8"), (2, "COLONY_SIZE", "30-40"), (3, "LITTER_SIZE", "2.5"), (4, "DEATH_RATE", "0.3"), (5, "YEARS_TO_SIMULATE", "15-20"), (6, "MAX_AGE", "15")):
    out = colony(*usual[:i], new, *usual[i + 1:]).stdout; check(f"{name} can be changed", out and out != base, f"{usual[i]} to {new}")
wrong = [(1, "5-2"), (1, "1"), (1, "2.5"), (2, "abc"), (2, "2-5x"), (3, "0"), (4, "0.9"), (4, "0.1-0.2"), (0, "2"), (1, "30"), (5, "40"), (6, "5-10"), (6, "9.5")]
passed = [w for i, w in wrong if colony(*usual[:i], w, *usual[i + 1:], target=W + "/known_pairs.txt", mode="-1").returncode != 2]
check("wrong colony settings are refused", not passed, f"accepted: {passed}" if passed else f"{len(wrong)} tried")
sys.exit(bool(bad))
