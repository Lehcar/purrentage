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
sys.exit(bool(bad))
