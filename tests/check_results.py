"""Compare the tool's answers for the made-up family with the known truth. Usage: check_results.py DIR quick|full"""
import json, os, re, subprocess, sys
D, full = sys.argv[1], sys.argv[2] == "full"; T = json.load(open(D + "/truth.json")); bad = 0
read = lambda *p: open(os.path.join(D, *p)).read()
def check(name, ok, detail=""):
    global bad; bad += not ok; print(("PASS  " if ok else "FAIL  ") + name + (f"  ({detail})" if detail else ""))
near = lambda a, b, tol: abs(a - b) <= tol

for k, (s0, s1, s2) in T["sharing"].items():
    o = list(map(float, read(k, "relatedness/observed.txt").split())); got = [sum(o[i:12:3]) for i in range(3)]
    check(f"{k}: share none / one / both copies", all(near(g, t, .04) for g, t in zip(got, (s0, s1, s2))),
          " / ".join(f"{g:.0%}" for g in got) + "; truth " + " / ".join(f"{t:.0%}" for t in (s0, s1, s2)))
    check(f"{k}: not inbred", sum(o[3:12]) < .01, f"{sum(o[3:12]):.1%} of windows")
    check(f"{k}: X chromosome match", near(o[12], T["x_match"][k], .06), f"{o[12]:.0%}; truth {T['x_match'][k]:.0%}")
    king, want = float(re.search(r"AUTO.*?(-?[\d.]+)\n", read(k, "relatedness.txt")).group(1)), s1 / 4 + s2 / 2
    check(f"{k}: standard kinship score", near(king, want, .03), f"{king:.3f}; truth {want:.3f}")

def odds(k):
    b = re.search(r"random fathers.*?distance<=0.15: \d+ matching pairs\n(.*?)(?:\n\n|\n distance|\Z)", read(k, "simulation.txt"), re.S)
    return {m[0]: float(m[1]) for m in re.findall(r"^\s+(\w+)\s.*?after DNA\s+([\d.]+)%", b.group(1), re.M)} if b else {}
for k, want in (("siblings", "full_sibling"), ("parent_child", "parent_child"), ("child_parent_no_ages", "parent_child")):
    p = odds(k); best = max(p, key=p.get) if p else "no matches"; check(f"{k}: simulation picks the right relationship", best == want, f"{best} {p.get(best, 0):.0f}%")

if full:
    fai = os.path.join(sys.argv[3], "felCat9.fa")
    for mode, k in (("gVCF only", "siblings_gvcf"), ("raw reads", "siblings"), ("raw reads", "unrelated")):
        rows = json.load(open(f"{D}/{k}/health/panel.json")); names = list(rows[0]["gvcf"]); wrong, seen, extra = [], set(), []
        loc = [r for r in rows if "pos" in r]
        fa = subprocess.run(["samtools", "faidx", fai] + [f"chr{r['chrom']}:{r['pos']}-{r['pos']}" for r in loc], capture_output=True, text=True, check=True).stdout
        base = dict(zip((id(r) for r in loc), (x.split("\n")[1].upper() for x in fa.split(">")[1:])))
        tested = 0
        for r in loc:
            key = f"{r['gene']} {r['chrom']}:{r['pos']}"
            for c in names:
                g = r["raw"][c] if mode == "raw reads" else r["gvcf"][c]; tested += g["status"] != "UNTESTED"
                if key in T["planted"]:
                    seen.add(key); n, of = T["planted"][key][c]; want = 2 * n if of == 1 else n       # one X: shown as both copies
                    if (g["status"], g["copies"]) != ("FOUND" if n else "CLEAR", want): wrong.append(f"{key} {c} {g['status']} {g['copies']}, truth {n}")
                elif g["status"] == "FOUND" and base[id(r)] != r.get("alt"): extra.append(f"{key} {c}")
        check(f"{k}, {mode}: all {len(T['planted'])} planted variants read correctly", not wrong and seen == set(T["planted"]), "; ".join(wrong) or f"{len(seen)} found in the panel")
        check(f"{k}, {mode}: no false finds", not extra, "; ".join(extra) or f"{tested} results checked")
        n = T["planted"]["CMAH B2:4938728"]
        for c in names:
            line = re.search(rf"PREDICTED BLOOD.*?{c}: ([^\n]*)", read(k, "health.txt"), re.S).group(1); want = ("type A", "type A, carries type B or AB", "type B")[n[c][0]]
            check(f"{k}, {mode}: {c} blood type", line == want, line)
    for k, want in (("siblings", 0), ("unrelated", T["mito_differences"])):
        m = re.search(r"compared (\d+) different (\d+)", read(k, "mitochondria.txt")); check(f"{k}: mitochondrial differences", int(m[2]) == want and int(m[1]) > 15500, f"{m[2]} in {m[1]} positions; truth {want}")
    if os.path.exists(f"{D}/siblings/king.txt"):
        for k, want in (("siblings", "FS"), ("parent_child", "PO")):
            r = re.findall(r"^Test\w+\t\w+\tTest.*\t(\w+)$", read(k, "king.txt"), re.M); check(f"{k}: KING label", r == [want] * 2, " ".join(r))
    else: print("SKIP  KING is not installed")
print(f"\n{'ALL CHECKS PASSED' if not bad else f'{bad} CHECK(S) FAILED'}"); sys.exit(bool(bad))
