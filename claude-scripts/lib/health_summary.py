"""Plain-language summary of the published-variant check. Usage: health_summary.py PANEL.json"""
import json, sys
from collections import defaultdict
import config
rows = json.load(open(sys.argv[1])); raw = any("raw" in r for r in rows)

def result(r, cat):
    """Combine the gVCF and raw-read results: (status, copies). If raw reads were used, they need enough depth too."""
    g, w = r["gvcf"][cat], r.get("raw", {}).get(cat, None)
    if w is None: return g["status"], g.get("copies", 0)
    if w["status"] == "UNTESTED": return "UNTESTED", 0
    if w["status"] == "REVIEW": return "REVIEW", 0
    if r["type"] == "indel" and abs(r["size"] or 0) > 30 and w["status"] == "CLEAR" and g["status"] != "CLEAR": return "REVIEW", 0
    if g["status"] not in ("UNTESTED", "REVIEW") and (g["status"], g["copies"]) != (w["status"], w["copies"]): return "REVIEW", 0
    return w["status"], w["copies"]

V = defaultdict(list)
for r in rows: V[r["id"]].append(r)
table = []
for i, parts in V.items():
    res = {}
    for cat in config.NAMES:
        x = [result(p, cat) for p in parts]; st = {s for s, _ in x}
        # a variant made of several changes is present only if all of them are
        res[cat] = ("CLEAR", 0) if "CLEAR" in st else ("UNTESTED", 0) if "UNTESTED" in st else ("REVIEW", 0) if "REVIEW" in st else ("FOUND", min(n for _, n in x))
    table.append((parts[0], res))

def words(cat, r, res):
    s, n = res[cat]
    if s != "FOUND": return {"CLEAR": "clear", "UNTESTED": "not tested", "REVIEW": "unclear, needs a closer look"}[s]
    if r["chrom"] == "X" and config.SEX[cat] == "M": return "FOUND (his only X)"
    return f"FOUND, {n} cop{'ies' if n == 2 else 'y'}"
def section(title, pick, empty):
    L = [(r, res) for r, res in table if pick(r, res)]
    print(f"\n{title}")
    if not L: print("  " + empty)
    for r, res in sorted(L, key=lambda x: (x[0]["gene"], x[0]["id"])):
        print(f"  {r['gene']} {r['change'][:34]} - {r['pheno']}: " + "; ".join(f"{c} {words(c, r, res)}" for c in config.NAMES))
any_ = lambda res, s: any(v[0] == s for v in res.values())

print("PUBLISHED CAT VARIANTS: SUMMARY")
print("This is a research-style check, not a veterinary test. Have a lab confirm anything that would affect care.")
print("Based on " + ("the gVCFs, re-checked in the raw reads." if raw else "the gVCFs only. Adding raw FASTQ files gives a more reliable result."))
print("\nHEALTH VARIANTS")
for c in config.NAMES:
    k = [res[c][0] for r, res in table if r["kind"] == "health"]
    print(f"  {c}: {k.count('CLEAR')} clear, {k.count('FOUND')} found, {k.count('REVIEW')} unclear, {k.count('UNTESTED')} not tested, of {len(k)}")

print("\nPREDICTED BLOOD TYPE (confirm with a blood test before any transfusion or breeding)")
B = {"c.268T>A", "c.179G>T", "c.1322del"}
cm = {r["change"]: res for r, res in table if r["gene"] == "CMAH"}
for c in config.NAMES:
    if not B | {"c.364C>T"} <= set(cm) or any(cm[x][c][0] in ("UNTESTED", "REVIEW") for x in B | {"c.364C>T"}):
        print(f"  {c}: could not be predicted"); continue
    b, ab = [cm[x][c][1] for x in B], cm["c.364C>T"][c][1]
    print(f"  {c}: " + ("type B" if max(b) == 2 else "possibly type AB" if ab and ab + sum(b) >= 2 else "possibly type B (two different variants)" if sum(b) >= 2 else
                        "type A" + (", carries type B or AB" if sum(b) + ab else "")))

H = lambda r: r["kind"] == "health"
section("HEALTH VARIANTS FOUND (one copy often means a healthy carrier; look each one up at omia.org)", lambda r, s: H(r) and any_(s, "FOUND"), "none")
section("HEALTH VARIANTS NEEDING A CLOSER LOOK", lambda r, s: H(r) and any_(s, "REVIEW") and not any_(s, "FOUND"), "none")
section("HEALTH VARIANTS NOT TESTED IN AT LEAST ONE CAT (for the largest ones, see read depth in health_large_deletions.txt)", lambda r, s: H(r) and any_(s, "UNTESTED") and not any_(s, "FOUND") and not any_(s, "REVIEW"), "none")
section("COAT, BLOOD TYPE AND OTHER TRAIT VARIANTS FOUND OR UNCLEAR", lambda r, s: not H(r) and (any_(s, "FOUND") or any_(s, "REVIEW")), "none")
