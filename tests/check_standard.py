"""Compare align_reads.sh and step 6 with the known answers in make_test_genome.py. Usage: check_standard.py DIR"""
import re, sys
D = sys.argv[1]; bad = 0
def check(name, ok, detail=""):
    global bad; bad += not ok; print(("PASS  " if ok else "FAIL  ") + "standard genome: " + name + (f"  ({detail})" if detail else ""))
C, I = (open(f"{D}/out/standard_{c}.txt").read() for c in ("TestChild", "TestInbred"))
pct = lambda t, pat: float(re.search(pat, t).group(1))
SH, IN = r"Looks shared: [\d.]+% to ([\d.]+)%", r"the same across ([\d.]+)%"
check("half-shared cat is flagged as a possible relative", 40 <= pct(C, SH) <= 60 and "Possible close relative" in C, f"{pct(C, SH)}% shared, truth 50%")
check("unrelated cat is not", pct(I, SH) < 1 and "Not closely related" in I, f"{pct(I, SH)}% shared, truth 0%")
check("inbreeding", 45 <= pct(I, IN) <= 55 and pct(C, IN) < 1, f"{pct(I, IN)}% and {pct(C, IN)}%, truth 50% and 0%")
# expected: each copy has its own differences (1 in 600) plus the common ones (1 in 1200), counted once per spot
n = lambda t: int(re.search(r"Single-letter differences: ([\d,]+)", t).group(1).replace(",", ""))
for c, t, want in (("TestChild", C, 4e6 * (1/600 + 1/1200) + 5e6 * (2/600 + 1/1200)), ("TestInbred", I, 4e6 * (2/600 + 1/1200) + 5e6 * (1/600 + 1/1200))): check(f"{c}: number of differences", abs(n(t) / want - 1) < .03, f"{n(t):,}, truth about {want:,.0f}")
check("published variant found in the right cat", "Found: MADEUP c.1G>A - Made-up condition: 1 copy" in C and "1 clear, 0 found" in I)
stop = r"MYBPC3 stop gained c\.301 p\.Q101\*: (\d) cop"
check("gene-breaking change and its copies", re.search(stop, C).group(1) == "1" and re.search(stop, I).group(1) == "2" if re.search(stop, C) and re.search(stop, I) else False)
dup = [int(re.search(r"DUPLICATE TOTAL: (\d+)", open(f"{D}/out/align/{c}/duplicates.txt").read()).group(1)) / int(re.search(r"READ: (\d+)", open(f"{D}/out/align/{c}/duplicates.txt").read()).group(1)) for c in ("TestChild", "TestInbred")]
check("every read pair was used", all(int(re.search(r"READ: (\d+)", open(f"{D}/out/align/{c}/duplicates.txt").read()).group(1)) >= .99 * w for c, w in (("TestChild", 1.8e6), ("TestInbred", 1.7e6))), f"duplicates {max(dup):.1%}")
sys.exit(bool(bad))
