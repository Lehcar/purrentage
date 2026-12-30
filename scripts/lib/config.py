"""Shared settings, read from cats.json in the project folder (or the file named in $CATS_CONFIG).
`python3 config.py` prints the settings as shell variables for the .sh scripts."""
import glob, json, os, re, shlex, sys

LIB = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(LIB))
REF = os.path.abspath(os.environ.get("CATS_REFERENCE", os.path.join(ROOT, "reference")))
OUT = os.path.abspath(os.environ.get("CATS_OUTPUT", os.path.join(ROOT, "output")))
_path = os.environ.get("CATS_CONFIG", os.path.join(ROOT, "cats.json"))
try:
    _c = json.load(open(_path))
except FileNotFoundError:
    sys.exit(f"Settings file not found: {_path}. Copy cats.example.json to cats.json and edit it.")
CATS = _c["cats"]
if len(CATS) != 2:
    sys.exit("cats.json must list exactly two cats.")
for c in CATS:
    if not re.fullmatch(r"[A-Za-z0-9_-]+", c["name"]):
        sys.exit(f"Cat names may use only letters, numbers, - and _: {c['name']!r}")
    if c.get("sex") not in ("F", "M"):
        sys.exit(f"Set \"sex\" to \"F\" or \"M\" for {c['name']}.")
    c["gvcf"] = os.path.join(ROOT, c["gvcf"])
    c["fastq_files"] = sorted(glob.glob(os.path.join(ROOT, c["fastq"]))) if c.get("fastq") else []
    # reads aligned to the standard genome (Fca126), for step 6; by default looked for next to the gVCF
    c["aligned"] = os.path.join(ROOT, c.get("aligned") or re.sub(r"(\.g)?(\.?vcf)?(\.gz)?$", "", c["gvcf"]) + ".fca126.bam")
NAMES = [c["name"] for c in CATS]
if NAMES[0] == NAMES[1]:
    sys.exit("The two cats need different names.")
GVCF = {c["name"]: c["gvcf"] for c in CATS}
SEX = {c["name"]: c["sex"] for c in CATS}
AGES = [c.get("age_years") for c in CATS]      # optional; null means unknown
for c, a in zip(CATS, AGES):
    if a is not None and (isinstance(a, bool) or not isinstance(a, (int, float)) or not 0 <= a <= 40):
        sys.exit(f"\"age_years\" for {c['name']} must be a number from 0 to 40. Leave it out if you don't know.")
# how many years younger cat 2 is than cat 1, as [min, max]; negative = older. Without both ages, allow up to 6 either way.
GAP = [-6, 6] if None in AGES else [int(AGES[0] - AGES[1] + (.5 if AGES[0] >= AGES[1] else -.5))] * 2
CHROMS = "A1 A2 A3 B1 B2 B3 B4 C1 C2 D1 D2 D3 D4 E1 E2 E3 F1 F2 X".split()

if __name__ == "__main__":
    q = shlex.quote
    print(f"ROOT={q(ROOT)} REF={q(REF)} OUT={q(OUT)} GAP_MIN={GAP[0]} GAP_MAX={GAP[1]}")
    for i, c in enumerate(CATS, 1):
        print(f"CAT{i}={q(c['name'])} SEX{i}={c['sex']} GVCF{i}={q(c['gvcf'])} ALIGNED{i}={q(c['aligned'])}")
        print(f"FASTQ{i}=({' '.join(map(q, c['fastq_files']))})")
