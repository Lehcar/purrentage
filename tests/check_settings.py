"""Check how the settings file is read, especially the optional ages."""
import json, os, subprocess, sys, tempfile
CONFIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts", "lib", "config.py"); NONE = object(); bad = 0

def load(age1=NONE, age2=NONE):
    cats = [dict(name=n, sex=s, gvcf="x", **({} if a is NONE else {"age_years": a})) for n, s, a in (("A", "F", age1), ("B", "M", age2))]
    with tempfile.NamedTemporaryFile("w", suffix=".json") as f:
        json.dump(dict(cats=cats), f); f.flush()
        return subprocess.run([sys.executable, CONFIG], capture_output=True, text=True, env=dict(os.environ, CATS_CONFIG=f.name))

for name, args, want in (("both ages", (7, 3), "GAP_MIN=4 GAP_MAX=4"), ("younger cat first", (3, 7), "GAP_MIN=-4 GAP_MAX=-4"), ("same age", (2, 2), "GAP_MIN=0 GAP_MAX=0"),
                         ("part years", (2.5, 1), "GAP_MIN=2 GAP_MAX=2"), ("kitten under 1", (0, 5), "GAP_MIN=-5 GAP_MAX=-5"), ("no ages", (), "GAP_MIN=-6 GAP_MAX=6"),
                         ("one age only", (7,), "GAP_MIN=-6 GAP_MAX=6"), ("age is null", (7, None), "GAP_MIN=-6 GAP_MAX=6")):
    r = load(*args); ok = r.returncode == 0 and want in r.stdout; bad += not ok; print("PASS " if ok else "FAIL ", "settings:", name)
for name, r, want in (("text age rejected", load("seven", 3), "must be a number"), ("negative age rejected", load(-1, 3), "must be a number")):
    ok = r.returncode != 0 and want in r.stderr; bad += not ok; print("PASS " if ok else "FAIL ", "settings:", name)
sys.exit(bool(bad))
