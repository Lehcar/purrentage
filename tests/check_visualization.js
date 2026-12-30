/* Does the family tree page follow the same rules as the real simulation? Compares how common each relationship is.
 * Usage: node tests/check_visualization.js [RELATIONSHIP_SIM]   (the compiled program; without it, only the basic checks run) */
const { execFileSync } = require("child_process"), path = require("path");
const C = require(path.join(__dirname, "..", "visualization", "colony.js")); let bad = 0;
const check = (name, ok, detail) => { bad += !ok; console.log(`${ok ? "PASS" : "FAIL"}  family tree: ${name}${detail ? `  (${detail})` : ""}`); };
const same = JSON.stringify(C.simulate(5, 0)) === JSON.stringify(C.simulate(5, 0)); check("the same seed gives the same colony", same);
let broken = 0, pairs = [];
const KEY = { parent_child: "PC", full_sibling: "FS", half_sibling_same_mother: "HSM", half_sibling_same_father: "HSF", grandparent_grandchild: "GP", full_aunt_uncle: "FAU", half_aunt_uncle: "HAU", other_relative: "OTHER" };
for (let mode = 0; mode < 5; mode++) {
  const n = {}; let N = 0;
  for (let seed = 0; seed < 6000; seed++) {
    const S = C.simulate(seed * 5 + mode, mode), born = S.cats.filter(c => c.dad !== null);
    for (const c of born) { const d = S.cats[c.dad], m = S.cats[c.mom]; broken += d.sex !== "M" || m.sex !== "F" || d.born >= c.born || m.born >= c.born || (d.died !== null && d.died <= c.born) || (m.died !== null && m.died <= c.born); }
    for (const v of born) if (v.sex === "F") for (const m of born) if (m.sex === "M" && m.born - v.born === 4) { const r = C.relationship(S.cats, v.id, m.id); n[r] = (n[r] || 0) + 1; N++; }
  }
  pairs.push([n, N]);
}
check("parents are living adults of the right sex", !broken);
const four = [{ dad: null, mom: null }, { dad: null, mom: null }, { dad: 0, mom: 1 }, { dad: 0, mom: 1 }].map((c, id) => ({ id, ...c }));
check("full siblings are recognised", C.relationship(four, 2, 3) === "FS" && C.relationship(four, 0, 1) === "OTHER");
if (process.argv[2]) for (let mode = 0; mode < 5; mode++) {
  const out = execFileSync(process.argv[2], ["/dev/stdin", "F", "M", "3", "2", "4", "4", String(mode)], { input: "0 0 0 0 0 0 0 0 0 0 0 1\n", maxBuffer: 1e9 }).toString();
  const real = Object.fromEntries([...out.matchAll(/^TOTAL (\w+) (\d+)$/gm)].map(m => [KEY[m[1]], +m[2]])), Z = Object.values(real).reduce((a, b) => a + b);
  const [n, N] = pairs[mode], far = Math.max(...Object.keys(real).map(r => Math.abs((n[r] || 0) / N - real[r] / Z)));
  check(`${C.MODES[mode].toLowerCase()}: matches the real simulation`, far < .03, `largest gap ${(100 * far).toFixed(1)} points`);
}
process.exit(bad ? 1 : 0);
