/* Does the family tree page follow the same rules as the real simulation? Compares how common each relationship is.
 * Usage: node tests/check_visualization.js [RELATIONSHIP_SIM]   (the compiled program; without it, only the basic checks run) */
const { execFileSync } = require("child_process"), path = require("path");
const C = require(path.join(__dirname, "..", "visualization", "colony.js")); let bad = 0;
const check = (name, ok, detail) => { bad += !ok; console.log(`${ok ? "PASS" : "FAIL"}  family tree: ${name}${detail ? `  (${detail})` : ""}`); };
const same = JSON.stringify(C.simulate(5, 0)) === JSON.stringify(C.simulate(5, 0)); check("the same seed gives the same colony", same);
let off = 0, full = 0;                          // choosing the number of years only makes a colony longer or shorter
for (let seed = 0; seed < 1000; seed++) { const S = C.simulate(seed, seed % 5), L = C.simulate(seed, seed % 5, 30), last = S.events.at(-1).year, early = c => c.filter(e => e.year <= last);
  off += JSON.stringify(early(S.events)) !== JSON.stringify(early(L.events)) || L.events.at(-1).year > 30 || C.simulate(seed, seed % 5, 3).events.at(-1).year > 3; full += L.events.at(-1).year === 30; }
check("the number of years can be chosen", !off && full > 100, `${full} of 1000 colonies last 30 years`);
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
// inbreeding against textbook values: work it out for real colonies' first-generation matings
let sib = 0, halfsib = 0, parent = 0, wrong = 0;
for (let seed = 0; seed < 3000; seed++) { const S = C.simulate(seed, seed % 5), start = i => S.cats[i].dad === null, outbred = i => !start(i) && start(S.cats[i].dad) && start(S.cats[i].mom);
  for (const c of S.cats) { if (c.dad === null) { wrong += C.inbreeding(S, c.id) !== 0; continue; } const f = C.inbreeding(S, c.id), r = C.relationship(S.cats, c.dad, c.mom);
    if (outbred(c.dad) && outbred(c.mom)) { if (r === "FS") { sib++; wrong += f !== .25; } if (r === "HSM" || r === "HSF") { halfsib++; wrong += f !== .125; } }
    if (r === "PC" && (start(c.dad) && outbred(c.mom) || start(c.mom) && outbred(c.dad))) { parent++; wrong += f !== .25; } } }
check("inbreeding matches textbook values", !wrong && sib > 50 && halfsib > 50 && parent > 50, `${sib} brother-sister (25%), ${parent} parent-child (25%) and ${halfsib} half-sibling (12.5%) kittens`);
if (process.argv[2]) for (let mode = 0; mode < 5; mode++) {
  const out = execFileSync(process.argv[2], ["/dev/stdin", "F", "M", "3", "2", "4", "4", String(mode)], { input: "0 0 0 0 0 0 0 0 0 0 0 1\n", maxBuffer: 1e9 }).toString();
  const real = Object.fromEntries([...out.matchAll(/^TOTAL (\w+) (\d+)$/gm)].map(m => [KEY[m[1]], +m[2]])), Z = Object.values(real).reduce((a, b) => a + b);
  const [n, N] = pairs[mode], far = Math.max(...Object.keys(real).map(r => Math.abs((n[r] || 0) / N - real[r] / Z)));
  check(`${C.MODES[mode].toLowerCase()}: matches the real simulation`, far < .03, `largest gap ${(100 * far).toFixed(1)} points`);
}
process.exit(bad ? 1 : 0);
