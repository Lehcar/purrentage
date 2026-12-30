/* Simulate one small cat colony with the same breeding rules as scripts/lib/relationship_sim.c, and record every event,
 * so the page can pause, step and rewind. If you change the rules there, change them here (tests/check_visualization.js compares them).
 * This follows the family tree only, not the DNA: inbreeding is what the tree predicts, not what one cat happens to inherit. */
(function (root) {
"use strict";
const MODES = ["Random fathers", "A new dominant male each year", "One long-term dominant male",
               "Random fathers, and an unrelated male sometimes joins", "Random fathers, avoiding close relatives"];
const REL = { PC: "parent and child", FS: "full siblings", HSM: "half siblings (same mother)", HSF: "half siblings (same father)", GP: "grandparent and grandchild",
              FAU: "aunt or uncle and niece or nephew", HAU: "half aunt or uncle and niece or nephew", OTHER: "more distant relatives, or unrelated" };

function random(seed) {                       // mulberry32: the same seed always gives the same colony
  let a = seed >>> 0;
  return () => { a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
}

function relationship(cats, i, j) {
  const a = cats[i], b = cats[j], known = x => x !== null;
  const full = (x, y) => known(x) && known(y) && known(cats[x].dad) && cats[x].dad === cats[y].dad && cats[x].mom === cats[y].mom;
  const half = (x, y) => known(x) && known(y) && known(cats[x].dad) && known(cats[y].dad) && !full(x, y) && (cats[x].dad === cats[y].dad || cats[x].mom === cats[y].mom);
  const child = (k, p) => cats[k].dad === p || cats[k].mom === p;
  const grand = (k, g) => known(cats[k].dad) && (child(cats[k].mom, g) || child(cats[k].dad, g));
  if (child(i, j) || child(j, i)) return "PC";
  if (full(i, j)) return "FS";
  if (known(a.mom) && a.mom === b.mom) return "HSM";
  if (known(a.dad) && a.dad === b.dad) return "HSF";
  if (grand(i, j) || grand(j, i)) return "GP";
  if (full(i, b.mom) || full(i, b.dad) || full(j, a.mom) || full(j, a.dad)) return "FAU";
  if (half(i, b.mom) || half(i, b.dad) || half(j, a.mom) || half(j, a.dad)) return "HAU";
  return "OTHER";
}

/* length: how many years to run. Without it, each colony gets a random 6 to `most` years; step 4 uses 6 to 12. The same seed starts the same way at any length. */
function simulate(seed, mode, length, most = 12) {
  const u = random(seed), ri = n => Math.floor(u() * n), cats = [], events = [];
  const founders = 2 + ri(4), usual = 6 + ri(most - 5), years = length || usual, room = 6 + ri(19), litter = 1 + u() * 3; let boss = null;
  const add = (dad, mom, sex, born, joined) => { cats.push({ id: cats.length, dad, mom, sex, born, joined, died: null }); return cats.length - 1; };
  events.push({ type: "founders", year: 0, cats: Array.from({ length: founders }, (_, n) => add(null, null, n < 2 ? "MF"[n] : "MF"[ri(2)], 0, 0)) });
  let end = "the simulated years are over";
  for (let y = 1; y <= years; y++) {
    const M = [], F = [], died = []; let pop = 0, joiner = null;
    if (mode === 3 && (length || cats.length < 120) && u() < .3) joiner = add(null, null, "M", y - 2, y);
    for (const c of cats) {
      if (c.died === null && (y - c.born > 9 || u() < .1)) { c.died = y; died.push(c.id); }
      if (c.died !== null) continue;
      pop++; if (y - c.born >= 1) (c.sex === "F" ? F : M).push(c.id);
    }
    events.push({ type: "year", year: y, died, cats: joiner === null ? [] : [joiner] });
    if (!M.length || !F.length) { end = `there were no adult ${M.length ? "females" : "males"} left to breed`; break; }
    if (mode !== 2 || boss === null || cats[boss].died !== null) boss = M[ri(M.length)];
    for (const f of F) {
      let d = mode === 1 || mode === 2 ? boss : M[ri(M.length)];
      if (mode === 4) { const ok = M.filter(m => !["PC", "FS", "HSM", "HSF"].includes(relationship(cats, m, f))); if (ok.length) d = ok[ri(ok.length)]; }
      const kittens = [];
      for (let k = Math.floor(litter + u()); k > 0 && pop < room && cats.length < 399; k--, pop++) kittens.push(add(d, f, "MF"[ri(2)], y, y));
      if (kittens.length) events.push({ type: "litter", year: y, dad: d, mom: f, cats: kittens });
    }
  }
  return { seed, mode, room, cats, events, end, kinship: kinship(cats) };
}

/* Chance that a gene copy picked from each of two cats comes from the same ancestor. A cat's inbreeding is its parents' kinship. */
function kinship(cats) {
  const K = cats.map(() => []);
  for (const c of cats) for (let j = 0; j <= c.id; j++) {
    const v = c.dad === null ? (j === c.id ? .5 : 0) : j === c.id ? .5 * (1 + K[c.dad][c.mom]) : .5 * (K[c.dad][j] + K[c.mom][j]);
    K[c.id][j] = K[j][c.id] = v;
  }
  return K;
}
const inbreeding = (colony, i) => { const c = colony.cats[i]; return c.dad === null ? 0 : colony.kinship[c.dad][c.mom]; };

const api = { MODES, REL, simulate, relationship, inbreeding };
if (typeof module !== "undefined") module.exports = api; else root.Colony = api;
})(this);
