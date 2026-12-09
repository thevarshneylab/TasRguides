/*
 * TasR Guide Designer — test suite. Run with: node test.js
 * No dependencies. Exits non-zero on failure, so it works as a CI step.
 */
"use strict";

const fs = require("fs");
const path = require("path");
const TASR = require("./tasr.js");

const data = JSON.parse(fs.readFileSync(path.join(__dirname, "editors.json"), "utf8"));
const EDITORS = data.editors;
const TASR_ED = EDITORS.find(e => e.id === "ParTasR");

/* The one TasR tigRNA deposited with the paper (Addgene 238213). */
const CXCR4_TIGRNA = "AGCCAAAUGUACAAUGAAACCCAUUCAAACGUUGCG";
const CXCR4_DUPLEX = "AATGTACAAACGTTTGAA";

let passed = 0;
const failures = [];

function check(name, condition, detail) {
  if (condition) { passed++; return; }
  failures.push(name + (detail ? "\n    " + detail : ""));
}
function equal(name, actual, expected) {
  check(name, JSON.stringify(actual) === JSON.stringify(expected),
    "expected " + JSON.stringify(expected) + ", got " + JSON.stringify(actual));
}
function throws(name, fn) {
  let threw = false;
  try { fn(); } catch (e) { threw = true; }
  check(name, threw, "expected it to throw");
}

/* ------------------------------------------------------------------ *
 * editors.json is well formed
 * ------------------------------------------------------------------ */

equal("editors.json validates", TASR.validateEditors(data), []);
check("editors.json names both published orthologs",
  EDITORS.some(e => e.id === "TaTasR") && EDITORS.some(e => e.id === "ParTasR"));
check("every effector is PAM-free", EDITORS.every(e => e.pam === "none"));
check("every effector uses 9-nt spacers and a 36-nt tigRNA",
  EDITORS.every(e => e.spacerLen === 9 && e.matureLen === 36));
check("gap tolerance never exceeds 2 bp",
  EDITORS.every(e => e.maxGap <= 2),
  "gaps beyond 2 bp abolish cleavage");

/* validateEditors must actually catch broken scaffolds, or it is decoration */
function brokenCopy(mutate) {
  const copy = JSON.parse(JSON.stringify(data));
  mutate(copy.editors[0]);
  return TASR.validateEditors(copy);
}
check("a 5' edge half not ending in box C is rejected",
  brokenCopy(e => { e.scaffold.fiveEdge = "AGCCT"; }).length > 0);
check("a loop not starting with box D is rejected",
  brokenCopy(e => { e.scaffold.loop = "AAAAACCCA"; }).length > 0);
check("a loop not ending with box C is rejected",
  brokenCopy(e => { e.scaffold.loop = "UGAAACCCG"; }).length > 0);
check("a 3' edge half not starting with box D is rejected",
  brokenCopy(e => { e.scaffold.threeEdge = "CGCG"; }).length > 0);
check("scaffold parts that do not add up to matureLen are rejected",
  brokenCopy(e => { e.scaffold.threeEdge = "UGCGA"; }).length > 0);
check("an unknown source key is rejected",
  brokenCopy(e => { e.source = "nosuchpaper"; }).length > 0);

/* ------------------------------------------------------------------ *
 * The scaffold, re-derived rather than trusted
 * ------------------------------------------------------------------ */

/* Every repeat runs box D (UG) ... box C (CCA), so the 5' edge half must end
   with CCA, the loop must start with UG and end with CCA, and the 3' edge half
   must start with UG. Exactly one split of the deposited 36-mer satisfies all
   three — which is how the scaffold constants were obtained in the first place. */
(function () {
  const hits = [];
  for (let x = 3; x < 25; x++) {
    for (let y = 5; y < 25; y++) {
      const z = 36 - 18 - x - y;
      if (z < TASR.BOX_D.length) continue;
      const five = CXCR4_TIGRNA.slice(0, x);
      const spacerA = CXCR4_TIGRNA.slice(x, x + 9);
      const loop = CXCR4_TIGRNA.slice(x + 9, x + 9 + y);
      const spacerB = CXCR4_TIGRNA.slice(x + 9 + y, x + 18 + y);
      const three = CXCR4_TIGRNA.slice(x + 18 + y);
      if (five.endsWith(TASR.BOX_C) && loop.startsWith(TASR.BOX_D) &&
          loop.endsWith(TASR.BOX_C) && three.startsWith(TASR.BOX_D))
        hits.push({ five, spacerA, loop, spacerB, three });
    }
  }
  check("the deposited tigRNA has exactly one valid decomposition",
    hits.length === 1, "got " + hits.length);
  if (hits.length === 1) {
    equal("re-derived 5' edge half", hits[0].five, TASR_ED.scaffold.fiveEdge);
    equal("re-derived loop repeat", hits[0].loop, TASR_ED.scaffold.loop);
    equal("re-derived 3' edge half", hits[0].three, TASR_ED.scaffold.threeEdge);
    equal("re-derived spacer A", hits[0].spacerA, "AAUGUACAA");
    equal("re-derived spacer B", hits[0].spacerB, "UUCAAACGU");
  }
})();

equal("decompose recovers the CXCR4 spacers",
  (() => { const d = TASR.decomposeTigrna(TASR_ED, CXCR4_TIGRNA);
           return [d.spacerA, d.spacerB]; })(),
  ["AAUGUACAA", "UUCAAACGU"]);

equal("build round-trips the deposited tigRNA",
  TASR.buildTigrna(TASR_ED, "AAUGUACAA", "UUCAAACGU"), CXCR4_TIGRNA);

equal("the cassette is spacer A + loop + spacer B",
  TASR.cassette(TASR_ED, "AATGTACAA", "TTCAAACGT"),
  "AATGTACAA" + TASR.toDna(TASR_ED.scaffold.loop) + "TTCAAACGT");

check("the cassette is 27 nt", TASR.cassette(TASR_ED, "A".repeat(9), "C".repeat(9)).length === 27);

throws("a wrong-length spacer is rejected",
  () => TASR.buildTigrna(TASR_ED, "AATG", "TTCAAACGT"));
throws("a foreign tigRNA is rejected",
  () => TASR.decomposeTigrna(TASR_ED, "A".repeat(36)));
throws("a wrong-length tigRNA is rejected",
  () => TASR.decomposeTigrna(TASR_ED, CXCR4_TIGRNA.slice(0, 35)));

/* ------------------------------------------------------------------ *
 * Geometry
 * ------------------------------------------------------------------ */

equal("spacers for the CXCR4 duplex",
  (() => { const p = TASR.spacersForWindow(CXCR4_DUPLEX, "+", 9, 0);
           return [p.spacerA, p.spacerB]; })(),
  ["AATGTACAA", "TTCAAACGT"]);

equal("the reverse orientation swaps the two spacers",
  (() => { const f = TASR.spacersForWindow(CXCR4_DUPLEX, "+", 9, 0);
           const r = TASR.spacersForWindow(CXCR4_DUPLEX, "-", 9, 0);
           return [r.spacerA === f.spacerB, r.spacerB === f.spacerA]; })(),
  [true, true]);

check("spacer A reads along the top strand",
  CXCR4_DUPLEX.startsWith("AATGTACAA"));
check("spacer B pairs with the top strand",
  CXCR4_DUPLEX.endsWith(TASR.reverseComplement("TTCAAACGT")));

throws("a wrong-width window is rejected",
  () => TASR.spacersForWindow(CXCR4_DUPLEX.slice(0, 17), "+", 9, 0));
throws("a bad orientation is rejected",
  () => TASR.spacersForWindow(CXCR4_DUPLEX, "?", 9, 0));

(function () {
  const g = TASR.geometry(100, 118, 9, 0, 8);
  equal("cut point is the half-site junction", g.cutPoint, 108);
  equal("nicks straddle it by half the stagger", [g.nickBottom, g.nickTop], [104, 112]);
  equal("overhang is the central 8 bp", g.overhang, [105, 112]);
  check("the break midpoint is the cut point",
    (g.nickTop + g.nickBottom) / 2 === g.cutPoint);
})();

[8, 10].forEach(function (stagger) {
  const g = TASR.geometry(100, 118, 9, 0, stagger);
  check("stagger " + stagger + " widens the break but not the midpoint",
    g.nickTop - g.nickBottom === stagger && g.cutPoint === 108);
});

(function () {
  const g = TASR.geometry(100, 118, 9, 0, 0);
  equal("a blunt cut has no overhang", g.overhang, null);
  check("a blunt cut puts both nicks on the cut point",
    g.nickTop === g.cutPoint && g.nickBottom === g.cutPoint);
})();

[0, 1, 2].forEach(function (gap) {
  const g = TASR.geometry(100, 118 + gap, 9, gap, 8);
  equal("gap " + gap + " keeps the junction central",
    g.cutPoint, 100 + 9 + Math.floor(gap / 2) - 1);
});

equal("seed indices flank both nicks",
  TASR.seedIndices(100, 118, 9).length, 8);

/* ------------------------------------------------------------------ *
 * Off-target: the ranking must invert relative to a mismatch count
 * ------------------------------------------------------------------ */

equal("the duplex is built from the two spacers",
  TASR.duplexForSpacers("AATGTACAA", "TTCAAACGT", 0), CXCR4_DUPLEX);
check("gap bases are wildcards",
  TASR.duplexForSpacers("AATGTACAA", "TTCAAACGT", 2).slice(9, 11) === "NN");

function filler(n, seed) {
  let s = "", x = seed || 1;
  for (let i = 0; i < n; i++) { x = (x * 1103515245 + 12345) % 2147483648;
    s += "ACGT"[x % 4]; }
  return s;
}

(function () {
  const seedBroken = CXCR4_DUPLEX.slice(0, 4) + "G" + CXCR4_DUPLEX.slice(5);
  const distal = "C" + CXCR4_DUPLEX.slice(1, 16) + "GG";
  const seq = filler(120, 1) + seedBroken + filler(120, 2) + distal + filler(120, 3);
  const hits = TASR.scanSequence(CXCR4_DUPLEX, seq, { spacerLen: 9, maxMismatches: 4 });
  const bySeq = {};
  hits.forEach(h => { bySeq[h.matched] = h; });

  const broken = bySeq[seedBroken], far = bySeq[distal];
  check("a seed-disrupted site is found", !!broken);
  check("a distal-mismatch site is found", !!far);
  if (broken && far) {
    equal("the seed-disrupted site has one mismatch", broken.nMismatches, 1);
    equal("the distal site has three", far.nMismatches, 3);
    check("the seed is reported as broken", broken.seedIntact === false);
    check("the distal site keeps both seeds", far.seedIntact === true);
    check("three distal mismatches outrank one seed mismatch",
      far.dsbScore > broken.dsbScore,
      "distal " + far.dsbScore.toFixed(4) + " vs seed " + broken.dsbScore.toFixed(4));
    equal("the distal site is a cleavage risk", far.category, "cleavage-risk");
    equal("the seed-disrupted site is only a nick risk", broken.category, "nick-risk");
  }
})();

(function () {
  const seq = filler(100, 4) + CXCR4_DUPLEX + filler(100, 5);
  const hits = TASR.scanSequence(CXCR4_DUPLEX, seq, { spacerLen: 9 });
  const perfect = hits.filter(h => h.nMismatches === 0);
  equal("the on-target is found once", perfect.length, 1);
  equal("a perfect match scores 1", perfect[0].dsbScore, 1);
  equal("and is categorised as identical", perfect[0].category, "identical");
})();

(function () {
  /* A duplex read from the other strand is the same physical duplex, so the
     same tigRNA binds it and the scan must report it. */
  const seq = filler(90, 6) + TASR.reverseComplement(CXCR4_DUPLEX) + filler(90, 7);
  const hits = TASR.scanSequence(CXCR4_DUPLEX, seq, { spacerLen: 9 })
                   .filter(h => h.nMismatches === 0);
  equal("a duplex is found on either strand", hits.length, 1);
  equal("and reported on the minus strand", hits[0].strand, "-");
})();

(function () {
  const seq = filler(80, 8) + CXCR4_DUPLEX + filler(80, 9) + CXCR4_DUPLEX + filler(80, 10);
  const s = TASR.summariseHits(TASR.scanSequence(CXCR4_DUPLEX, seq, { spacerLen: 9 }));
  equal("a duplicated target is counted twice", s.identical, 2);
  check("and loses almost all specificity", s.specificity < 0.2);
})();

/* ------------------------------------------------------------------ *
 * Repair outcomes
 * ------------------------------------------------------------------ */

(function () {
  const seq = filler(60, 11) + CXCR4_DUPLEX + filler(60, 12);
  const o = TASR.microhomology(seq, 68, 8);
  check("microhomology arms are found", o.arms.length > 0);
  check("out-of-frame is a percentage", o.outOfFrame >= 0 && o.outOfFrame <= 100);
  equal("the overhang is 8 nt", o.overhangSeq.length, 8);
  check("arms are at least 2 bp", o.arms.every(a => a.arm.length >= 2));
  check("deletion lengths are positive", o.arms.every(a => a.deletionLength > 0));
  check("the in-frame flag follows the deletion length",
    o.arms.every(a => a.inFrame === (a.deletionLength % 3 === 0)));
  check("top arms are sorted by score",
    o.topArms.every((a, i) => i === 0 || o.topArms[i - 1].score >= a.score));
  equal("a blunt cut has no overhang sequence",
    TASR.microhomology(seq, 68, 0).overhangSeq, "");
})();

(function () {
  /* MMEJ across a direct repeat deletes the distance between its two copies.
     The repeat need not be the top arm — whatever lies between the copies
     supplies its own microhomology and a shorter deletion can outscore it. */
  const repeat = "GTCAGTCA", spacer = "TTGACCTAG";
  const left = "ACGATCGATCGATCAGCTAGCATCGATCAGCATC";
  const right = "TAGCATCGATCAGCTTACGATCGATCAGCATCGA";
  const seq = left + repeat + spacer + repeat + right;
  const first = left.length;
  const second = first + repeat.length + spacer.length;
  const cut = first + repeat.length + Math.floor(spacer.length / 2);
  const o = TASR.microhomology(seq, cut, 8);
  check("a direct repeat is recovered with the right deletion length",
    o.arms.some(a => a.arm === repeat && a.deletionLength === second - first));
})();

/* ------------------------------------------------------------------ *
 * Design
 * ------------------------------------------------------------------ */

const TYR = ("CGGTGTGTGTAAAGCCTCTCCGGTGTGTGTGAAGCGTCTCCGGTGTGTGTGAAGCCTCTC" +
             "ACTCTCCTCGACTCTTCATCATCATGTCTCTCCATCTCCTCCTCTTCTTCTTCCTCCAGC" +
             "TCTTCAGCTCGTCTCTCCAGCAGTTCCCCCGAGTCTGCACCTCCCCAGAAGTCCTCCAGT");

(function () {
  const r = TASR.designGuides(TYR, TASR_ED, { top: 10 });
  check("designs are produced", r.guides.length === 10);
  check("candidates are dense because there is no PAM",
    r.total + r.rejected === TYR.length - 18 + 1,
    "scored " + r.total + " + rejected " + r.rejected +
    " should equal " + (TYR.length - 18 + 1));
  check("guides are ranked by score",
    r.guides.every((g, i) => i === 0 || r.guides[i - 1].score >= g.score));
  check("every score is a percentage",
    r.guides.every(g => g.score >= 0 && g.score <= 100));
  check("every guide carries a 36-nt tigRNA and 27-nt cassette",
    r.guides.every(g => g.tigrna.length === 36 && g.cassette.length === 27));
  check("every cut point is the half-site junction",
    r.guides.every(g => g.cutPoint === g.start + 9 + Math.floor(g.gap / 2) - 1));
  check("no surviving guide carries a poly-T cassette",
    r.guides.every(g => g.cassette.indexOf("TTTT") === -1));
})();

(function () {
  /* Four or more T's in the transcribed cassette risk terminating U6. */
  const seq = "GGCATTACGG" + "AATTTTCAA" + TASR.reverseComplement("TTCAAACGT") +
              "GGCATTACGG";
  const r = TASR.designGuides(seq, TASR_ED, { top: 50 });
  check("a poly-T cassette is rejected outright", r.rejected > 0);
  check("and never appears among the guides",
    r.guides.every(g => g.cassette.indexOf("TTTT") === -1));
})();

(function () {
  const seq = filler(40, 13) + CXCR4_DUPLEX + filler(40, 14);
  const variants = {};
  variants[40 + 4] = true;
  const r = TASR.designGuides(seq, TASR_ED, { top: 50, variantPositions: variants });
  check("a site over a variant is rejected",
    r.guides.every(g => !(g.start <= 44 && 44 < g.end)));
})();

(function () {
  const r = TASR.designGuides(TYR, TASR_ED,
    { top: 5, cdsStart: 83, cdsEnd: TYR.length, cdsTotalLen: 1596 });
  check("a coding interval adds frame scoring",
    r.guides.every(g => typeof g.components.position === "number"));
  check("and a codon number", r.guides.every(g => typeof g.codon === "number"));
})();

(function () {
  const one = TASR.designGuides(TYR, TASR_ED, { top: 1000, orientations: ["+"] });
  const two = TASR.designGuides(TYR, TASR_ED, { top: 2000, orientations: ["+", "-"] });
  equal("both orientations considers two designs per site",
    two.total + two.rejected, 2 * (one.total + one.rejected));
  /* Not exactly twice as many survivors: the cassette is spacer A + loop +
     spacer B, so swapping A and B changes the sequence either side of the loop
     repeat and can create or remove a run of four T's. One orientation of a
     site can therefore be transcribable when the other is not. */
  check("but not necessarily twice as many survivors",
    two.total <= 2 * one.total);
  check("because swapping A and B changes the cassette at the loop junctions",
    (function () {
      const a = TASR.cassette(TASR_ED, "AAATTTGGG", "CCCAAATTT");
      const b = TASR.cassette(TASR_ED, "CCCAAATTT", "AAATTTGGG");
      return a !== b;
    })());
})();

(function () {
  const r = TASR.designGuides(TYR, TASR_ED, { top: 1 });
  const cmd = TASR.crispressoCommand(r.guides[0], "ACGT", "r.fastq", "g1");
  check("the CRISPResso command uses the TIGR interface",
    cmd.indexOf("--tigr_guide " + r.guides[0].spacerA + "+" +
                r.guides[0].spacerB) !== -1);
  check("and names the amplicon", cmd.indexOf("-a ACGT") !== -1);
})();

/* ------------------------------------------------------------------ *
 * Sequence helpers
 * ------------------------------------------------------------------ */

equal("FASTA headers, digits and whitespace are stripped",
  TASR.cleanSequence(">chr1 test\nACGT acgt\n123\n"), "ACGTACGT");
equal("U is read as T", TASR.cleanSequence("ACGU"), "ACGT");
equal("bad characters are reported", TASR.badCharacters("ACGTX!"), ["X", "!"]);
equal("reverse complement", TASR.reverseComplement("AATGTACAA"), "TTGTACATT");
equal("GC fraction", TASR.gcFraction("GGCC"), 1);
equal("homopolymer run", TASR.maxHomopolymer("AACCCCGT"), 4);
equal("translate", TASR.translate("ATGTCTCTCCAT"), "MSLH");
check("spacer A complementary to spacer B is detected",
  TASR.maxComplementaryRun("AAAAAAAAA", "TTTTTTTTT") === 9);

/* ------------------------------------------------------------------ *
 * Report
 * ------------------------------------------------------------------ */

if (failures.length) {
  console.error(failures.length + " of " + (passed + failures.length) + " checks failed:\n");
  failures.forEach(f => console.error("  FAIL " + f));
  process.exit(1);
}
console.log(passed + " checks passed");
