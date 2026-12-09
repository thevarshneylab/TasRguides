/*!
 * TasR Guide Designer — tigRNA design for zebrafish TIGR-Tas editing.
 * https://github.com/thevarshneylab/TasRguides
 *
 * Runs in the browser (loaded by index.html) and in Node (required by test.js).
 * All effector parameters live in editors.json; nothing effector-specific is
 * hard-coded here.
 *
 * TIGR-Tas is not CRISPR-Cas. The guide is a 36-nt tigRNA carrying two 9-nt
 * spacers that pair with opposite strands of an 18-bp target, there is no PAM,
 * and cleavage is staggered with an 8-nt 3' overhang. Faure, Saito et al.,
 * Science 387:eadv9789 (2025).
 */
(function (root, factory) {
  var api = factory();
  if (typeof module === "object" && module.exports) module.exports = api;
  else root.TASR = api;
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  /* ------------------------------------------------------------------ *
   * Constants
   * ------------------------------------------------------------------ */

  /* Every repeat in a TIGR array runs box D (UG) ... box C (CCA). */
  var BOX_C = "CCA";
  var BOX_D = "UG";

  /* 1-based position within a spacer whose paired base sits immediately 5' of
     that strand's nick. Both spacers specify their nick identically. */
  var NICK_POSITION = 5;

  /* The cleavage-critical seed: the two bases either side of each nick. The
     paper defines it as the two nucleotides 3' of the cut on each
     spacer-matching sequence; this symmetric span is the conservative
     superset. */
  var SEED_SPAN = [4, 7];

  /* Per-position multiplier for the chance that a mismatch at that 1-based
     spacer position still permits cleavage of that strand.

     This is a transparent heuristic encoding the paper's qualitative
     statements — seed mismatches deleterious, distal mismatches tolerated (in
     the wcaD example one half-site paired at only 6 of 9 bp and was still
     cut). It is NOT fitted to data; no TasR mismatch-tolerance dataset has
     been published. Raw per-half-site mismatch positions are always reported
     so you can apply your own model. */
  var POSITION_WEIGHTS = {
    1: 0.70, 2: 0.60, 3: 0.45,
    4: 0.05, 5: 0.02, 6: 0.05, 7: 0.15,
    8: 0.40, 9: 0.50
  };

  var CODONS = {
    TTT:"F",TTC:"F",TTA:"L",TTG:"L",CTT:"L",CTC:"L",CTA:"L",CTG:"L",
    ATT:"I",ATC:"I",ATA:"I",ATG:"M",GTT:"V",GTC:"V",GTA:"V",GTG:"V",
    TCT:"S",TCC:"S",TCA:"S",TCG:"S",CCT:"P",CCC:"P",CCA:"P",CCG:"P",
    ACT:"T",ACC:"T",ACA:"T",ACG:"T",GCT:"A",GCC:"A",GCA:"A",GCG:"A",
    TAT:"Y",TAC:"Y",TAA:"*",TAG:"*",CAT:"H",CAC:"H",CAA:"Q",CAG:"Q",
    AAT:"N",AAC:"N",AAA:"K",AAG:"K",GAT:"D",GAC:"D",GAA:"E",GAG:"E",
    TGT:"C",TGC:"C",TGA:"*",TGG:"W",CGT:"R",CGC:"R",CGA:"R",CGG:"R",
    AGT:"S",AGC:"S",AGA:"R",AGG:"R",GGT:"G",GGC:"G",GGA:"G",GGG:"G"
  };

  /* Scoring weights for ranking. Exposed so they can be re-weighted. */
  var SCORE_WEIGHTS = {
    specificity: 35,
    composition: 15,
    structure: 15,
    frameshift: 20,
    position: 15
  };

  var MAX_HOMOPOLYMER = 3;
  var MAX_SELF_PAIRING = 4;
  var MIN_ARM = 2;
  var LENGTH_WEIGHT = 20;

  /* ------------------------------------------------------------------ *
   * Sequence helpers
   * ------------------------------------------------------------------ */

  var COMP = { A:"T", C:"G", G:"C", T:"A", U:"A", N:"N" };

  function reverseComplement(seq) {
    var out = "", i;
    for (i = seq.length - 1; i >= 0; i--) out += COMP[seq.charAt(i)] || "N";
    return out;
  }

  function toRna(seq) { return String(seq).toUpperCase().replace(/T/g, "U"); }
  function toDna(seq) { return String(seq).toUpperCase().replace(/U/g, "T"); }

  /** Strip FASTA headers, numbers and whitespace; uppercase; U to T. */
  function cleanSequence(text) {
    return String(text || "")
      .replace(/^>.*$/gm, "")
      .replace(/[\s\d]/g, "")
      .toUpperCase()
      .replace(/U/g, "T");
  }

  function badCharacters(seq) {
    var bad = {}, i, c, out = [];
    for (i = 0; i < seq.length; i++) {
      c = seq.charAt(i);
      if ("ACGTN".indexOf(c) === -1 && !bad[c]) { bad[c] = true; out.push(c); }
    }
    return out;
  }

  function gcFraction(seq) {
    if (!seq.length) return 0;
    var n = 0, i;
    for (i = 0; i < seq.length; i++) if ("GC".indexOf(seq.charAt(i)) !== -1) n++;
    return n / seq.length;
  }

  function maxHomopolymer(seq) {
    var best = seq.length ? 1 : 0, run = 1, i;
    for (i = 1; i < seq.length; i++) {
      run = seq.charAt(i) === seq.charAt(i - 1) ? run + 1 : 1;
      if (run > best) best = run;
    }
    return best;
  }

  /** Longest stretch of `a` that can pair with `b` inside one molecule. */
  function maxComplementaryRun(a, b) {
    var rc = reverseComplement(b), best = 0, i, j, k;
    for (i = 0; i < a.length; i++) {
      for (j = 0; j < rc.length; j++) {
        k = 0;
        while (i + k < a.length && j + k < rc.length &&
               a.charAt(i + k) === rc.charAt(j + k)) k++;
        if (k > best) best = k;
      }
    }
    return best;
  }

  function translate(seq) {
    var out = "", i;
    for (i = 0; i + 2 < seq.length; i += 3) out += CODONS[seq.substr(i, 3)] || "?";
    return out;
  }

  /* ------------------------------------------------------------------ *
   * editors.json
   * ------------------------------------------------------------------ */

  /**
   * Validate editors.json. Returns an array of problem strings; empty is good.
   * The scaffold invariants are checked here because an effector whose repeats
   * break the box rules would silently produce an unorderable tigRNA.
   */
  function validateEditors(data) {
    var problems = [];
    if (!data || typeof data !== "object") return ["editors.json is not an object"];
    if (!Array.isArray(data.editors) || !data.editors.length)
      problems.push("editors.json has no editors array");
    if (!Array.isArray(data.sources))
      problems.push("editors.json has no sources array");

    var sourceKeys = {};
    (data.sources || []).forEach(function (s) {
      if (!s.key) problems.push("a source has no key");
      sourceKeys[s.key] = true;
    });

    var seen = {};
    (data.editors || []).forEach(function (e) {
      var id = e.id || "(unnamed)";
      if (!e.id) problems.push("an editor has no id");
      if (seen[e.id]) problems.push(id + ": duplicate id");
      seen[e.id] = true;

      if (typeof e.spacerLen !== "number" || e.spacerLen < 4)
        problems.push(id + ": spacerLen must be a number >= 4");
      if (typeof e.stagger !== "number" || e.stagger < 0)
        problems.push(id + ": stagger must be a number >= 0");
      if (typeof e.maxGap !== "number" || e.maxGap < 0)
        problems.push(id + ": maxGap must be a number >= 0");

      var sc = e.scaffold;
      if (!sc || typeof sc !== "object") {
        problems.push(id + ": no scaffold block");
      } else {
        if (typeof sc.fiveEdge !== "string" || !endsWith(sc.fiveEdge, BOX_C))
          problems.push(id + ": scaffold.fiveEdge must end with box C (" + BOX_C + ")");
        if (typeof sc.loop !== "string" ||
            sc.loop.indexOf(BOX_D) !== 0 || !endsWith(sc.loop, BOX_C))
          problems.push(id + ": scaffold.loop must start with box D (" + BOX_D +
                        ") and end with box C (" + BOX_C + ")");
        if (typeof sc.threeEdge !== "string" || sc.threeEdge.indexOf(BOX_D) !== 0)
          problems.push(id + ": scaffold.threeEdge must start with box D (" + BOX_D + ")");
        if (sc.fiveEdge && sc.loop && sc.threeEdge &&
            typeof e.spacerLen === "number" && typeof e.matureLen === "number") {
          var built = sc.fiveEdge.length + sc.loop.length + sc.threeEdge.length +
                      2 * e.spacerLen;
          if (built !== e.matureLen)
            problems.push(id + ": scaffold parts plus two spacers give " + built +
                          " nt but matureLen says " + e.matureLen);
        }
      }
      if (e.source && !sourceKeys[e.source])
        problems.push(id + ": source '" + e.source + "' is not in sources");
    });
    return problems;
  }

  function endsWith(s, suffix) {
    return s.length >= suffix.length &&
           s.lastIndexOf(suffix) === s.length - suffix.length;
  }

  /* ------------------------------------------------------------------ *
   * tigRNA assembly and decomposition
   * ------------------------------------------------------------------ */

  function buildTigrna(editor, spacerA, spacerB) {
    var sc = editor.scaffold;
    var a = toRna(spacerA), b = toRna(spacerB);
    if (a.length !== editor.spacerLen || b.length !== editor.spacerLen)
      throw new Error("each spacer must be " + editor.spacerLen + " nt for " + editor.id);
    return sc.fiveEdge + a + sc.loop + b + sc.threeEdge;
  }

  /** The variable cassette: spacer A + loop repeat + spacer B.
      The edge repeats stay in the U6 scaffold vector, so this is what is
      cloned in — as two annealed oligos by Golden Gate, per the paper. */
  function cassette(editor, spacerA, spacerB, asRna) {
    var seq = toRna(spacerA) + editor.scaffold.loop + toRna(spacerB);
    return asRna ? seq : toDna(seq);
  }

  function decomposeTigrna(editor, tigrna) {
    var sc = editor.scaffold, seq = toRna(cleanSequence(tigrna));
    if (seq.length !== editor.matureLen)
      throw new Error("a " + editor.id + " tigRNA is " + editor.matureLen +
                      " nt; got " + seq.length);
    if (seq.indexOf(sc.fiveEdge) !== 0)
      throw new Error("does not start with the " + editor.id +
                      " 5' edge-repeat half (" + sc.fiveEdge + ")");
    if (!endsWith(seq, sc.threeEdge))
      throw new Error("does not end with the " + editor.id +
                      " 3' edge-repeat half (" + sc.threeEdge + ")");
    var startA = sc.fiveEdge.length;
    var spacerA = seq.substr(startA, editor.spacerLen);
    var loop = seq.substr(startA + editor.spacerLen, sc.loop.length);
    if (loop !== sc.loop)
      throw new Error("expected the loop repeat " + sc.loop +
                      " between the spacers; found " + loop);
    var spacerB = seq.substr(startA + editor.spacerLen + sc.loop.length,
                             editor.spacerLen);
    return { spacerA: spacerA, spacerB: spacerB, loop: loop,
             fiveEdge: sc.fiveEdge, threeEdge: sc.threeEdge };
  }

  /* ------------------------------------------------------------------ *
   * Geometry
   * ------------------------------------------------------------------ */

  /**
   * Spacers for one duplex window.
   *
   * A spacer is written as it reads along the strand it does NOT pair with,
   * matching the deposited CXCR4 construct. Orientation '-' programs the same
   * duplex from the other strand, which swaps the two spacers' roles — the
   * TasR dimer binds them pseudo-symmetrically, but only '+' matches the
   * published construct, so the two are offered and not assumed equal.
   */
  function spacersForWindow(win, orientation, spacerLen, gap) {
    gap = gap || 0;
    if (win.length !== 2 * spacerLen + gap)
      throw new Error("window is " + win.length + " nt, expected " +
                      (2 * spacerLen + gap));
    var halfA = win.substr(0, spacerLen);
    var halfB = win.substr(spacerLen + gap);
    if (orientation === "+") return { spacerA: halfA, spacerB: reverseComplement(halfB) };
    if (orientation === "-") return { spacerA: reverseComplement(halfB), spacerB: halfA };
    throw new Error("orientation must be '+' or '-'");
  }

  /** Cut point, nicks and overhang for a site at [start, end). */
  function geometry(start, end, spacerLen, gap, stagger) {
    gap = gap || 0;
    var cut = start + spacerLen + Math.floor(gap / 2) - 1;
    var half = Math.floor(stagger / 2);
    return {
      cutPoint: cut,
      nickBottom: cut - half,
      nickTop: cut + half,
      overhang: stagger > 0 ? [cut - half + 1, cut + half] : null,
      overhangLen: stagger > 0 ? stagger : 0
    };
  }

  function seedIndices(start, end, spacerLen) {
    var out = [], p;
    for (p = SEED_SPAN[0]; p <= SEED_SPAN[1]; p++) {
      if (p <= spacerLen) { out.push(start + p - 1); out.push(end - p); }
    }
    out.sort(function (x, y) { return x - y; });
    return out;
  }

  /* ------------------------------------------------------------------ *
   * Off-target scanning, within a supplied sequence
   * ------------------------------------------------------------------ */

  /** Top-strand duplex a tigRNA programs; N for any gap base.
      Off-target identity depends only on this duplex, not on which spacer is
      A, so both orientations of a window share one scan. */
  function duplexForSpacers(spacerA, spacerB, gap) {
    var pad = "", i;
    for (i = 0; i < (gap || 0); i++) pad += "N";
    return toDna(spacerA) + pad + reverseComplement(toDna(spacerB));
  }

  function splitMismatches(probe, observed, spacerLen, gap) {
    var mmA = [], mmB = [], total = probe.length, i;
    for (i = 0; i < total; i++) {
      if (probe.charAt(i) === "N") continue;
      if (probe.charAt(i) === observed.charAt(i)) continue;
      if (i < spacerLen) mmA.push(i + 1);
      else if (i >= spacerLen + (gap || 0)) mmB.push(total - i);
    }
    mmB.sort(function (x, y) { return x - y; });
    return { a: mmA, b: mmB };
  }

  function strandScore(mismatches, weights) {
    var score = 1, i, w;
    for (i = 0; i < mismatches.length; i++) {
      w = weights[mismatches[i]];
      score *= (typeof w === "number" ? w : 0.5);
    }
    return score;
  }

  function seedIntact(mmA, mmB, spacerLen) {
    var i, p;
    for (i = 0; i < mmA.length; i++) {
      p = mmA[i];
      if (p >= SEED_SPAN[0] && p <= Math.min(SEED_SPAN[1], spacerLen)) return false;
    }
    for (i = 0; i < mmB.length; i++) {
      p = mmB[i];
      if (p >= SEED_SPAN[0] && p <= Math.min(SEED_SPAN[1], spacerLen)) return false;
    }
    return true;
  }

  function categorise(nMismatch, dsb, nick) {
    if (nMismatch === 0) return "identical";
    if (dsb >= 0.10) return "cleavage-risk";
    if (nick >= 0.30) return "nick-risk";
    return "low";
  }

  /**
   * Scan one sequence for sites matching `duplex`.
   *
   * Both orientations are searched: a duplex read from the other strand is the
   * same physical duplex, so the same tigRNA binds it.
   */
  function scanSequence(duplex, seq, opts) {
    opts = opts || {};
    var spacerLen = opts.spacerLen || 9;
    var gap = opts.gap || 0;
    var maxMismatches = typeof opts.maxMismatches === "number" ? opts.maxMismatches : 4;
    var weights = opts.weights || POSITION_WEIGHTS;
    var width = duplex.length;
    var hits = [], probes = [["+", duplex], ["-", reverseComplement(duplex)]];
    var pi, start, observed, split, dsb, nick, sa, sb;

    for (pi = 0; pi < probes.length; pi++) {
      for (start = 0; start + width <= seq.length; start++) {
        observed = seq.substr(start, width);
        if (observed.indexOf("N") !== -1) continue;
        split = splitMismatches(probes[pi][1], observed, spacerLen, gap);
        if (split.a.length + split.b.length > maxMismatches) continue;
        sa = strandScore(split.a, weights);
        sb = strandScore(split.b, weights);
        dsb = sa * sb;
        nick = Math.max(sa, sb);
        hits.push({
          start: start,
          strand: probes[pi][0],
          matched: observed,
          mismatchesA: split.a,
          mismatchesB: split.b,
          nMismatches: split.a.length + split.b.length,
          scoreA: sa,
          scoreB: sb,
          dsbScore: dsb,
          nickScore: nick,
          seedIntact: seedIntact(split.a, split.b, spacerLen),
          category: categorise(split.a.length + split.b.length, dsb, nick)
        });
      }
    }
    hits.sort(function (x, y) { return y.dsbScore - x.dsbScore; });
    return hits;
  }

  function summariseHits(hits) {
    var s = { identical: 0, cleavageRisk: 0, nickRisk: 0, low: 0, worst: 0 }, i, h;
    for (i = 0; i < hits.length; i++) {
      h = hits[i];
      if (h.category === "identical") s.identical++;
      else if (h.category === "cleavage-risk") {
        s.cleavageRisk++;
        if (h.dsbScore > s.worst) s.worst = h.dsbScore;
      } else if (h.category === "nick-risk") s.nickRisk++;
      else s.low++;
    }
    var extra = Math.max(0, s.identical - 1);
    s.specificity = 1 / (1 + 10 * extra + s.worst + 0.05 * s.cleavageRisk);
    s.hits = hits;
    return s;
  }

  /* ------------------------------------------------------------------ *
   * Repair outcomes
   * ------------------------------------------------------------------ */

  /**
   * Microhomology arms spanning a staggered break.
   *
   * Adapted from the standard MMEJ deletion predictor (Bae et al. 2014) to
   * this geometry: the break is taken at the half-site junction and arms are
   * searched across the overhang. The weighting constants are inherited from
   * that Cas9-derived predictor and have NOT been refit for a staggered
   * 3'-overhang break — treat the ordering as informative, the absolute
   * percentages as not.
   */
  function microhomology(seq, cutPoint, stagger, windowSize) {
    windowSize = windowSize || 35;
    var leftStart = Math.max(0, cutPoint + 1 - windowSize);
    var rightEnd = Math.min(seq.length, cutPoint + 1 + windowSize);
    var left = seq.substring(leftStart, cutPoint + 1);
    var right = seq.substring(cutPoint + 1, rightEnd);
    var arms = [], seen = {}, armLen, i, j, motif, del, gc, at, score, key;

    for (armLen = MIN_ARM; armLen <= Math.min(left.length, right.length); armLen++) {
      for (i = 0; i + armLen <= left.length; i++) {
        motif = left.substr(i, armLen);
        for (j = 0; j + armLen <= right.length; j++) {
          if (right.substr(j, armLen) !== motif) continue;
          del = left.length - i + j;
          if (del <= 0) continue;
          key = motif + ":" + i + ":" + j;
          if (seen[key]) continue;
          seen[key] = true;
          gc = 0;
          for (var k = 0; k < motif.length; k++)
            if ("GC".indexOf(motif.charAt(k)) !== -1) gc++;
          at = armLen - gc;
          score = 100 * Math.exp(-del / LENGTH_WEIGHT) * (at + 2 * gc);
          arms.push({ arm: motif, deletionLength: del, score: score,
                      inFrame: del % 3 === 0 });
        }
      }
    }

    var total = 0, oof = 0;
    arms.forEach(function (a) { total += a.score; if (!a.inFrame) oof += a.score; });
    arms.sort(function (x, y) { return y.score - x.score; });

    var overhang = "";
    if (stagger > 0) {
      var lo = cutPoint - Math.floor(stagger / 2) + 1;
      var hi = cutPoint + Math.floor(stagger / 2);
      overhang = seq.substring(Math.max(0, lo), hi + 1);
    }

    return {
      arms: arms,
      topArms: arms.slice(0, 5),
      outOfFrame: total ? 100 * oof / total : 0,
      totalScore: total,
      overhangSeq: overhang,
      dominantDeletion: arms.length ? arms[0].deletionLength : null
    };
  }

  /* ------------------------------------------------------------------ *
   * Design
   * ------------------------------------------------------------------ */

  /**
   * Enumerate, score and rank tigRNA designs over `seq`.
   *
   * With no PAM to anchor on this is every window of the right size, in each
   * requested orientation — a 1-kb exon gives roughly 2000 candidates — so the
   * ranking is what does the work, not the search.
   *
   * options:
   *   gaps                 array of half-site gaps to consider, default [0]
   *   orientations         default ["+"]
   *   cdsStart, cdsEnd     0-based half-open coding interval for frame scoring
   *   cdsTotalLen          total CDS length in bp
   *   cdsOffsetInCds       bases of CDS preceding cdsStart
   *   maxMismatches        off-target budget within the supplied sequence
   *   top                  how many to return, default 25
   */
  function designGuides(seq, editor, options) {
    var opts = options || {};
    var gaps = opts.gaps && opts.gaps.length ? opts.gaps : [0];
    var orientations = opts.orientations && opts.orientations.length
      ? opts.orientations : ["+"];
    var spacerLen = editor.spacerLen;
    var stagger = typeof opts.stagger === "number" ? opts.stagger : editor.stagger;
    var top = typeof opts.top === "number" ? opts.top : 25;
    var maxMismatches = typeof opts.maxMismatches === "number" ? opts.maxMismatches : 4;

    var results = [], rejected = [], scanCache = {};
    var gi, start, oi, width, win, pair, geo, cand, duplex;

    for (gi = 0; gi < gaps.length; gi++) {
      width = 2 * spacerLen + gaps[gi];
      for (start = 0; start + width <= seq.length; start++) {
        win = seq.substr(start, width);
        if (/[^ACGT]/.test(win)) continue;
        for (oi = 0; oi < orientations.length; oi++) {
          pair = spacersForWindow(win, orientations[oi], spacerLen, gaps[gi]);
          geo = geometry(start, start + width, spacerLen, gaps[gi], stagger);
          cand = {
            editor: editor.id,
            start: start,
            end: start + width,
            orientation: orientations[oi],
            gap: gaps[gi],
            spacerA: pair.spacerA,
            spacerB: pair.spacerB,
            duplex: win,
            spacerLen: spacerLen,
            stagger: stagger,
            cutPoint: geo.cutPoint,
            nickTop: geo.nickTop,
            nickBottom: geo.nickBottom,
            overhang: geo.overhang,
            overhangLen: geo.overhangLen,
            warnings: [],
            components: {}
          };

          cand.tigrna = buildTigrna(editor, pair.spacerA, pair.spacerB);
          cand.cassette = cassette(editor, pair.spacerA, pair.spacerB, false);

          /* Hard filter: a run of four or more T's in the transcribed
             cassette risks terminating a Pol III (U6) transcript. */
          if (cand.cassette.indexOf("TTTT") !== -1) {
            cand.rejected = "four or more consecutive T residues in the " +
              "transcribed cassette risk terminating Pol III transcription";
            rejected.push(cand);
            continue;
          }

          if (opts.variantPositions) {
            var hitVar = false, vi;
            for (vi = cand.start; vi < cand.end; vi++)
              if (opts.variantPositions[vi]) { hitVar = true; break; }
            if (hitVar) {
              cand.rejected = "overlaps a supplied variant position; a " +
                "mismatch here can abolish cleavage";
              rejected.push(cand);
              continue;
            }
          }

          scoreComposition(cand);
          scoreStructure(cand);
          scorePosition(cand, opts);

          cand.outcome = microhomology(seq, cand.cutPoint, stagger);
          cand.components.frameshift = cand.outcome.outOfFrame / 100;
          cand.outOfFrame = cand.outcome.outOfFrame;

          duplex = duplexForSpacers(pair.spacerA, pair.spacerB, gaps[gi]);
          if (!scanCache[duplex]) {
            scanCache[duplex] = summariseHits(scanSequence(duplex, seq, {
              spacerLen: spacerLen, gap: gaps[gi], maxMismatches: maxMismatches
            }));
          }
          cand.local = scanCache[duplex];
          cand.components.specificity = cand.local.specificity;
          if (cand.local.identical > 1)
            cand.warnings.push("the target duplex occurs " + cand.local.identical +
              " times in the sequence you pasted");
          if (cand.local.cleavageRisk)
            cand.warnings.push(cand.local.cleavageRisk + " site(s) in the pasted " +
              "sequence keep both seeds and score as cleavage risks");

          cand.score = totalScore(cand);
          results.push(cand);
        }
      }
    }

    results.sort(function (x, y) { return y.score - x.score; });
    return { guides: results.slice(0, top), total: results.length,
             rejected: rejected.length, all: results };
  }

  function scoreComposition(cand) {
    var score = 1, spacers = [["A", cand.spacerA], ["B", cand.spacerB]], i, gc, run;
    for (i = 0; i < spacers.length; i++) {
      gc = gcFraction(spacers[i][1]);
      if (gc < 0.22 || gc > 0.78) {
        score *= 0.4;
        cand.warnings.push("spacer " + spacers[i][0] + " GC is " +
          Math.round(100 * gc) + "%, outside 22-78%");
      } else if (gc < 0.33 || gc > 0.67) {
        score *= 0.8;
      }
      run = maxHomopolymer(spacers[i][1]);
      if (run > MAX_HOMOPOLYMER) {
        score *= 0.5;
        cand.warnings.push("spacer " + spacers[i][0] + " has a " + run +
          "-base homopolymer run");
      }
    }
    cand.components.composition = score;
    cand.gcA = gcFraction(cand.spacerA);
    cand.gcB = gcFraction(cand.spacerB);
    return score;
  }

  function scoreStructure(cand) {
    /* Both spacers sit in one 36-nt molecule, so spacer A complementary to
       spacer B can pair internally and compete with target binding. There is
       no Cas9 analogue for this. */
    var pairing = maxComplementaryRun(cand.spacerA, cand.spacerB);
    cand.selfPairing = pairing;
    var score = 1;
    if (pairing > MAX_SELF_PAIRING) {
      score = Math.max(0.1, 1 - 0.2 * (pairing - MAX_SELF_PAIRING));
      cand.warnings.push("spacer A and spacer B share a " + pairing +
        " bp complementary stretch and sit in the same tigRNA, so they may " +
        "pair internally");
    }
    cand.components.structure = score;
    return score;
  }

  function scorePosition(cand, opts) {
    if (typeof opts.cdsStart !== "number" || !opts.cdsTotalLen) return;
    if (cand.cutPoint < opts.cdsStart || cand.cutPoint >= opts.cdsEnd) {
      cand.components.position = 0.2;
      cand.warnings.push("cut falls outside the coding interval you gave");
      return;
    }
    var posInCds = (opts.cdsOffsetInCds || 0) + (cand.cutPoint - opts.cdsStart);
    var frac = posInCds / opts.cdsTotalLen;
    cand.fractionThroughCds = frac;
    cand.codon = Math.floor(posInCds / 3) + 1;
    if (frac < 0.03) cand.components.position = 0.5;
    else if (frac <= 0.60) cand.components.position = 1;
    else if (frac <= 0.80) cand.components.position = 0.6;
    else cand.components.position = 0.25;
  }

  function totalScore(cand) {
    var sum = 0, available = 0, name;
    for (name in SCORE_WEIGHTS) {
      if (!SCORE_WEIGHTS.hasOwnProperty(name)) continue;
      if (typeof cand.components[name] === "number") {
        sum += SCORE_WEIGHTS[name] * cand.components[name];
        available += SCORE_WEIGHTS[name];
      }
    }
    return available ? 100 * sum / available : 0;
  }

  /** The matching CRISPResso2 command, so analysis uses the same geometry. */
  function crispressoCommand(cand, amplicon, fastq, name) {
    return "CRISPResso -r1 " + (fastq || "reads.fastq") +
      " -a " + (amplicon || "AMPLICON") +
      " --tigr_guide " + cand.spacerA + "+" + cand.spacerB +
      " --tigr_guide_name " + (name || "guide") +
      " --ignore_substitutions";
  }

  return {
    BOX_C: BOX_C,
    BOX_D: BOX_D,
    NICK_POSITION: NICK_POSITION,
    SEED_SPAN: SEED_SPAN,
    POSITION_WEIGHTS: POSITION_WEIGHTS,
    SCORE_WEIGHTS: SCORE_WEIGHTS,
    reverseComplement: reverseComplement,
    toRna: toRna,
    toDna: toDna,
    cleanSequence: cleanSequence,
    badCharacters: badCharacters,
    gcFraction: gcFraction,
    maxHomopolymer: maxHomopolymer,
    maxComplementaryRun: maxComplementaryRun,
    translate: translate,
    validateEditors: validateEditors,
    buildTigrna: buildTigrna,
    cassette: cassette,
    decomposeTigrna: decomposeTigrna,
    spacersForWindow: spacersForWindow,
    geometry: geometry,
    seedIndices: seedIndices,
    duplexForSpacers: duplexForSpacers,
    scanSequence: scanSequence,
    summariseHits: summariseHits,
    microhomology: microhomology,
    designGuides: designGuides,
    crispressoCommand: crispressoCommand
  };
});
