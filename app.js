/* TasR Guide Designer — browser UI. Design logic lives in tasr.js. */
(function () {
  "use strict";

  /* The version stamped onto this script's own URL by tools/stamp.js, passed
     on to anything this script fetches so a cached copy of one asset can
     never be paired with a fresh copy of another. */
  var ASSET_VERSION = (function () {
    var tag = document.currentScript || document.querySelector('script[src*="app.js"]');
    var match = tag && tag.src && tag.src.match(/[?&]v=([A-Za-z0-9]+)/);
    return match ? match[1] : "";
  })();
  var versioned = function (url) {
    return ASSET_VERSION ? url + "?v=" + ASSET_VERSION : url;
  };

  /* Real GRCz11 sequence: zebrafish tyr exon 1 region, chr15:43,799,258-43,800,457.
     The ATG sits at base 84 and the CDS is 1596 bp. Pigmentation makes tyr the
     classic visible-phenotype target in zebrafish. */
  var EXAMPLE_SEQ = "CGGTGTGTGTAAAGCCTCTCCGGTGTGTGTGAAGCGTCTCCGGTGTGTGTGAAGCCTCTCACTCTCCTCGACTCTTCATCATCATGTCTCTCCATCTCCTCCTCTTCTTCTTCCTCCAGCTCTTCAGCTCGTCTCTCCAGCAGTTCCCCCGAGTCTGCACCTCCCCAGAAGTCCTCCAGTCCAAACGCTGCTGTCCAGTCTGGCCCGGCGACGGCTCCGTGTGCGGCGTCCAGTCAGGTCGAGGGTTCTGTCAGGACGTCCTGGTGTCCGACCTTCCCAACGGGCCGCAGTATCCTCACTCAGGAGTGGACGATCGAGAGCGATGGCCTTTAGTGTTTTACAACCAAACCTGCCAGTGCGCCGGAAACTACATGGGGTTTGATTGCGGCGAATGCAAGTTCGGCTTCTTCGGTGCCAACTGCGCAGAGAGACGCGAGTCTGTGCGCAGAAATATATTCCAGCTGTCCACTACCGAGAGGCAGAGGTTCATCTCGTACCTAAATCTGGCCAAAACCACCATAAGCCCCGATTATATGATCGTAACAGGAACGTACGCGCAGATGAACAACGGCTCCACGCCAATGTTCGCCAACATCAGTGTGTACGATTTATTCGTGTGGATGCATTATTACGTGTCCCGGGACGCTCTGCTCGGTGGGCCTGGGAATGTGTGGGCTGATATTGATTTTGCGCATGAGTCGGCGGCGTTTCTGCCTTGGCATCGGGTGTATCTGCTGTTTTGGGAGCATGAGATCCGGAAGCTGACGGGAGACTTTAACTTCACCATCCCGTACTGGGACTGGCGGGACGCGCAGGACTGTCAGGTGTGCACGGATGAGCTGATGGGGGCGCGCAGCAGCCTCAACCGCAGCCTGATCAGCCCCTCCTCTGTGTTCTCATCCTGGAAGGTAAAGCAGACTTTTATTTGACTTTTTTTAAAACAAGAATGTTAGTTCTAGGGGCGGTATGGTGGCTCAGTGGTTATCCCTATCGCTTCACAGCAAGAAGGTCACTGGTTCAAGTCCAAGTTAAATTGGTTTGAGTTGAATTGGCTGTAGTGTATGAGTGTTTGTATGAGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTGTATGTGGGAGTGTAGAGGGTATTTCCCAGTACTGGGTTGCAGCTGGAAGGGTCTCCGC";
  var EXAMPLE = { offset: 43799258, cdsStart: 84, cdsLen: 1596 };

  var CXCR4_TIGRNA = "AGCCAAAUGUACAAUGAAACCCAUUCAAACGUUGCG";

  var state = { editors: [], sources: [], scaffoldProvenance: "", result: null };

  var $ = function (id) { return document.getElementById(id); };

  function text(el, s) { el.textContent = s; return el; }

  function esc(s) {
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;")
                    .replace(/>/g, "&gt;");
  }

  /* ---------------------------------------------------------------- *
   * Boot
   * ---------------------------------------------------------------- */

  function boot() {
    fetch(versioned("editors.json"))
      .then(function (r) {
        if (!r.ok) throw new Error("HTTP " + r.status);
        return r.json();
      })
      .then(function (data) {
        var problems = TASR.validateEditors(data);
        if (problems.length) {
          showMessage("editors.json has problems and was not loaded: " +
                      problems.join("; "), true);
          return;
        }
        state.editors = data.editors;
        state.sources = data.sources || [];
        state.scaffoldProvenance = data.scaffoldProvenance || "";
        fillEditors();
      })
      .catch(function (err) {
        showMessage("Could not load editors.json (" + err.message +
                    "). If you opened this file directly from disk, serve the " +
                    "folder over HTTP instead — browsers block fetch on file:// URLs.",
                    true);
      });

    $("run").addEventListener("click", run);
    $("example").addEventListener("click", loadExample);
    $("clear").addEventListener("click", clearAll);
    $("inspectRun").addEventListener("click", runInspect);
    $("inspectExample").addEventListener("click", function () {
      $("inspectSeq").value = CXCR4_TIGRNA;
      runInspect();
    });
    $("theme").addEventListener("click", toggleTheme);
    $("seq").addEventListener("input", function () { showMessage("", false); });
  }

  function fillEditors() {
    var sel = $("editor");
    sel.innerHTML = "";
    state.editors.forEach(function (e) {
      var opt = document.createElement("option");
      opt.value = e.id;
      opt.textContent = e.id + " — " + (e.reportedEfficiency || "");
      sel.appendChild(opt);
    });
  }

  function currentEditor() {
    var id = $("editor").value;
    for (var i = 0; i < state.editors.length; i++)
      if (state.editors[i].id === id) return state.editors[i];
    return state.editors[0];
  }

  function toggleTheme() {
    var root = document.documentElement;
    var now = root.getAttribute("data-theme");
    var dark = window.matchMedia &&
               window.matchMedia("(prefers-color-scheme:dark)").matches;
    var next = now ? (now === "dark" ? "light" : "dark") : (dark ? "light" : "dark");
    root.setAttribute("data-theme", next);
  }

  function showMessage(msg, isError) {
    var box = $("inputMsg");
    box.innerHTML = "";
    if (!msg) return;
    var div = document.createElement("div");
    div.className = isError ? "alert" : "note";
    div.textContent = msg;
    box.appendChild(div);
  }

  function loadExample() {
    $("seq").value = EXAMPLE_SEQ;
    $("offset").value = EXAMPLE.offset;
    $("cdsStart").value = EXAMPLE.cdsStart;
    $("cdsLen").value = EXAMPLE.cdsLen;
    showMessage("Loaded zebrafish tyr exon 1 (GRCz11 chr15:43,799,258-43,800,457). " +
                "The ATG is at base 84; tyr knockouts lose pigment, so the " +
                "phenotype is visible in injected embryos.", false);
    run();
  }

  function clearAll() {
    $("seq").value = "";
    $("cdsStart").value = "";
    $("cdsLen").value = "";
    $("resultsPanel").hidden = true;
    showMessage("", false);
  }

  /* ---------------------------------------------------------------- *
   * Design
   * ---------------------------------------------------------------- */

  function run() {
    if (!state.editors.length) return;
    var raw = $("seq").value;
    var seq = TASR.cleanSequence(raw);
    if (seq.length < 18) {
      showMessage("Paste at least 18 bases — a TasR target is two 9-bp half-sites.", true);
      $("resultsPanel").hidden = true;
      return;
    }
    var bad = TASR.badCharacters(seq);
    if (bad.length) {
      showMessage("The sequence contains characters that are not nucleotides: " +
                  bad.join(" "), true);
      $("resultsPanel").hidden = true;
      return;
    }

    var editor = currentEditor();
    var offset = Math.max(1, parseInt($("offset").value, 10) || 1) - 1;
    var gaps = [0];
    if ($("gap1").checked) gaps.push(1);
    if ($("gap2").checked) gaps.push(2);
    gaps = gaps.filter(function (g) { return g <= editor.maxGap; });

    var opts = {
      gaps: gaps,
      orientations: $("bothOri").checked ? ["+", "-"] : ["+"],
      top: parseInt($("top").value, 10) || 25,
      maxMismatches: 4
    };

    var cdsStart = parseInt($("cdsStart").value, 10);
    var cdsLen = parseInt($("cdsLen").value, 10);
    if (cdsStart > 0 && cdsLen > 0) {
      opts.cdsStart = cdsStart - 1;
      opts.cdsEnd = Math.min(seq.length, cdsStart - 1 + cdsLen);
      opts.cdsTotalLen = cdsLen;
      opts.cdsOffsetInCds = 0;
    }

    var t0 = Date.now();
    state.result = TASR.designGuides(seq, editor, opts);
    renderGuides(seq, editor, offset, Date.now() - t0);
  }

  function renderGuides(seq, editor, offset, ms) {
    var panel = $("resultsPanel"), host = $("guides");
    host.innerHTML = "";
    panel.hidden = false;

    var r = state.result;
    text($("resultCount"),
      r.total + " candidate sites scored in " + ms + " ms" +
      (r.rejected ? " · " + r.rejected + " rejected outright" : "") +
      " · showing " + r.guides.length);

    if (!r.guides.length) {
      var none = document.createElement("div");
      none.className = "alert";
      none.textContent = "No candidate survived the filters. Every window was " +
        "rejected — most often a run of four or more T's in the cassette.";
      host.appendChild(none);
      return;
    }

    r.guides.forEach(function (g, i) {
      host.appendChild(guideCard(g, i + 1, seq, editor, offset));
    });
  }

  function guideCard(g, rank, seq, editor, offset) {
    var card = document.createElement("div");
    card.className = "guide" + (rank === 1 ? " top" : "");

    var head = document.createElement("div");
    head.className = "ghead";
    var title = document.createElement("span");
    title.className = "gtitle";
    title.textContent = "#" + rank + "  " + (offset + g.start + 1) + "-" +
      (offset + g.end) + " (" + g.orientation + ")" +
      (g.gap ? "  gap " + g.gap + " bp" : "");
    var score = document.createElement("span");
    score.className = "score";
    score.innerHTML = "score <b>" + g.score.toFixed(1) + "</b>" +
      (typeof g.codon === "number" ? " · codon " + g.codon : "");
    head.appendChild(title);
    head.appendChild(score);
    card.appendChild(head);

    card.appendChild(trackFor(g, seq));

    var dl = document.createElement("dl");
    dl.className = "kv";
    var rows = [
      ["spacer A", g.spacerA],
      ["spacer B", g.spacerB],
      ["target duplex", g.duplex],
      ["tigRNA, " + editor.matureLen + " nt", g.tigrna],
      ["cassette to clone", g.cassette],
      ["cut / nicks", (offset + g.cutPoint + 1) + " · " +
        (offset + g.nickBottom + 1) + " and " + (offset + g.nickTop + 1)],
      ["out-of-frame", g.outOfFrame.toFixed(0) + "%"],
      ["GC A / B", Math.round(100 * g.gcA) + "% / " + Math.round(100 * g.gcB) + "%"],
      ["A:B self-pairing", g.selfPairing + " bp"]
    ];
    rows.forEach(function (kv) {
      var dt = document.createElement("dt"); dt.textContent = kv[0];
      var dd = document.createElement("dd"); dd.textContent = kv[1];
      dl.appendChild(dt); dl.appendChild(dd);
    });
    card.appendChild(dl);

    var cmd = document.createElement("div");
    cmd.className = "cmd";
    var code = document.createElement("code");
    code.textContent = TASR.crispressoCommand(
      g, "<amplicon>", "reads.fastq",
      "g" + (offset + g.cutPoint + 1));
    var copy = document.createElement("button");
    copy.textContent = "Copy";
    copy.addEventListener("click", function () {
      var done = function () { copy.textContent = "Copied"; 
        setTimeout(function () { copy.textContent = "Copy"; }, 1400); };
      if (navigator.clipboard && navigator.clipboard.writeText)
        navigator.clipboard.writeText(code.textContent).then(done, done);
      else done();
    });
    cmd.appendChild(code);
    cmd.appendChild(copy);
    card.appendChild(cmd);

    if (g.warnings.length) {
      var ul = document.createElement("ul");
      ul.className = "flags";
      g.warnings.forEach(function (w) {
        var li = document.createElement("li");
        li.textContent = w;
        ul.appendChild(li);
      });
      card.appendChild(ul);
    }
    return card;
  }

  /* Monospace duplex track: half-sites coloured, overhang washed, nicks marked. */
  function trackFor(g, seq) {
    var flank = 8;
    var lo = Math.max(0, g.start - flank);
    var hi = Math.min(seq.length, g.end + flank);
    var top = seq.substring(lo, hi);
    var bottom = "";
    var comp = { A: "T", C: "G", G: "C", T: "A", N: "N" };
    for (var i = 0; i < top.length; i++) bottom += comp[top.charAt(i)] || "N";

    var cls = [];
    for (i = 0; i < top.length; i++) {
      var abs = lo + i, c = [];
      if (abs >= g.start && abs < g.start + g.spacerLen) c.push("a");
      else if (abs >= g.end - g.spacerLen && abs < g.end) c.push("b");
      if (g.overhang && abs >= g.overhang[0] && abs <= g.overhang[1]) c.push("oh");
      cls.push(c);
    }

    function paint(seqStr) {
      var out = "", i, prev = null, open = false;
      for (i = 0; i < seqStr.length; i++) {
        var key = cls[i].join(" ");
        if (key !== prev) {
          if (open) { out += "</span>"; open = false; }
          if (key) { out += '<span class="' + key + '">'; open = true; }
          prev = key;
        }
        out += esc(seqStr.charAt(i));
      }
      if (open) out += "</span>";
      return out;
    }

    function markers() {
      var row = [], i;
      for (i = 0; i < top.length; i++) row.push(" ");
      if (g.overhangLen) {
        if (g.nickTop - lo >= 0 && g.nickTop - lo < row.length)
          row[g.nickTop - lo] = "v";
        if (g.nickBottom - lo >= 0 && g.nickBottom - lo < row.length)
          row[g.nickBottom - lo] = "^";
      } else if (g.cutPoint - lo >= 0 && g.cutPoint - lo < row.length) {
        row[g.cutPoint - lo] = "v";
      }
      return row.join("");
    }

    var div = document.createElement("div");
    div.className = "track";
    div.innerHTML =
      '<span class="lbl">top      5\'-</span>' + paint(top) + "-3'\n" +
      '<span class="lbl">bottom   3\'-</span>' + paint(bottom) + "-5'\n" +
      '<span class="lbl">nicks       </span><span class="nk">' +
        esc(markers()) + "</span>\n" +
      '<span class="lbl">            ' +
        esc(g.overhangLen
          ? g.overhangLen + "-nt 3' overhang; break centred between the half-sites"
          : "blunt cut at the half-site junction") + "</span>";
    return div;
  }

  /* ---------------------------------------------------------------- *
   * tigRNA inspector
   * ---------------------------------------------------------------- */

  function runInspect() {
    var out = $("inspectOut");
    out.innerHTML = "";
    var raw = $("inspectSeq").value;
    if (!raw.trim()) return;
    if (!state.editors.length) return;

    var tried = [], parsed = null, used = null;
    for (var i = 0; i < state.editors.length; i++) {
      try {
        parsed = TASR.decomposeTigrna(state.editors[i], raw);
        used = state.editors[i];
        break;
      } catch (e) { tried.push(state.editors[i].id + ": " + e.message); }
    }

    if (!parsed) {
      var err = document.createElement("div");
      err.className = "alert";
      err.textContent = "Not recognised as a tigRNA for any configured " +
        "effector. " + tried[0];
      out.appendChild(err);
      return;
    }

    var a = TASR.toDna(parsed.spacerA), b = TASR.toDna(parsed.spacerB);
    var duplex = a + TASR.reverseComplement(b);

    var dl = document.createElement("dl");
    dl.className = "kv";
    [["scaffold", used.id],
     ["5′ edge repeat", parsed.fiveEdge],
     ["spacer A", parsed.spacerA],
     ["loop repeat", parsed.loop],
     ["spacer B", parsed.spacerB],
     ["3′ edge repeat", parsed.threeEdge],
     ["target duplex", duplex],
     ["analyse with", "--tigr_guide " + a + "+" + b]
    ].forEach(function (kv) {
      var dt = document.createElement("dt"); dt.textContent = kv[0];
      var dd = document.createElement("dd"); dd.textContent = kv[1];
      dl.appendChild(dt); dl.appendChild(dd);
    });
    out.appendChild(dl);
  }

  if (document.readyState === "loading")
    document.addEventListener("DOMContentLoaded", boot);
  else boot();
})();
