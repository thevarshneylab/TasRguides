#!/usr/bin/env node
/*
 * Stamp a content hash onto the asset URLs in index.html.
 *
 * GitHub Pages revalidates index.html far more eagerly than it revalidates the
 * files index.html references. Without a version on those URLs a visitor can
 * end up with new HTML and a cached old script — the page then looks updated
 * but behaves like the previous release, which is worse than an obviously
 * stale page because nothing appears wrong.
 *
 *   node tools/stamp.js          rewrite index.html with the current hash
 *   node tools/stamp.js --check  exit non-zero if it is out of date (CI)
 */
"use strict";

const fs = require("fs");
const path = require("path");
const crypto = require("crypto");

const root = path.join(__dirname, "..");
const PAGE = path.join(root, "index.html");

/* Every file index.html loads and the browser may cache independently. */
const ASSETS = ["tasr.js", "app.js", "editors.json"];

function hashAssets() {
  const hash = crypto.createHash("sha256");
  for (const name of ASSETS) {
    hash.update(name);
    hash.update(fs.readFileSync(path.join(root, name)));
  }
  return hash.digest("hex").slice(0, 10);
}

/** Rewrite every `asset` / `asset?v=...` reference to carry `version`. */
function stamp(html, version) {
  let out = html;
  for (const name of ASSETS) {
    const escaped = name.replace(/\./g, "\\.");
    const pattern = new RegExp('(["\'(])' + escaped + '(\\?v=[A-Za-z0-9]+)?(["\')])', "g");
    out = out.replace(pattern, '$1' + name + "?v=" + version + '$3');
  }
  return out;
}

const version = hashAssets();
const html = fs.readFileSync(PAGE, "utf8");
const stamped = stamp(html, version);

if (process.argv.includes("--check")) {
  if (stamped !== html) {
    console.error("index.html asset versions are out of date.\n" +
                  "Run `node tools/stamp.js` and commit the result.");
    process.exit(1);
  }
  console.log("index.html asset versions are current (" + version + ")");
} else {
  if (stamped === html) {
    console.log("index.html already current (" + version + ")");
  } else {
    fs.writeFileSync(PAGE, stamped);
    console.log("stamped index.html with " + version);
  }
}
