# TasR Guide Designer

tigRNA design for zebrafish genome editing with **TIGR-Tas (TasR)** nucleases — two 9-nt spacers, no PAM, and a staggered cut leaving an 8-nt 3′ overhang.

**→ [Use it here](https://thevarshneylab.github.io/TasRguides/)**

It runs entirely in your browser. Nothing is uploaded, nothing is logged, and it works offline once loaded. A command-line tool in [`python/`](python/) does the genome-wide screening a browser cannot.

---

## Why this exists

TIGR-Tas is not CRISPR-Cas, and the differences are not details:

| | SpCas9 | TasR |
|---|---|---|
| guide | one ~20-nt spacer | 36-nt tigRNA, **two** 9-nt spacers, opposite strands |
| targetable positions | NGG-adjacent only | **every position** — no PAM |
| mismatch-sensitive region | PAM-proximal end | **the middle** — each spacer's seed, at its own position 5 |
| cut | blunt | staggered, 8-nt 3′ overhang |
| unique failure mode | — | the two spacers share one molecule and can pair with **each other** |

Three of those change what a good guide is, so a Cas9 designer does not merely rank TasR guides badly — it ranks them backwards.

**Availability is never the constraint.** With no PAM, a 1-kb exon offers ~2000 candidate sites instead of ~60. The work is discrimination, not search.

**Fewer mismatches does not mean more dangerous.** Each spacer's seed is the two bases either side of its nick, and a mismatch there impairs cleavage of that strand, while distal mismatches are tolerated — in the paper's *wcaD* example one half-site paired at only 6 of 9 bp and the site was still cut. So:

| site | mismatches | seeds | verdict |
|---|---|---|---|
| `AATGTACAAACGTTTGAA` | 0 | intact | identical |
| `CATGTACAAACGTTTGGG` | **3** | intact | **cleavage risk** |
| `AATGGACAAACGTTTGAA` | **1** | broken | nick risk only |

**One good half-site can still nick.** Because each spacer licenses the nick on its own strand, a site with one intact half-site is a nicking risk even when it will not be cut. Those are counted separately — a nick is a different genotoxic liability from a double-strand break.

## The scaffold, and where it came from

Assembling a tigRNA needs the constant parts, which are not printed in the paper. They were reconstructed, and the reconstruction is checkable:

* every repeat in a TIGR array runs **box D (`UG`) … box C (`CCA`)**;
* the mature tigRNA is `[3′ half of an edge repeat] spacer A [loop repeat] spacer B [5′ half of an edge repeat]`;
* the only TasR tigRNA deposited with the paper ([Addgene 238213](https://www.addgene.org/238213/), pMIIS948-CXCR4) has the 36-nt insert `AGCCAAAUGUACAAUGAAACCCAUUCAAACGUUGCG`.

Exactly one split of that 36-mer satisfies all three motif constraints:

```
AGCCA | AAUGUACAA | UGAAACCCA | UUCAAACGU | UGCG
5′edge  spacer A     loop        spacer B   3′edge
```

`test.js` re-derives this by brute force rather than trusting the constants, and `validateEditors()` enforces the box rules on every scaffold block in `editors.json`, so a typo cannot silently produce an unorderable tigRNA.

**Confirm against your own vector before ordering oligos.** This is a reconstruction, not a transcription from a published scaffold table, and the CXCR4 spacer pair it recovers was not re-checked against the human genome.

## Worked example

Press **Load example**. It opens on real GRCz11 sequence — zebrafish *tyr* exon 1, chr15:43,799,258–43,800,457, ATG at base 84. *tyr* knockouts lose pigment, so the phenotype is visible in injected embryos.

The top design comes back as:

```
half-sites      AAAAAAAAABBBBBBBBB
top       5'-GCAGCCTGATCAGCCCCTCCTCTGTGTTCT-3'
bottom    3'-CGTCGGACTAGTCGGGGAGGAGACACAAGA-5'
nicks                    ^       v
                  8-nt 3' overhang; break centred between the half-sites
```

spacer A `TGATCAGCC`, spacer B `CAGAGGAGG`, tigRNA `AGCCAUGAUCAGCCUGAAACCCACAGAGGAGGUGCG`, and the 27-nt cassette `TGATCAGCCTGAAACCCACAGAGGAGG` to clone.

## Swapping the spacers is not cosmetic

The cassette is `spacer A + loop repeat + spacer B`, so exchanging A and B changes the sequence either side of the loop. The loop begins `UG`, so a spacer ending in `…TTT` meets that leading T and makes `TTTT` — enough to terminate a U6 transcript:

```
A/B   ACGTACTTT TGAAACCCA GTACGTACG   rejected — TTTT at the junction
B/A   GTACGTACG TGAAACCCA ACGTACTTT   ok
```

Tick *also show A/B-swapped guides* to recover sites the default orientation discards for this reason.

## Zebrafish specifics

* **Strain polymorphism is the commonest silent failure.** A guide sitting over a TU/AB/WIK SNP simply does not cut, and laboratory lines carry many. The command-line tool takes `--variants` and rejects overlapping sites outright rather than down-weighting them.
* **Ohnologs.** The teleost genome duplication leaves many genes with a paralog; `--paralog` reports cross-reactivity without penalising it, because hitting both is sometimes the goal.
* **Delivery is easier than for Cas9.** At 36 nt the tigRNA is comfortably within chemical synthesis, unlike a ~100-nt sgRNA, so the simplest route is to order it as a synthetic RNA and co-inject with TasR mRNA or protein. For a U6 plasmid route the published scaffold carries two inverted BbsI sites and the 27-nt cassette goes in by Golden Gate as two annealed oligos.
* **Pol III termination** is a hard filter, not a penalty.

## Command line, for genome-wide work

The browser scores off-targets only within the sequence you paste. For a PAM-free nuclease, genome-wide specificity is usually what decides between guides:

```bash
pip install -e ./python

tigrfish design python/examples/tyr_GRCz11_chr15_43799258_43800457.fa \
    --offset 43799257 --seq-name tyr --cds 43799341-43800166 --cds-length 1596 \
    --genome GRCz11.fa --variants TU_variants.vcf --paralog tyrp1b_cds.fa \
    --tsv tyr_designs.tsv

tigrfish inspect AGCCAAAUGUACAAUGAAACCCAUUCAAACGUUGCG
tigrfish offtarget --spacer-a TGATCAGCC --spacer-b CAGAGGAGG --genome GRCz11.fa
```

See [`python/README.md`](python/README.md).

## Closing the loop with CRISPResso2

Every design emits a matching `CRISPResso --tigr_guide A+B` command. That interface comes from [`companion/crispresso2-tigr-tas.patch`](companion/), which teaches CRISPResso2 the same two-spacer, staggered-break geometry; stock CRISPResso2 treats the 18-mer as an sgRNA, puts the quantification window outside the break, and undercounts editing several-fold while missing every insertion.

`python/tests/test_crispresso_consistency.py` imports the patched module and asserts the two tools compute identical cut points, nick positions, overhang intervals and seed definitions across gaps 0–2 and staggers 0/8/10, so design and analysis cannot drift apart.

Verified round trip on the *tyr* example: predicted cut at amplicon position **131**; CRISPResso2 reported **131**, nicks 127/135, 8-nt overhang; 588 of 589 simulated indels recovered (2.94% against a 2.945% truth).

## Honest limits

* **The off-target weights are a heuristic, not a fitted model.** No TasR mismatch-tolerance dataset has been published, so `POSITION_WEIGHTS` encodes the paper's qualitative statements and nothing more. Raw per-half-site mismatch positions are always reported so you can substitute your own model.
* **The stagger width rests on a paper that contradicts itself.** The Results give 8-nt 3′ overhangs; the structure section implies 10. Both readings put the break midpoint on the half-site junction, so designs are unaffected — the `TasR-10nt-stagger` entry exists if your own end-mapping says 10.
* **Repair-outcome weights are inherited from a Cas9-derived MMEJ predictor** and have not been refit for a staggered 3′-overhang break. Treat the ordering as informative and the absolute out-of-frame percentages as not.
* **Only one spacer orientation is experimentally grounded.** The TasR dimer binds the two spacers pseudo-symmetrically, so the A/B-swapped guide should work, but only the default convention matches the deposited construct.
* **Published efficiencies are low** — 0.8% (TaTasR) to 3.6% (ParTasR) in HEK293FT, unoptimised. **Nothing is published on TasR activity in zebrafish embryos.** Plan injections and screening accordingly, and always sequence a matched uninjected control.
* **Not included:** nuclease-dead TasR activation. A dParTasR-based activator has been reported ([PMC13526431](https://pmc.ncbi.nlm.nih.gov/articles/PMC13526431/)), but that paper was not read for this tool, so no parameters from it are shipped. Adding it is an `editors.json` entry with `stagger: 0`.

## Development

```bash
node test.js                  # 94 checks, no dependencies
node tools/stamp.js           # re-stamp asset versions after editing a script
cd python && pytest           # 87 checks
```

`editors.json` is the only place effector parameters live; adding an effector needs no code change. Run `node test.js` afterwards — it validates the file and enforces the box C / box D scaffold rules.

## Reference

Faure G, Saito M, Wilkinson ME, et al. *TIGR-Tas: A family of modular RNA-guided DNA-targeting systems in prokaryotes and their viruses.* Science 2025;387:eadv9789. [doi:10.1126/science.adv9789](https://doi.org/10.1126/science.adv9789)

MIT licensed.
