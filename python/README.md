# tigrfish — command-line TasR design

TasR (TIGR-Tas) tigRNA guide design for zebrafish.

TIGR-Tas is not CRISPR-Cas. The guide is a 36 nt **tigRNA** carrying **two** 9 nt
spacers that pair with **opposite strands** of an 18 bp target, there is **no
PAM**, and cleavage leaves an **8 nt 3′ overhang**. Each of those differences
changes how a guide should be chosen, so a Cas9 designer gives wrong answers
here — not merely suboptimal ones.

Reference: Faure G, Saito M, et al., *TIGR-Tas: A family of modular RNA-guided
DNA-targeting systems in prokaryotes and their viruses*, Science 387:eadv9789
(2025). <https://doi.org/10.1126/science.adv9789>

---

> This is the command-line half of **TasR Guide Designer**. For quick work
> in a browser, with no install, use the web app:
> <https://thevarshneylab.github.io/TasRguides/>. Come here when you need
> genome-wide off-target screening, VCF filtering or batch output — a
> browser cannot scan GRCz11.


## Why TasR design is a different problem

| | SpCas9 | TasR |
|---|---|---|
| guide | one ~20 nt spacer | 36 nt tigRNA, two 9 nt spacers, opposite strands |
| targetable positions | only NGG-adjacent | **every position** — no PAM |
| mismatch-sensitive region | PAM-proximal end | **the middle**: each spacer's seed, at its own position 5 |
| cut | blunt | staggered, 8 nt 3′ overhang |
| failure mode unique to it | — | the two spacers share one molecule and can pair with **each other** |

Three consequences drive this tool:

**1. Ranking, not searching.** With no PAM, a 1 kb exon offers ~2000 candidate
sites instead of ~60. Availability is never the constraint; discrimination is.

**2. Fewer mismatches does not mean more dangerous.** Each spacer's seed is the
two bases either side of its nick, and a mismatch there impairs cleavage of that
strand, while distal mismatches are tolerated — in the paper's *wcaD* example one
half-site paired at only 6 of 9 bp and the site was still cut. So the off-target
that matters is the one with **intact seeds and mismatches out at the spacer
ends**. A total-mismatch count inverts the ranking:

```
$ tigrfish offtarget --spacer-a AATGTACAA --spacer-b TTCAAACGT --genome g.fa
matched_seq         n_mismatches  seed_intact  dsb_score  category
AATGTACAAACGTTTGAA  0             yes          1.0000     identical
CATGTACAAACGTTTGGG  3             yes          0.2940     cleavage-risk      <- 3 mismatches, risky
AATGGACAAACGTTTGAA  1             no           0.0200     nick-risk          <- 1 mismatch, safer
```

**3. One good half-site can still nick.** Because each spacer licenses the nick
on its own strand, a site with one intact half-site is a nicking risk even when
it will not be cut. Those are counted separately from cleavage risks, since a
nick is a different genotoxic liability.

## The scaffold, and where it came from

Assembling a tigRNA needs the constant parts, which are not printed in the
paper. They were reconstructed rather than guessed, and the reconstruction is
checkable:

* every repeat in a TIGR array runs **box D (`UG`) … box C (`CCA`)**;
* the mature tigRNA is `[3′ half of an edge repeat] spacer A [loop repeat] spacer B [5′ half of an edge repeat]`;
* the only TasR tigRNA deposited with the paper (Addgene **238213**,
  pMIIS948-CXCR4) has the 36 nt insert `AGCCAAAUGUACAAUGAAACCCAUUCAAACGUUGCG`.

Exactly one split of that 36-mer satisfies all three motif constraints:

```
AGCCA | AAUGUACAA | UGAAACCCA | UUCAAACGU | UGCG
5′edge  spacer A     loop        spacer B   3′edge
```

`tests/test_scaffold.py` re-derives this by brute force rather than trusting the
constants, and asserts the result rebuilds the deposited tigRNA exactly.

**Caveat:** the constant parts are a reconstruction, not a transcription from a
published scaffold table, and the CXCR4 spacer pair recovered above was not
re-checked against the human genome. Confirm against your own vector before
ordering, with `tigrfish inspect`:

```bash
tigrfish inspect AGCCAAAUGUACAAUGAAACCCAUUCAAACGUUGCG
```

## Zebrafish specifics

* **Strain polymorphism is the commonest silent failure.** A guide sitting over
  a TU/AB/WIK SNP simply does not cut, and laboratory lines carry many. Pass
  `--variants` and overlapping sites are rejected outright, not down-weighted.
* **Ohnologs.** The teleost genome duplication leaves many genes with a
  paralog. `--paralog` reports cross-reactivity without penalising it, because
  hitting both is sometimes the goal.
* **Delivery is easier than for Cas9.** At 36 nt the tigRNA is comfortably
  within chemical synthesis, unlike a ~100 nt sgRNA, so the simplest route is to
  order it as a synthetic RNA and co-inject with TasR mRNA or protein. For a U6
  plasmid route the published scaffold carries two inverted BbsI sites and the
  27 nt cassette goes in by Golden Gate as two annealed oligos.
* **Pol III termination** is a hard filter: four or more consecutive T's
  anywhere in the transcribed cassette can terminate a U6 transcript.

## Install

```bash
pip install -e ./python
cd python && pytest     # 87 tests
```

No dependencies beyond the standard library.

## Use

```bash
# rank guides in an exon, with frameshift scoring
tigrfish design tyr_exon1.fa --offset 43799257 --seq-name tyr \
    --cds 43799341-43800166 --cds-length 1596 --top 10

# the version that actually decides anything: screen against the genome
tigrfish design tyr_exon1.fa --genome GRCz11.fa \
    --variants TU_variants.vcf --paralog tyrp1b_cds.fa \
    --tsv tyr_designs.tsv

# assemble or take apart a tigRNA
tigrfish build --spacer-a TGATCAGCC --spacer-b CAGAGGAGG
tigrfish inspect AGCCAUGAUCAGCCUGAAACCCACAGAGGAGGUGCG

# off-target scan for one guide
tigrfish offtarget --spacer-a TGATCAGCC --spacer-b CAGAGGAGG --genome GRCz11.fa
```

Each design prints the site, both nicks, the overhang, the 36 nt tigRNA, the
27 nt cloning cassette — and the CRISPResso2 command to analyse the edit
afterwards.

## Closing the loop with CRISPResso2

Every design emits a matching `CRISPResso --tigr_guide A+B` command. That
interface comes from a companion patch to CRISPResso2 that teaches it the same
two-spacer, staggered-break geometry; stock CRISPResso2 treats the 18-mer as an
sgRNA and puts the quantification window outside the break, undercounting
editing several-fold.

`tests/test_crispresso_consistency.py` imports the patched CRISPResso2 module
and asserts the two tools compute identical cut points, nick positions, overhang
intervals and seed definitions, across gaps 0–2 and staggers 0/8/10. Design and
analysis cannot drift apart silently.

Verified round trip on real GRCz11 sequence (`examples/`, *tyr* exon 1,
chr15:43,799,258–43,800,457):

| step | result |
|---|---|
| top design | `tyr:43800131-43800148(+)`, spacers `TGATCAGCC` / `CAGAGGAGG` |
| predicted cut | amplicon position **131** |
| CRISPResso2 reported cut | **131**, nicks 127/135, 8 nt overhang |
| simulated editing | 2.945% (589 indels) |
| recovered | 2.94% (588 indels) |

## Honest limits

* **The off-target weights are a heuristic, not a fitted model.** No TasR
  mismatch-tolerance dataset has been published, so `POSITION_WEIGHTS` encodes
  the paper's qualitative statements and nothing more. Raw per-half-site
  mismatch positions are always reported so you can substitute your own model.
* **The stagger width rests on a paper that contradicts itself.** The Results
  give 8 nt 3′ overhangs; the structure section implies 10. Both readings put
  the break midpoint on the half-site junction, so the midpoint is firm and the
  width is a `--stagger` parameter.
* **Repair-outcome weights are inherited from a Cas9-derived predictor** and have
  not been refit for a staggered 3′-overhang break. Treat the ordering as
  informative and the absolute out-of-frame percentages as not.
* **Only one spacer orientation is experimentally grounded.** The TasR dimer
  binds the two spacers pseudo-symmetrically, so the A/B-swapped guide for a
  site should work, but only the default convention matches the deposited
  construct. `--both-orientations` offers them without assuming equivalence.
* **Published efficiencies are low** — 0.8% (TaTasR) to 3.6% (ParTasR) in
  HEK293FT, unoptimised. Nothing is known yet about TasR activity in zebrafish
  embryos. Plan injections and screening with that in mind, and always sequence
  a matched uninjected control.
* **Gaps.** 1–2 bp between half-sites are tolerated; larger gaps abolish
  cleavage. Gapped designs are off by default (`--gaps 0,1,2` to include them).

## Layout

| path | role |
|---|---|
| `python/tigrfish/scaffold.py` | tigRNA assembly and decomposition; the reconstructed TasR scaffold |
| `python/tigrfish/geometry.py` | target-site geometry: half-sites, nicks, overhang, seeds |
| `python/tigrfish/offtarget.py` | seed-anchored genome scan and seed-weighted scoring |
| `python/tigrfish/outcomes.py` | microhomology / out-of-frame prediction at a staggered break |
| `python/tigrfish/design.py` | candidate filtering and ranking |
| `python/tigrfish/cli.py` | `design`, `inspect`, `build`, `offtarget` |
| `examples/` | real GRCz11 *tyr* exon 1 sequence used by the tests |
