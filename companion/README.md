# Companion: CRISPResso2 TIGR-Tas patch

`crispresso2-tigr-tas.patch` adds `--tigr_guide` to CRISPResso2 (built against
v2.3.4), teaching it the two-spacer, staggered-break geometry that tigrfish
designs against. Apply it to analyse TasR edits:

```bash
git clone https://github.com/pinellolab/CRISPResso2.git
cd CRISPResso2
git apply /path/to/crispresso2-tigr-tas.patch
pip install -e .
```

Without it, stock CRISPResso2 treats an 18 bp TIGR target as an sgRNA and places
the quantification window outside the break, undercounting editing several-fold
and missing insertions entirely.

`../tests/test_crispresso_consistency.py` is skipped unless this patch is
installed; with it, the two tools are asserted to agree on cut points, nicks,
overhangs and seeds.
