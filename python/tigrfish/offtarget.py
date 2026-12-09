"""
Off-target scanning for TasR sites.

Two things make this different from Cas9 off-target search, and both change the
answer rather than just the implementation:

**There is no PAM to anchor on.** Cas9 off-target search prunes the genome to
NGG-adjacent positions first. Here every position is eligible, so the search
space is the whole genome in both orientations.

**The mismatch-sensitive region is in the middle, not at one end.** For Cas9 the
PAM-proximal end is the seed. For TasR each 9 nt spacer carries its own seed --
the two bases either side of the nick at spacer position 5 -- and mismatches
there impair cleavage of that strand, while distal mismatches are tolerated: in
the paper's wcaD example one half-site paired at only 6 of 9 bp and the site was
still cut. So the dangerous off-targets are the ones with **intact seeds and
mismatches out at the spacer ends**, which is the opposite of the Cas9 instinct
and is easy to miss if a total-mismatch count is all you look at.

A further consequence: because each spacer licenses the nick on its own strand,
an off-target with one good half-site and one bad one can still be **nicked**
rather than cut. Those are reported separately, since a nick is a different
genotoxic risk from a double-strand break.

Scoring
-------
``POSITION_WEIGHTS`` gives, for each 1-based spacer position, a rough
multiplier for the chance that a mismatch there still permits cleavage of that
strand. Per-strand score is the product over mismatched positions; a
double-strand break needs both, so the DSB score is the product of the two.

These weights are a transparent heuristic encoding the paper's qualitative
statements -- seed mismatches deleterious, distal mismatches tolerated. They
are **not** fitted to data, because no TasR mismatch-tolerance dataset has been
published. They are deliberately a module-level constant you can override, and
the raw per-half-site mismatch positions are always reported so you can apply
your own model.

Reference: Faure, Saito et al., Science 387:eadv9789 (2025).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional

from .geometry import (DEFAULT_SPACER_LEN, SEED_SPAN_IN_SPACER,
                       reverse_complement)

__all__ = [
    'POSITION_WEIGHTS',
    'OffTargetHit',
    'OffTargetSummary',
    'seed_positions_in_spacer',
    'duplex_for_spacers',
    'scan_sequence',
    'scan_genome',
    'summarise',
]

#: Per-position multiplier for a mismatch at that 1-based spacer position.
#: Positions 4-7 are the seed around the position-5 nick.
POSITION_WEIGHTS: Dict[int, float] = {
    1: 0.70,   # 5' distal -- well tolerated
    2: 0.60,
    3: 0.45,
    4: 0.05,   # seed
    5: 0.02,   # the paired base immediately 5' of the nick
    6: 0.05,   # seed
    7: 0.15,
    8: 0.40,   # junction-proximal
    9: 0.50,
}


def seed_positions_in_spacer(spacer_len: int = DEFAULT_SPACER_LEN) -> List[int]:
    lo, hi = SEED_SPAN_IN_SPACER
    return [p for p in range(lo, min(hi, spacer_len) + 1)]


def duplex_for_spacers(spacer_a: str, spacer_b: str, gap: int = 0) -> str:
    """Top-strand duplex a tigRNA programs, with ``N`` for any gap bases.

    Off-target identity depends only on this duplex, not on which spacer is A,
    so the two orientations of one window share a single scan.
    """
    return spacer_a.upper() + 'N' * gap + reverse_complement(spacer_b.upper())


@dataclass
class OffTargetHit:
    """One genomic site matching a target duplex within the mismatch budget."""

    seq_name: str
    start: int          # 0-based
    strand: str         # '+' if the duplex reads along the top strand here
    matched_seq: str
    mismatch_positions_a: tuple   # 1-based within spacer A
    mismatch_positions_b: tuple   # 1-based within spacer B
    score_a: float
    score_b: float

    @property
    def n_mismatches(self) -> int:
        return len(self.mismatch_positions_a) + len(self.mismatch_positions_b)

    @property
    def dsb_score(self) -> float:
        """Rough chance this site is cut on both strands (1.0 = perfect match)."""
        return self.score_a * self.score_b

    @property
    def nick_score(self) -> float:
        """Chance at least one strand is nicked."""
        return max(self.score_a, self.score_b)

    @property
    def seed_intact(self) -> bool:
        seeds = set(seed_positions_in_spacer())
        return not (seeds & set(self.mismatch_positions_a)) and \
               not (seeds & set(self.mismatch_positions_b))

    @property
    def category(self) -> str:
        if self.n_mismatches == 0:
            return 'identical'
        if self.dsb_score >= 0.10:
            return 'cleavage-risk'
        if self.nick_score >= 0.30:
            return 'nick-risk'
        return 'low'

    def as_row(self) -> dict:
        return {
            'seq_name': self.seq_name,
            'start_1based': self.start + 1,
            'strand': self.strand,
            'matched_seq': self.matched_seq,
            'n_mismatches': self.n_mismatches,
            'mismatches_spacer_a': ','.join(map(str, self.mismatch_positions_a)) or 'none',
            'mismatches_spacer_b': ','.join(map(str, self.mismatch_positions_b)) or 'none',
            'seed_intact': 'yes' if self.seed_intact else 'no',
            'score_a': round(self.score_a, 4),
            'score_b': round(self.score_b, 4),
            'dsb_score': round(self.dsb_score, 4),
            'category': self.category,
        }


@dataclass
class OffTargetSummary:
    n_identical: int = 0
    n_cleavage_risk: int = 0
    n_nick_risk: int = 0
    n_low: int = 0
    worst_offtarget_dsb_score: float = 0.0
    hits: List[OffTargetHit] = None

    @property
    def specificity(self) -> float:
        """1.0 when the only identical site is the intended one and nothing
        else scores; falls towards 0 as off-target cleavage risk accumulates."""
        extra_identical = max(0, self.n_identical - 1)
        burden = (10.0 * extra_identical + self.worst_offtarget_dsb_score
                  + 0.05 * self.n_cleavage_risk)
        return 1.0 / (1.0 + burden)


def _mismatch_split(target: str, observed: str, spacer_len: int, gap: int):
    """Mismatch positions within spacer A and spacer B, 1-based along each spacer.

    Half-site A occupies the left ``spacer_len`` bases of the duplex and spacer A
    reads along the top strand there, so duplex index ``i`` is spacer A position
    ``i + 1``. Half-site B occupies the right ``spacer_len`` bases and spacer B
    reads along the bottom strand, so duplex index ``i`` is spacer B position
    ``len(duplex) - i``.
    """
    mm_a, mm_b = [], []
    total = len(target)
    for i, (t, o) in enumerate(zip(target, observed)):
        if t == 'N':
            continue          # gap base, unconstrained
        if t == o:
            continue
        if i < spacer_len:
            mm_a.append(i + 1)
        elif i >= spacer_len + gap:
            mm_b.append(total - i)
    return tuple(mm_a), tuple(sorted(mm_b))


def _score(mismatches: Iterable[int], weights: Dict[int, float]) -> float:
    score = 1.0
    for pos in mismatches:
        score *= weights.get(pos, 0.5)
    return score


def _anchored_pattern(duplex: str, spacer_len: int, gap: int) -> str:
    """Regex that fixes only the seed bases of both spacers.

    Seed mismatches abolish cleavage of that strand, so a site that matters must
    have both seeds intact. Anchoring on them is both the biologically correct
    filter and what makes a genome-scale scan tractable without an index.
    """
    seeds = set(seed_positions_in_spacer(spacer_len))
    total = len(duplex)
    chars = []
    for i, base in enumerate(duplex):
        if i < spacer_len:
            keep = (i + 1) in seeds
        elif i >= spacer_len + gap:
            keep = (total - i) in seeds
        else:
            keep = False
        chars.append(re.escape(base) if (keep and base != 'N') else '.')
    return ''.join(chars)


def scan_sequence(duplex: str, seq: str, seq_name: str = 'seq',
                  spacer_len: int = DEFAULT_SPACER_LEN, gap: int = 0,
                  max_mismatches: int = 4,
                  weights: Optional[Dict[int, float]] = None,
                  require_seed_intact: bool = True) -> List[OffTargetHit]:
    """Find sites in one sequence matching ``duplex`` within the budget.

    With ``require_seed_intact`` the scan is seed-anchored, which is fast and
    keeps exactly the sites that could plausibly be cut. Turn it off for an
    exhaustive sweep that also reports seed-disrupted matches -- much slower,
    but the honest choice if you do not want to lean on the weighting model.
    """
    weights = weights or POSITION_WEIGHTS
    seq = seq.upper()
    hits: List[OffTargetHit] = []
    width = len(duplex)

    for strand, probe in (('+', duplex), ('-', _rc_duplex(duplex))):
        if require_seed_intact:
            pattern = re.compile(_anchored_pattern(probe, spacer_len, gap))
            starts = (m.start() for m in pattern.finditer(seq))
        else:
            starts = range(0, max(0, len(seq) - width + 1))

        for start in starts:
            observed = seq[start:start + width]
            if len(observed) != width or 'N' in observed:
                continue
            mm_a, mm_b = _mismatch_split(probe, observed, spacer_len, gap)
            if len(mm_a) + len(mm_b) > max_mismatches:
                continue
            hits.append(OffTargetHit(
                seq_name=seq_name,
                start=start,
                strand=strand,
                matched_seq=observed,
                mismatch_positions_a=mm_a,
                mismatch_positions_b=mm_b,
                score_a=_score(mm_a, weights),
                score_b=_score(mm_b, weights),
            ))
    return hits


def _rc_duplex(duplex: str) -> str:
    """Reverse complement of a duplex probe.

    A duplex read from the other strand is the same physical duplex, so a tigRNA
    binds both orientations; the scan must cover each.
    """
    return reverse_complement(duplex)


def scan_genome(duplex: str, fasta_path: str,
                spacer_len: int = DEFAULT_SPACER_LEN, gap: int = 0,
                max_mismatches: int = 4,
                weights: Optional[Dict[int, float]] = None,
                require_seed_intact: bool = True,
                progress=None) -> List[OffTargetHit]:
    """Scan every record of a genome FASTA, one chromosome at a time."""
    from .fasta import iter_fasta
    hits: List[OffTargetHit] = []
    for name, seq in iter_fasta(fasta_path):
        if progress:
            progress(name, len(seq))
        hits.extend(scan_sequence(
            duplex, seq, name, spacer_len, gap, max_mismatches, weights,
            require_seed_intact))
    return hits


def summarise(hits: List[OffTargetHit], keep: int = 20) -> OffTargetSummary:
    """Collapse a hit list into counts plus the worst off-target's score."""
    summary = OffTargetSummary(hits=[])
    worst = 0.0
    scored = sorted(hits, key=lambda h: -h.dsb_score)
    for hit in scored:
        category = hit.category
        if category == 'identical':
            summary.n_identical += 1
        elif category == 'cleavage-risk':
            summary.n_cleavage_risk += 1
            worst = max(worst, hit.dsb_score)
        elif category == 'nick-risk':
            summary.n_nick_risk += 1
        else:
            summary.n_low += 1
    summary.worst_offtarget_dsb_score = worst
    summary.hits = scored[:keep]
    return summary
