"""
Predicted repair outcomes at a TasR break.

TasR leaves a staggered break with 8 nt 3' overhangs. That differs from a blunt
Cas9 cut in two ways that bear on what you recover from an injected embryo:

* the resected/ligated region is a span rather than a point, so deletions
  cluster across the overhang instead of at one position;
* the 8 nt overhang is itself single-stranded and can anneal, so its sequence
  matters -- an overhang that is microhomologous to its own flank favours a
  defined deletion.

``microhomology_profile`` is an adaptation of the standard microhomology /
MMEJ deletion predictor (Bae et al., Nat Methods 2014) to this geometry: the
break is taken at the half-site junction, and arms are searched across the
overhang. The out-of-frame fraction it returns is the quantity that predicts
knockout efficiency for a frameshift strategy.

Honest limits: the weighting constants are inherited from the Cas9-derived
predictor and have **not** been refit for a staggered 3'-overhang break, and no
TasR indel-outcome dataset has been published to fit them against. Treat the
ordering as informative and the absolute numbers as not.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import List, Optional

__all__ = ['MicrohomologyArm', 'OutcomeProfile', 'microhomology_profile']

#: Deletions longer than this are down-weighted; from the original predictor.
LENGTH_WEIGHT = 20.0

#: Shortest microhomology arm considered.
MIN_ARM = 2


@dataclass
class MicrohomologyArm:
    arm: str
    deletion_length: int
    score: float

    @property
    def in_frame(self) -> bool:
        return self.deletion_length % 3 == 0


@dataclass
class OutcomeProfile:
    arms: List[MicrohomologyArm]
    out_of_frame_score: float          # 0-100
    total_score: float
    overhang_seq: str
    overhang_has_microhomology: bool

    @property
    def top_arms(self) -> List[MicrohomologyArm]:
        return sorted(self.arms, key=lambda a: -a.score)[:5]

    @property
    def predicted_dominant_deletion(self) -> Optional[int]:
        top = self.top_arms
        return top[0].deletion_length if top else None


def microhomology_profile(seq: str, cut_point: int, stagger: int = 8,
                          window: int = 35) -> OutcomeProfile:
    """Microhomology arms spanning a staggered break at ``cut_point``.

    ``cut_point`` is the index of the base immediately 5' of the break, matching
    :mod:`tigrfish.geometry`. ``window`` bounds how far either side is searched.
    """
    seq = seq.upper()
    left_start = max(0, cut_point + 1 - window)
    right_end = min(len(seq), cut_point + 1 + window)
    left = seq[left_start:cut_point + 1]
    right = seq[cut_point + 1:right_end]

    arms: List[MicrohomologyArm] = []
    seen = set()
    for arm_len in range(MIN_ARM, min(len(left), len(right)) + 1):
        for i in range(len(left) - arm_len + 1):
            motif = left[i:i + arm_len]
            for j in range(len(right) - arm_len + 1):
                if right[j:j + arm_len] != motif:
                    continue
                # MMEJ using these arms deletes the sequence between them
                deletion_length = (len(left) - i - arm_len) + j + arm_len
                if deletion_length <= 0:
                    continue
                key = (motif, i, j)
                if key in seen:
                    continue
                seen.add(key)
                gc = sum(motif.count(b) for b in 'GC')
                at = arm_len - gc
                score = (100.0 * math.exp(-deletion_length / LENGTH_WEIGHT)
                         * (at + 2.0 * gc))
                arms.append(MicrohomologyArm(motif, deletion_length, score))

    total = sum(a.score for a in arms)
    oof = sum(a.score for a in arms if not a.in_frame)
    oof_pct = (100.0 * oof / total) if total else 0.0

    if stagger > 0:
        lo = cut_point - stagger // 2 + 1
        hi = cut_point + stagger // 2
        overhang = seq[max(0, lo):hi + 1]
    else:
        overhang = ''

    has_mh = False
    if overhang:
        flank = seq[max(0, cut_point + 1 - window):right_end]
        has_mh = flank.count(overhang[:MIN_ARM + 1]) > 1

    return OutcomeProfile(arms=arms, out_of_frame_score=oof_pct,
                          total_score=total, overhang_seq=overhang,
                          overhang_has_microhomology=has_mh)
