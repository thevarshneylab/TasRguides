"""
Target-site geometry for TIGR-Tas (TasR) nucleases.

A TasR site is an 18 bp duplex: a 9 bp half-site A and a 9 bp half-site B,
adjacent, with 1-2 bp gaps tolerated and larger gaps abolishing cleavage. Spacer
A pairs with one strand and spacer B with the other. There is no PAM -- a
randomised 8 bp TAM screen found no motif -- so **every position in the genome
is a candidate**, which is what makes design here a ranking problem rather than
a search problem.

Cleavage is staggered, leaving 8 nt 3' overhangs, and each spacer "specifies the
nicking site in an identical way": the nick sits at position 5 of its own
spacer, on the strand that spacer pairs with. The break midpoint therefore
falls exactly on the junction between the two half-sites.

    half-site A (spacer A)      half-site B (spacer B)
       <--- 9 bp --->             <--- 9 bp --->
  5' .. A A A A A A A A A | B B B B B B B B B .. 3'
  3' .. t t t t t t t t t | b b b b b b b b b .. 5'
             ^        junction        ^
       bottom nick                top nick
       (spacer A pos 5)        (spacer B pos 5)
             <------ 8 nt ------>
                3' overhang

The paper words the cut direction inconsistently (3' of the position-5 base in
the Results, 5' of it in the structure section); the 5' reading is the one that
yields the stated 8 nt overhang, and is used here. Both readings put the
midpoint on the junction, so ``cut_point`` is unambiguous and ``stagger`` is a
parameter. This matches the model used by the CRISPResso2 TIGR patch, so a
design and its analysis agree on where the cut is.

Reference: Faure, Saito et al., Science 387:eadv9789 (2025).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterator, Optional

__all__ = [
    'DEFAULT_SPACER_LEN',
    'DEFAULT_STAGGER',
    'MAX_TOLERATED_GAP',
    'SEED_SPAN_IN_SPACER',
    'NICK_POSITION_IN_SPACER',
    'reverse_complement',
    'TigrTarget',
    'spacers_for_window',
    'enumerate_targets',
]

DEFAULT_SPACER_LEN = 9
DEFAULT_STAGGER = 8
MAX_TOLERATED_GAP = 2

#: 1-based position within a spacer whose paired base is immediately 5' of that
#: strand's nick.
NICK_POSITION_IN_SPACER = 5

#: 1-based, inclusive span within a spacer treated as the cleavage-critical
#: seed: the two bases either side of the nick. The paper defines the seed as
#: the two nucleotides 3' of the cut on each spacer-matching sequence and
#: reports that mismatches there impair cleavage; this span is the symmetric
#: superset, so it is conservative.
SEED_SPAN_IN_SPACER = (4, 7)

_COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def spacers_for_window(window: str, orientation: str = '+',
                       spacer_len: int = DEFAULT_SPACER_LEN, gap: int = 0):
    """Derive ``(spacer_a, spacer_b)`` for one duplex window.

    ``window`` is the top-strand sequence spanning the whole site, so
    ``len(window) == 2 * spacer_len + gap``.

    A spacer is written as it reads along the strand it does *not* pair with --
    the same convention the deposited CXCR4 construct uses. Half-site A sits on
    the left for ``orientation='+'``; ``orientation='-'`` programs the identical
    duplex from the other strand, which swaps the two spacers' roles. Both are
    offered because the TasR dimer binds the two spacers pseudo-symmetrically,
    but only the ``'+'`` convention matches the published construct, so the two
    are not assumed to be equally active.
    """
    expected = 2 * spacer_len + gap
    if len(window) != expected:
        raise ValueError('window is %d nt, expected %d (2 x %d spacer + %d gap)'
                         % (len(window), expected, spacer_len, gap))
    half_a = window[:spacer_len]
    half_b = window[spacer_len + gap:]
    if orientation == '+':
        return half_a, reverse_complement(half_b)
    if orientation == '-':
        return reverse_complement(half_b), half_a
    raise ValueError("orientation must be '+' or '-'")


@dataclass
class TigrTarget:
    """One candidate TasR target site on a named sequence.

    Coordinates are 0-based into the sequence the site was found on; ``end`` is
    exclusive. ``offset`` lets callers carry a genomic origin so that reported
    positions can be absolute.
    """

    seq_name: str
    start: int
    end: int
    orientation: str
    spacer_a: str
    spacer_b: str
    target_seq: str
    gap: int = 0
    spacer_len: int = DEFAULT_SPACER_LEN
    stagger: int = DEFAULT_STAGGER
    offset: int = 0
    annotations: dict = field(default_factory=dict)

    # -- geometry ----------------------------------------------------------

    @property
    def cut_point(self) -> int:
        """Index of the base immediately 5' of the break (half-site junction)."""
        return self.start + self.spacer_len + (self.gap // 2) - 1

    @property
    def nick_top(self) -> int:
        return self.cut_point + self.stagger // 2

    @property
    def nick_bottom(self) -> int:
        return self.cut_point - self.stagger // 2

    @property
    def overhang(self) -> Optional[tuple]:
        """Inclusive interval of the 3' overhang, or None for a blunt cut."""
        if self.stagger <= 0:
            return None
        return (self.nick_bottom + 1, self.nick_top)

    @property
    def genomic_cut_point(self) -> int:
        """1-based absolute coordinate of the base 5' of the break."""
        return self.offset + self.cut_point + 1

    def seed_indices(self) -> list:
        """Indices on this sequence that fall in either spacer's seed."""
        lo, hi = SEED_SPAN_IN_SPACER
        out = []
        # half-site A occupies [start, start + spacer_len)
        for pos in range(lo, hi + 1):
            out.append(self.start + pos - 1)
        # half-site B occupies [end - spacer_len, end); its spacer runs the
        # other way, so position p sits at end - p
        for pos in range(lo, hi + 1):
            out.append(self.end - pos)
        return sorted(set(out))

    # -- presentation ------------------------------------------------------

    @property
    def site_label(self) -> str:
        return '%s:%d-%d(%s)' % (self.seq_name, self.offset + self.start + 1,
                                 self.offset + self.end, self.orientation)

    def schematic(self, context: str, flank: int = 6) -> str:
        """ASCII picture of the site within its surrounding sequence."""
        lo = max(0, self.start - flank)
        hi = min(len(context), self.end + flank)
        top = context[lo:hi]
        bottom = top.translate(_COMPLEMENT)

        def marks(positions, char):
            row = [' '] * (hi - lo)
            for p in positions:
                if lo <= p < hi:
                    row[p - lo] = char
            return ''.join(row)

        extent = [' '] * (hi - lo)
        for i in range(self.start, self.start + self.spacer_len):
            if lo <= i < hi:
                extent[i - lo] = 'A'
        for i in range(self.end - self.spacer_len, self.end):
            if lo <= i < hi:
                extent[i - lo] = 'B'

        def row(label, body):
            return '  %-12s%s' % (label, body)

        lines = [
            row('half-sites', '   ' + ''.join(extent)),
            row('top', "5'-%s-3'" % top),
            row('bottom', "3'-%s-5'" % bottom),
        ]
        if self.stagger > 0:
            lines.append(row('top nick', '   ' + marks([self.nick_top], 'v')))
            lines.append(row('bottom nick', '   ' + marks([self.nick_bottom], '^')))
            span = self.overhang
            lines.append(row('overhang', '   '
                             + marks(range(span[0], span[1] + 1), '=')
                             + '   (%d nt 3%s)' % (self.stagger, "'")))
        else:
            lines.append(row('blunt cut', '   ' + marks([self.cut_point], 'v')))
        return '\n'.join(lines)


def enumerate_targets(seq: str, seq_name: str = 'target', offset: int = 0,
                      spacer_len: int = DEFAULT_SPACER_LEN,
                      gaps=(0,), stagger: int = DEFAULT_STAGGER,
                      orientations=('+', '-')) -> Iterator[TigrTarget]:
    """Yield every candidate TasR site in ``seq``.

    With no PAM to anchor on, this is simply every window of the right size, in
    both spacer orientations. A 1 kb exon yields roughly 2 x 1000 candidates,
    so the ranking in :mod:`tigrfish.design` is what does the real work.

    Windows containing any character other than A/C/G/T are skipped, which
    drops masked and ambiguous genome positions.
    """
    seq = seq.upper()
    valid = set('ACGT')
    for gap in gaps:
        width = 2 * spacer_len + gap
        for start in range(0, len(seq) - width + 1):
            window = seq[start:start + width]
            if not set(window) <= valid:
                continue
            for orientation in orientations:
                spacer_a, spacer_b = spacers_for_window(
                    window, orientation, spacer_len, gap)
                yield TigrTarget(
                    seq_name=seq_name,
                    start=start,
                    end=start + width,
                    orientation=orientation,
                    spacer_a=spacer_a,
                    spacer_b=spacer_b,
                    target_seq=window,
                    gap=gap,
                    spacer_len=spacer_len,
                    stagger=stagger,
                    offset=offset,
                )
