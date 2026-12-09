"""tigrfish and the CRISPResso2 TIGR patch must agree on the geometry.

A design is only useful if the analysis that follows it puts the quantification
window on the same break. Both tools implement the geometry independently, so
this pins them together: the designer's predicted cut point has to equal the one
CRISPResso2 computes from the same two spacers.

Skipped when CRISPResso2 with TIGR support is not installed.
"""

import pytest

from tigrfish.geometry import enumerate_targets, reverse_complement
from tigrfish.scaffold import TASR_SCAFFOLD, CXCR4_TIGRNA, to_dna

crispresso_tigr = pytest.importorskip(
    'CRISPResso2.CRISPRessoTIGR',
    reason='CRISPResso2 with the TIGR patch is not installed')

FLANK = 'GGCATTACGGATCCATTGCATTCGGATCACCTAGGCATTACGGATCATTCCGGATTACGC'


def _spacers():
    a, b = TASR_SCAFFOLD.decompose(CXCR4_TIGRNA)
    return to_dna(a), to_dna(b)


def _tigrfish_target(seq, orientation='+', **kw):
    return next(t for t in enumerate_targets(seq, 'x', **kw)
                if t.orientation == orientation
                and t.start == len(FLANK))


@pytest.mark.parametrize('gap', [0, 1, 2])
def test_cut_point_agrees_between_designer_and_analyser(gap):
    spacer_a, spacer_b = _spacers()
    duplex = spacer_a + 'TT'[:gap] + reverse_complement(spacer_b)
    seq = FLANK + duplex + FLANK

    mine = _tigrfish_target(seq, gaps=(gap,))
    theirs = crispresso_tigr.resolve_tigr_sites(
        spacer_a, spacer_b, seq, max_gap=gap)[0]

    assert mine.cut_point == theirs.cut_point
    assert mine.nick_top == theirs.nick_top
    assert mine.nick_bottom == theirs.nick_bottom
    assert mine.overhang == theirs.overhang_interval
    assert mine.start == theirs.start and mine.end == theirs.end


def test_seed_definitions_agree():
    spacer_a, spacer_b = _spacers()
    seq = FLANK + spacer_a + reverse_complement(spacer_b) + FLANK
    mine = _tigrfish_target(seq)
    theirs = crispresso_tigr.resolve_tigr_sites(spacer_a, spacer_b, seq)[0]

    their_seed = set()
    for nick in (theirs.nick_top, theirs.nick_bottom):
        for offset in range(crispresso_tigr.SEED_LEN):
            their_seed.add(nick - offset)
            their_seed.add(nick + 1 + offset)
    assert set(mine.seed_indices()) == their_seed


@pytest.mark.parametrize('stagger', [0, 8, 10])
def test_stagger_is_handled_the_same_way(stagger):
    spacer_a, spacer_b = _spacers()
    seq = FLANK + spacer_a + reverse_complement(spacer_b) + FLANK
    mine = _tigrfish_target(seq, stagger=stagger)
    theirs = crispresso_tigr.resolve_tigr_sites(
        spacer_a, spacer_b, seq, stagger=stagger)[0]
    assert mine.cut_point == theirs.cut_point
    assert mine.overhang == theirs.overhang_interval
