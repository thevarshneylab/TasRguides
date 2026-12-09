"""Tests for TasR target-site geometry."""

import pytest

from tigrfish.geometry import (DEFAULT_SPACER_LEN, TigrTarget, enumerate_targets,
                               reverse_complement, spacers_for_window)

DUPLEX = 'AATGTACAAACGTTTGAA'        # the CXCR4 duplex, from the deposited tigRNA
FLANK = 'GGCATTACGGATCCATTGCA'


def _target(seq=None, orientation='+', **kw):
    seq = seq or DUPLEX
    return next(t for t in enumerate_targets(seq, 'x', **kw)
                if t.orientation == orientation)


def test_spacers_recover_the_deposited_pair():
    a, b = spacers_for_window(DUPLEX, '+')
    assert (a, b) == ('AATGTACAA', 'TTCAAACGT')


def test_reverse_orientation_swaps_the_two_spacers():
    """Both orientations program the same duplex; the roles exchange."""
    fwd = spacers_for_window(DUPLEX, '+')
    rev = spacers_for_window(DUPLEX, '-')
    assert rev == (fwd[1], fwd[0])


def test_spacer_b_pairs_with_the_top_strand():
    a, b = spacers_for_window(DUPLEX, '+')
    assert DUPLEX.startswith(a)                       # A reads along the top
    assert DUPLEX.endswith(reverse_complement(b))     # B pairs with the top


def test_window_length_is_checked():
    with pytest.raises(ValueError):
        spacers_for_window(DUPLEX[:-1], '+')


def test_orientation_is_validated():
    with pytest.raises(ValueError):
        spacers_for_window(DUPLEX, '?')


def test_cut_point_is_the_half_site_junction():
    t = _target()
    assert t.cut_point == t.start + DEFAULT_SPACER_LEN - 1


def test_nicks_are_staggered_and_centred():
    t = _target()
    assert t.nick_top - t.nick_bottom == 8
    assert (t.nick_top + t.nick_bottom) / 2 == t.cut_point


def test_overhang_is_eight_nt_in_the_middle_of_the_site():
    t = _target()
    lo, hi = t.overhang
    assert hi - lo + 1 == 8
    assert lo - t.start == 5 and hi - t.start == 12


@pytest.mark.parametrize('stagger', [8, 10])
def test_stagger_is_a_parameter_but_the_midpoint_is_not(stagger):
    t = _target(stagger=stagger)
    assert t.nick_top - t.nick_bottom == stagger
    assert t.cut_point == t.start + DEFAULT_SPACER_LEN - 1


def test_blunt_cut_has_no_overhang():
    t = _target(stagger=0)
    assert t.overhang is None
    assert t.nick_top == t.nick_bottom == t.cut_point


@pytest.mark.parametrize('gap', [0, 1, 2])
def test_gaps_shift_the_site_but_keep_the_junction_central(gap):
    seq = FLANK + DUPLEX[:9] + 'TT'[:gap] + DUPLEX[9:] + FLANK
    t = _target(seq=seq, gaps=(gap,))
    assert t.gap == gap
    assert t.end - t.start == 18 + gap
    assert t.cut_point == t.start + 9 + gap // 2 - 1


def test_seed_indices_flank_both_nicks():
    t = _target()
    seeds = set(t.seed_indices())
    assert {t.nick_bottom, t.nick_bottom + 1} <= seeds
    assert {t.nick_top, t.nick_top + 1} <= seeds
    assert len(seeds) == 8


def test_enumeration_is_dense_because_there_is_no_pam():
    """Every window is a candidate, in both orientations."""
    seq = FLANK + DUPLEX + FLANK
    targets = list(enumerate_targets(seq, 'x'))
    assert len(targets) == 2 * (len(seq) - 18 + 1)


def test_enumeration_skips_ambiguous_windows():
    seq = FLANK + DUPLEX[:9] + 'N' + DUPLEX[10:] + FLANK
    starts = {t.start for t in enumerate_targets(seq, 'x')}
    n_index = len(FLANK) + 9
    for start in starts:
        assert not (start <= n_index < start + 18)


def test_genomic_coordinates_use_the_offset():
    t = _target(offset=1000)
    assert t.genomic_cut_point == 1000 + t.cut_point + 1
    assert t.site_label.startswith('x:1001-1018')


def test_schematic_marks_the_nicks_on_the_right_bases():
    seq = FLANK + DUPLEX + FLANK
    t = _target(seq=seq)
    rows = {}
    for line in t.schematic(seq).split('\n'):
        rows[line[2:14].strip()] = line
    top = rows['top']
    col = rows['top nick'].index('v')
    assert top[col] == seq[t.nick_top]
    col = rows['bottom nick'].index('^')
    assert top[col] == seq[t.nick_bottom]
