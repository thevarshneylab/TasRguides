"""Tests for tigRNA scaffold assembly and decomposition."""

import pytest

from tigrfish.scaffold import (BOX_C, BOX_D, CXCR4_TIGRNA, SCAFFOLDS,
                               TASR_SCAFFOLD, ScaffoldError, TigrScaffold,
                               to_dna, to_rna)


def test_tasr_scaffold_rebuilds_the_deposited_tigrna():
    """The one TasR tigRNA deposited with the paper must round-trip exactly."""
    a, b = TASR_SCAFFOLD.decompose(CXCR4_TIGRNA)
    assert TASR_SCAFFOLD.build(a, b) == CXCR4_TIGRNA


def test_decomposition_of_the_deposited_tigrna_is_unique_under_the_box_rules():
    """Re-derive the scaffold from scratch instead of trusting the constants.

    Every repeat runs box D (UG) ... box C (CCA), so the 5' edge half must end
    with CCA, the loop must start with UG and end with CCA, and the 3' edge half
    must start with UG. Exactly one split of the 36-mer satisfies all three.
    """
    hits = []
    for x in range(3, 25):
        for y in range(5, 25):
            z = 36 - 18 - x - y
            if z < len(BOX_D):
                continue
            five = CXCR4_TIGRNA[:x]
            spacer_a = CXCR4_TIGRNA[x:x + 9]
            loop = CXCR4_TIGRNA[x + 9:x + 9 + y]
            spacer_b = CXCR4_TIGRNA[x + 9 + y:x + 18 + y]
            three = CXCR4_TIGRNA[x + 18 + y:]
            if (five.endswith(BOX_C) and loop.startswith(BOX_D)
                    and loop.endswith(BOX_C) and three.startswith(BOX_D)):
                hits.append((five, spacer_a, loop, spacer_b, three))

    assert len(hits) == 1, 'expected a unique decomposition, got %d' % len(hits)
    five, spacer_a, loop, spacer_b, three = hits[0]
    assert five == TASR_SCAFFOLD.five_edge
    assert loop == TASR_SCAFFOLD.loop
    assert three == TASR_SCAFFOLD.three_edge
    assert (spacer_a, spacer_b) == TASR_SCAFFOLD.decompose(CXCR4_TIGRNA)


def test_known_cxcr4_spacers():
    a, b = TASR_SCAFFOLD.decompose(CXCR4_TIGRNA)
    assert to_dna(a) == 'AATGTACAA'
    assert to_dna(b) == 'TTCAAACGT'


def test_mature_and_insert_lengths():
    assert TASR_SCAFFOLD.mature_len == 36
    assert TASR_SCAFFOLD.insert_len == 27
    assert len(TASR_SCAFFOLD.build('A' * 9, 'C' * 9)) == 36
    assert len(TASR_SCAFFOLD.insert('A' * 9, 'C' * 9)) == 27


def test_insert_is_the_cassette_between_the_edge_repeats():
    a, b = 'AAAAAAAAA', 'CCCCCCCCC'
    assert TASR_SCAFFOLD.insert(a, b, rna=True) == a + TASR_SCAFFOLD.loop + b
    full = TASR_SCAFFOLD.build(a, b)
    assert full.startswith(TASR_SCAFFOLD.five_edge)
    assert full.endswith(TASR_SCAFFOLD.three_edge)


def test_rna_input_is_accepted():
    assert TASR_SCAFFOLD.build('AAUGUACAA', 'UUCAAACGU') == CXCR4_TIGRNA


@pytest.mark.parametrize('spacer', ['AAAAAAAA', 'AAAAAAAAAA', ''])
def test_wrong_spacer_length_is_rejected(spacer):
    with pytest.raises(ScaffoldError):
        TASR_SCAFFOLD.build(spacer, 'CCCCCCCCC')


def test_non_nucleotide_spacer_is_rejected():
    with pytest.raises(ScaffoldError):
        TASR_SCAFFOLD.build('AAXAAAAAA', 'CCCCCCCCC')


def test_decompose_rejects_a_foreign_scaffold():
    bogus = 'AGCCA' + 'A' * 9 + 'UGAAACCCG' + 'C' * 9 + 'UGCG'
    with pytest.raises(ScaffoldError):
        TASR_SCAFFOLD.decompose(bogus)


def test_decompose_rejects_wrong_length():
    with pytest.raises(ScaffoldError):
        TASR_SCAFFOLD.decompose(CXCR4_TIGRNA[:-1])


def test_scaffold_invariants_are_enforced_at_construction():
    with pytest.raises(ScaffoldError):      # 5' edge half not ending in box C
        TigrScaffold('bad', 'AGCCT', 'UGAAACCCA', 'UGCG', 9)
    with pytest.raises(ScaffoldError):      # loop not starting with box D
        TigrScaffold('bad', 'AGCCA', 'AAAAACCCA', 'UGCG', 9)
    with pytest.raises(ScaffoldError):      # 3' edge half not starting with box D
        TigrScaffold('bad', 'AGCCA', 'UGAAACCCA', 'CGCG', 9)


def test_registry_exposes_tasr():
    assert SCAFFOLDS['tasr'] is TASR_SCAFFOLD


def test_alphabet_helpers():
    assert to_rna('ACGT') == 'ACGU'
    assert to_dna('ACGU') == 'ACGT'
