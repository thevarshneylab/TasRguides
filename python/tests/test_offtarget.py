"""Tests for off-target scanning and the seed-weighted scoring model."""

import random

import pytest

from tigrfish import offtarget as ot
from tigrfish.geometry import reverse_complement

DUPLEX = 'AATGTACAAACGTTTGAA'


def _filler(n, seed=0):
    rng = random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(n))


def test_duplex_is_built_from_the_two_spacers():
    assert ot.duplex_for_spacers('AATGTACAA', 'TTCAAACGT') == DUPLEX


def test_gap_bases_are_wildcards_in_the_duplex():
    duplex = ot.duplex_for_spacers('AATGTACAA', 'TTCAAACGT', gap=2)
    assert duplex[9:11] == 'NN'
    assert len(duplex) == 20


def test_perfect_site_is_found_and_scores_one():
    seq = _filler(200) + DUPLEX + _filler(200, 1)
    hits = ot.scan_sequence(DUPLEX, seq, 'chr')
    perfect = [h for h in hits if h.n_mismatches == 0]
    assert len(perfect) == 1
    assert perfect[0].dsb_score == 1.0
    assert perfect[0].category == 'identical'


def test_a_duplex_is_found_on_either_strand():
    """A duplex read from the other strand is the same physical duplex, so the
    same tigRNA binds it and the scan must report it."""
    seq = _filler(150) + reverse_complement(DUPLEX) + _filler(150, 2)
    hits = [h for h in ot.scan_sequence(DUPLEX, seq, 'chr') if h.n_mismatches == 0]
    assert len(hits) == 1
    assert hits[0].strand == '-'


def test_seed_mismatch_is_more_protective_than_three_distal_mismatches():
    """The inversion relative to Cas9: a count of mismatches is not the risk.

    One mismatch on the nick base scores as less dangerous than three
    mismatches out at the spacer ends.
    """
    seed_broken = DUPLEX[:4] + ('G' if DUPLEX[4] != 'G' else 'A') + DUPLEX[5:]
    distal = 'C' + DUPLEX[1:16] + 'GG'

    seq = (_filler(120) + seed_broken + _filler(120, 3) + distal + _filler(120, 4))
    hits = {h.matched_seq: h for h in
            ot.scan_sequence(DUPLEX, seq, 'chr', max_mismatches=4,
                             require_seed_intact=False)}

    broken = hits[seed_broken]
    far = hits[distal]
    assert broken.n_mismatches == 1 and far.n_mismatches == 3
    assert not broken.seed_intact and far.seed_intact
    assert far.dsb_score > broken.dsb_score
    assert far.category == 'cleavage-risk'
    assert broken.category == 'nick-risk'


def test_one_good_half_site_is_reported_as_nick_risk():
    """Each spacer licenses the nick on its own strand, so a site with one
    intact half-site can be nicked rather than cut."""
    half_bad = DUPLEX[:9] + reverse_complement('TTCAAACGT'[:4] + 'GGGGG')
    seq = _filler(100) + half_bad + _filler(100, 5)
    hits = ot.scan_sequence(DUPLEX, seq, 'chr', max_mismatches=9,
                            require_seed_intact=False)
    match = [h for h in hits if h.matched_seq == half_bad][0]
    assert match.mismatch_positions_a == ()
    assert match.mismatch_positions_b
    assert match.score_a == 1.0
    assert match.nick_score == 1.0
    assert match.dsb_score < match.nick_score


def test_mismatch_positions_are_reported_per_spacer_in_spacer_coordinates():
    mutated = DUPLEX[:0] + 'C' + DUPLEX[1:]          # spacer A position 1
    seq = _filler(60) + mutated + _filler(60, 6)
    hit = [h for h in ot.scan_sequence(DUPLEX, seq, 'chr', max_mismatches=1,
                                       require_seed_intact=False)
           if h.matched_seq == mutated][0]
    assert hit.mismatch_positions_a == (1,)
    assert hit.mismatch_positions_b == ()

    mutated_b = DUPLEX[:17] + ('C' if DUPLEX[17] != 'C' else 'A')
    seq = _filler(60) + mutated_b + _filler(60, 7)
    hit = [h for h in ot.scan_sequence(DUPLEX, seq, 'chr', max_mismatches=1,
                                       require_seed_intact=False)
           if h.matched_seq == mutated_b][0]
    assert hit.mismatch_positions_a == ()
    assert hit.mismatch_positions_b == (1,)


def test_mismatch_budget_is_respected():
    far = 'CC' + DUPLEX[2:14] + 'GGGG'
    seq = _filler(80) + far + _filler(80, 8)
    assert ot.scan_sequence(DUPLEX, seq, 'chr', max_mismatches=2,
                            require_seed_intact=False) == [] or all(
        h.n_mismatches <= 2 for h in
        ot.scan_sequence(DUPLEX, seq, 'chr', max_mismatches=2,
                         require_seed_intact=False))


def test_seed_anchored_scan_skips_seed_disrupted_sites():
    seed_broken = DUPLEX[:4] + ('G' if DUPLEX[4] != 'G' else 'A') + DUPLEX[5:]
    seq = _filler(90) + seed_broken + _filler(90, 9)
    anchored = ot.scan_sequence(DUPLEX, seq, 'chr', require_seed_intact=True)
    exhaustive = ot.scan_sequence(DUPLEX, seq, 'chr', require_seed_intact=False)
    assert seed_broken not in [h.matched_seq for h in anchored]
    assert seed_broken in [h.matched_seq for h in exhaustive]


def test_summary_counts_and_specificity():
    seq = _filler(200) + DUPLEX + _filler(200, 10)
    summary = ot.summarise(ot.scan_sequence(DUPLEX, seq, 'chr'))
    assert summary.n_identical == 1
    assert summary.specificity == pytest.approx(1.0)

    two = _filler(100) + DUPLEX + _filler(100, 11) + DUPLEX + _filler(100, 12)
    summary = ot.summarise(ot.scan_sequence(DUPLEX, two, 'chr'))
    assert summary.n_identical == 2
    assert summary.specificity < 0.2      # a duplicated target is near-useless


def test_scan_genome_covers_every_record(tmp_path):
    path = tmp_path / 'g.fa'
    path.write_text('>chr1\n%s\n>chr2\n%s\n'
                    % (_filler(100) + DUPLEX, _filler(100, 13)))
    hits = ot.scan_genome(DUPLEX, str(path))
    assert {h.seq_name for h in hits if h.n_mismatches == 0} == {'chr1'}
