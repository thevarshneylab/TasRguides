"""Tests for candidate filtering and ranking."""

import pytest

from tigrfish.design import (MAX_SELF_PAIRING, DesignOptions, design,
                             score_candidates)
from tigrfish.geometry import enumerate_targets, reverse_complement

FLANK = 'GGCATTACGGATCCATTGCATTCGGATCACCTAGGCATTACGGATCATTCCGGATTACGC'
DUPLEX = 'AATGTACAAACGTTTGAA'


def _seq(duplex=DUPLEX):
    return FLANK + duplex + FLANK


def _candidate_at(seq, start, orientation='+', opts=None):
    opts = opts or DesignOptions()
    targets = [t for t in enumerate_targets(seq, 'x')
               if t.start == start and t.orientation == orientation]
    return score_candidates(targets, seq, opts)[0]


def test_designs_are_produced_and_ranked():
    results = design(_seq(), 'x')
    assert results
    scores = [c.score for c in results]
    assert scores == sorted(scores, reverse=True)
    assert all(0 <= s <= 100 for s in scores)


def test_every_design_carries_a_valid_tigrna_and_cassette():
    for cand in design(_seq(), 'x')[:25]:
        assert len(cand.tigrna) == 36
        assert len(cand.insert_dna) == 27
        assert cand.target.spacer_a in cand.insert_dna
        assert cand.insert_dna.endswith(cand.target.spacer_b)


def test_poly_t_cassette_is_rejected_for_pol_iii_termination():
    """Four or more T's in the transcribed cassette can terminate U6."""
    duplex = 'AATTTTCAA' + reverse_complement('TTCAAACGT')
    seq = FLANK + duplex + FLANK
    cand = _candidate_at(seq, len(FLANK))
    assert cand.rejected is not None
    assert 'Pol III' in cand.rejected
    assert cand not in design(seq, 'x')


def test_variant_positions_reject_a_site_outright():
    seq = _seq()
    start = len(FLANK)
    opts = DesignOptions(variant_positions={start + 4})
    cand = _candidate_at(seq, start, opts=opts)
    assert cand.rejected is not None
    assert 'variant' in cand.rejected


def test_variant_outside_the_site_is_tolerated():
    seq = _seq()
    start = len(FLANK)
    opts = DesignOptions(variant_positions={start - 5})
    cand = _candidate_at(seq, start, opts=opts)
    assert cand.rejected is None


def test_unscreened_designs_say_so_rather_than_scoring_clean():
    """Without a genome, specificity must be absent, not assumed perfect."""
    cand = design(_seq(), 'x')[0]
    assert not cand.screened_for_offtargets
    assert 'specificity' not in cand.components
    assert any('not screened for off-targets' in w for w in cand.warnings)


def test_self_pairing_between_spacers_is_penalised():
    """Both spacers share one 36 nt molecule, so A complementary to B can pair
    internally. No Cas9 analogue exists for this."""
    spacer_a = 'GGGGGTTTT'[:9]
    duplex = 'ACGTACGTA' + reverse_complement('TACGTACGT')
    seq = FLANK + duplex + FLANK
    cand = _candidate_at(seq, len(FLANK))
    assert 'self_pairing_bp' in cand.components
    if cand.components['self_pairing_bp'] > MAX_SELF_PAIRING:
        assert cand.components['structure'] < 1.0


def test_extreme_gc_is_warned_about():
    duplex = 'GCGCGCGCG' + reverse_complement('CGCGCGCGC')
    seq = FLANK + duplex + FLANK
    cand = _candidate_at(seq, len(FLANK))
    assert any('GC' in w for w in cand.warnings)


def test_homopolymer_run_is_warned_about():
    duplex = 'AAAAACGTA' + reverse_complement('TACGTACGT')
    seq = FLANK + duplex + FLANK
    cand = _candidate_at(seq, len(FLANK))
    assert any('homopolymer' in w for w in cand.warnings)


def test_cds_position_scoring_prefers_the_five_prime_two_thirds():
    seq = _seq()
    start = len(FLANK)
    early = DesignOptions(cds_interval=(0, len(seq)), cds_total_len=1000,
                          cds_offset_in_cds=0)
    late = DesignOptions(cds_interval=(0, len(seq)), cds_total_len=1000,
                         cds_offset_in_cds=900)
    a = _candidate_at(seq, start, opts=early)
    b = _candidate_at(seq, start, opts=late)
    assert a.components['position'] > b.components['position']


def test_cut_outside_the_coding_interval_is_penalised():
    seq = _seq()
    start = len(FLANK)
    opts = DesignOptions(cds_interval=(0, 10), cds_total_len=1000)
    cand = _candidate_at(seq, start, opts=opts)
    assert cand.components['position'] < 0.5
    assert any('outside the supplied coding interval' in w for w in cand.warnings)


def test_offtarget_screening_populates_specificity(tmp_path):
    seq = _seq()
    genome = tmp_path / 'g.fa'
    genome.write_text('>chr1\n%s\n' % seq)
    opts = DesignOptions(genome=str(genome))
    cand = _candidate_at(seq, len(FLANK), opts=opts)
    assert cand.screened_for_offtargets
    assert cand.components['specificity'] == pytest.approx(1.0)


def test_duplicated_target_is_flagged_and_loses_specificity(tmp_path):
    seq = _seq()
    genome = tmp_path / 'g.fa'
    genome.write_text('>chr1\n%s\n>chr2\n%s\n' % (seq, seq))
    opts = DesignOptions(genome=str(genome))
    cand = _candidate_at(seq, len(FLANK), opts=opts)
    assert cand.offtarget.n_identical == 2
    assert cand.components['specificity'] < 0.2
    assert any('occurs 2 times' in w for w in cand.warnings)


def test_paralog_cross_reactivity_is_reported_not_silently_penalised():
    seq = _seq()
    opts = DesignOptions(paralog_seqs={'tyrp1b': FLANK + DUPLEX + FLANK})
    cand = _candidate_at(seq, len(FLANK), opts=opts)
    assert cand.paralog_hits.get('tyrp1b')
    assert any('tyrp1b' in w for w in cand.warnings)


def test_crispresso_command_uses_the_tigr_interface():
    cand = design(_seq(), 'x')[0]
    cmd = cand.crispresso_command(amplicon='ACGT')
    assert '--tigr_guide %s+%s' % (cand.target.spacer_a,
                                   cand.target.spacer_b) in cmd
    assert '-a ACGT' in cmd


def test_both_orientations_gives_two_designs_per_site():
    one = design(_seq(), 'x', opts=DesignOptions(orientations=('+',)))
    two = design(_seq(), 'x', opts=DesignOptions(orientations=('+', '-')))
    assert len(two) == 2 * len(one)
