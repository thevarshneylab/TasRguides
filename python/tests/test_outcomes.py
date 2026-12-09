"""Tests for microhomology-based outcome prediction."""

from tigrfish.outcomes import microhomology_profile

SEQ = ('GGCATTACGGATCCATTGCATTCGGATCACCTAGGCATTACGGATCATTCCGGATTACGC'
       'ATGCATTAGGCATTCGGATCAATGTACAAACGTTTGAAACGTTAGCCATTGGACCTAGCA'
       'TCGATCGGATCCATTAGCCATTGGACCATTGCATTAGCCATTGGACCTAGCATCGATCGG')


def test_profile_is_returned_with_scores_in_range():
    profile = microhomology_profile(SEQ, cut_point=88)
    assert profile.arms
    assert 0.0 <= profile.out_of_frame_score <= 100.0
    assert profile.total_score > 0


def test_overhang_is_eight_nt_centred_on_the_cut():
    profile = microhomology_profile(SEQ, cut_point=88, stagger=8)
    assert len(profile.overhang_seq) == 8
    assert profile.overhang_seq == SEQ[85:93]


def test_blunt_cut_has_no_overhang_sequence():
    profile = microhomology_profile(SEQ, cut_point=88, stagger=0)
    assert profile.overhang_seq == ''


def test_arms_are_real_microhomologies_and_deletions_are_consistent():
    profile = microhomology_profile(SEQ, cut_point=88, window=25)
    for arm in profile.arms:
        assert len(arm.arm) >= 2
        assert arm.deletion_length > 0
        assert arm.arm in SEQ


def test_in_frame_flag_follows_the_deletion_length():
    profile = microhomology_profile(SEQ, cut_point=88)
    for arm in profile.arms:
        assert arm.in_frame == (arm.deletion_length % 3 == 0)


def test_shorter_deletions_score_higher_for_equal_arms():
    profile = microhomology_profile(SEQ, cut_point=88)
    by_arm = {}
    for arm in profile.arms:
        by_arm.setdefault(arm.arm, []).append(arm)
    for arms in by_arm.values():
        if len(arms) > 1:
            ordered = sorted(arms, key=lambda a: a.deletion_length)
            assert ordered[0].score >= ordered[-1].score


def test_a_direct_repeat_is_found_with_the_correct_deletion_length():
    """MMEJ across a direct repeat deletes the distance between its two copies.

    The repeat is not asserted to be the top-scoring arm: whatever sits between
    the copies supplies microhomology of its own, and a shorter deletion can
    outscore a longer perfect repeat. What must hold is the arithmetic.
    """
    repeat = 'GTCAGTCA'
    spacer = 'TTGACCTAG'                 # no self-homology, no homopolymer
    left_flank = 'ACGATCGATCGATCAGCTAGCATCGATCAGCATC'
    right_flank = 'TAGCATCGATCAGCTTACGATCGATCAGCATCGA'
    seq = left_flank + repeat + spacer + repeat + right_flank

    first = len(left_flank)
    second = first + len(repeat) + len(spacer)
    cut = first + len(repeat) + len(spacer) // 2

    profile = microhomology_profile(seq, cut_point=cut)
    matching = [a for a in profile.arms
                if a.arm == repeat and a.deletion_length == second - first]
    assert matching, 'the direct repeat was not recovered with deletion %d' % (
        second - first)


def test_top_arms_are_sorted_by_score():
    profile = microhomology_profile(SEQ, cut_point=88)
    scores = [a.score for a in profile.top_arms]
    assert scores == sorted(scores, reverse=True)
    assert len(profile.top_arms) <= 5


def test_predicted_dominant_deletion_is_the_best_scoring_arm():
    profile = microhomology_profile(SEQ, cut_point=88)
    assert profile.predicted_dominant_deletion == profile.top_arms[0].deletion_length
