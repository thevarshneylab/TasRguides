"""
Candidate ranking for zebrafish TasR knockouts.

Because TIGR-Tas needs no PAM, availability is never the constraint: a 1 kb exon
offers ~2000 candidate sites. Design is therefore entirely a ranking problem,
and these are the criteria, in rough order of how often they decide the answer:

1. **Specificity.** Scored by :mod:`tigrfish.offtarget`, which weights the
   per-spacer seed heavily. Needs a genome FASTA; without one this term is
   skipped and the design is marked as unscreened rather than silently scored
   as clean.
2. **Polymorphism.** A guide over a strain SNP simply fails, and laboratory
   zebrafish lines carry a lot of them -- this bites far more often in zebrafish
   than in a cell line. Supply a VCF for your background (TU, AB, WIK...) and
   overlapping sites are rejected outright.
3. **Pol III transcribability.** The tigRNA is short and usually U6-driven, so a
   run of four or more T's anywhere in the transcribed cassette risks premature
   termination. This is a hard filter, not a penalty.
4. **Intramolecular pairing.** Both spacers sit in one 36 nt RNA, so spacer A
   complementary to spacer B can pair internally and compete with target
   binding. No Cas9 analogue exists for this; it is specific to a two-spacer
   guide.
5. **Base composition** of each 9 nt half-site: a 9 mer with almost no GC pairs
   weakly, and one that is nearly all GC is prone to off-target tolerance.
6. **Frameshift value**, when a CDS is given: position within the coding
   sequence and the microhomology-predicted out-of-frame fraction.
7. **Paralog cross-reactivity**, optionally: the teleost genome duplication
   leaves many zebrafish genes with an ohnolog, and hitting both may be either
   the goal or a confound. Reported, never silently penalised.

Every component is reported alongside the total so you can re-rank on your own
priorities, and every heuristic weight is a module constant.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

from . import offtarget as ot
from .geometry import TigrTarget, enumerate_targets, reverse_complement
from .outcomes import OutcomeProfile, microhomology_profile
from .scaffold import TASR_SCAFFOLD, TigrScaffold

__all__ = ['DesignCandidate', 'DesignOptions', 'score_candidates', 'design']

#: Contribution of each component to the total score.
WEIGHTS = {
    'specificity': 40.0,
    'composition': 15.0,
    'structure': 15.0,
    'frameshift': 20.0,
    'position': 10.0,
}

#: Longest tolerated run of one base inside a spacer.
MAX_HOMOPOLYMER = 3

#: Longest tolerated complementary stretch between spacer A and spacer B.
MAX_SELF_PAIRING = 4


def _max_homopolymer(seq: str) -> int:
    best = run = 1
    for i in range(1, len(seq)):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        best = max(best, run)
    return best if seq else 0


def _max_complementary_run(a: str, b: str) -> int:
    """Longest stretch of ``a`` that can pair with ``b`` in the same molecule."""
    rc_b = reverse_complement(b)
    best = 0
    for i in range(len(a)):
        for j in range(len(rc_b)):
            k = 0
            while (i + k < len(a) and j + k < len(rc_b)
                   and a[i + k] == rc_b[j + k]):
                k += 1
            best = max(best, k)
    return best


def _gc_fraction(seq: str) -> float:
    return sum(seq.count(b) for b in 'GC') / len(seq) if seq else 0.0


@dataclass
class DesignOptions:
    scaffold: TigrScaffold = TASR_SCAFFOLD
    gaps: Sequence[int] = (0,)
    orientations: Sequence[str] = ('+',)
    stagger: int = 8
    genome: Optional[str] = None
    max_mismatches: int = 4
    exhaustive_offtarget: bool = False
    variant_positions: Optional[set] = None   # 0-based, in target-sequence coords
    cds_interval: Optional[tuple] = None      # (start, end) 0-based half-open
    cds_total_len: Optional[int] = None
    cds_offset_in_cds: int = 0
    paralog_seqs: Dict[str, str] = field(default_factory=dict)
    top: int = 20


@dataclass
class DesignCandidate:
    target: TigrTarget
    tigrna: str
    insert_dna: str
    components: Dict[str, float] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    rejected: Optional[str] = None
    offtarget: Optional[ot.OffTargetSummary] = None
    outcome: Optional[OutcomeProfile] = None
    paralog_hits: Dict[str, int] = field(default_factory=dict)

    @property
    def score(self) -> float:
        if self.rejected:
            return -1.0
        total = 0.0
        for name, weight in WEIGHTS.items():
            if name in self.components:
                total += weight * self.components[name]
        available = sum(w for n, w in WEIGHTS.items() if n in self.components)
        return 100.0 * total / available if available else 0.0

    @property
    def screened_for_offtargets(self) -> bool:
        return self.offtarget is not None

    def crispresso_command(self, amplicon: str = 'AMPLICON',
                           fastq: str = 'reads.fastq',
                           name: Optional[str] = None) -> str:
        """The matching CRISPResso2 command, for analysing the edit later.

        Uses the ``--tigr_guide`` interface, which places the quantification
        window on the staggered break rather than at a blunt point, so design
        and analysis share one geometry model.
        """
        label = name or ('%s_%d' % (self.target.seq_name,
                                    self.target.genomic_cut_point))
        return ('CRISPResso -r1 %s -a %s --tigr_guide %s+%s '
                '--tigr_guide_name %s --ignore_substitutions'
                % (fastq, amplicon, self.target.spacer_a,
                   self.target.spacer_b, label))


def _score_composition(cand: DesignCandidate) -> float:
    a, b = cand.target.spacer_a, cand.target.spacer_b
    score = 1.0
    for label, spacer in (('A', a), ('B', b)):
        gc = _gc_fraction(spacer)
        if gc < 0.22 or gc > 0.78:
            score *= 0.4
            cand.warnings.append(
                'spacer %s GC is %.0f%%, outside 22-78%%' % (label, 100 * gc))
        elif gc < 0.33 or gc > 0.67:
            score *= 0.8
        run = _max_homopolymer(spacer)
        if run > MAX_HOMOPOLYMER:
            score *= 0.5
            cand.warnings.append(
                'spacer %s has a %d-base homopolymer run' % (label, run))
    return score


def _score_structure(cand: DesignCandidate) -> float:
    a, b = cand.target.spacer_a, cand.target.spacer_b
    pairing = _max_complementary_run(a, b)
    cand.components['self_pairing_bp'] = float(pairing)
    if pairing > MAX_SELF_PAIRING:
        cand.warnings.append(
            'spacer A and spacer B share a %d bp complementary stretch and sit '
            'in the same 36 nt tigRNA, so they may pair internally' % pairing)
        return max(0.1, 1.0 - 0.2 * (pairing - MAX_SELF_PAIRING))
    return 1.0


def _score_position(cand: DesignCandidate, opts: DesignOptions) -> Optional[float]:
    if not opts.cds_interval or not opts.cds_total_len:
        return None
    cds_start, cds_end = opts.cds_interval
    cut = cand.target.cut_point
    if not (cds_start <= cut < cds_end):
        cand.warnings.append('cut falls outside the supplied coding interval')
        return 0.2
    pos_in_cds = opts.cds_offset_in_cds + (cut - cds_start)
    frac = pos_in_cds / opts.cds_total_len
    cand.components['fraction_through_cds'] = round(frac, 4)
    if frac < 0.03:
        return 0.5          # very 5'; reinitiation downstream can rescue
    if frac <= 0.60:
        return 1.0
    if frac <= 0.80:
        return 0.6
    return 0.25             # late truncations often retain function


def score_candidates(targets, seq: str, opts: DesignOptions) -> List[DesignCandidate]:
    """Score and filter candidate sites. Hard filters set ``rejected``."""
    scaffold = opts.scaffold
    out: List[DesignCandidate] = []
    offtarget_cache: Dict[str, ot.OffTargetSummary] = {}

    for target in targets:
        try:
            tigrna = scaffold.build(target.spacer_a, target.spacer_b)
            insert = scaffold.insert(target.spacer_a, target.spacer_b)
        except Exception as exc:                      # spacer length mismatch
            continue

        cand = DesignCandidate(target=target, tigrna=tigrna, insert_dna=insert)

        # -- hard filters ------------------------------------------------
        if 'TTTT' in insert:
            cand.rejected = ('four or more consecutive T residues in the '
                             'transcribed cassette risk terminating Pol III '
                             'transcription of the tigRNA')
            out.append(cand)
            continue

        if opts.variant_positions:
            overlap = sorted(set(range(target.start, target.end))
                             & opts.variant_positions)
            if overlap:
                cand.rejected = ('overlaps %d known variant position(s) in the '
                                 'supplied background; a mismatch here can '
                                 'abolish cleavage' % len(overlap))
                out.append(cand)
                continue

        # -- graded components -------------------------------------------
        cand.components['composition'] = _score_composition(cand)
        cand.components['structure'] = _score_structure(cand)

        position = _score_position(cand, opts)
        if position is not None:
            cand.components['position'] = position

        cand.outcome = microhomology_profile(seq, target.cut_point, target.stagger)
        cand.components['frameshift'] = cand.outcome.out_of_frame_score / 100.0
        cand.components['out_of_frame_pct'] = round(cand.outcome.out_of_frame_score, 1)

        if opts.genome:
            duplex = ot.duplex_for_spacers(target.spacer_a, target.spacer_b,
                                           target.gap)
            if duplex not in offtarget_cache:
                hits = ot.scan_genome(
                    duplex, opts.genome, target.spacer_len, target.gap,
                    opts.max_mismatches,
                    require_seed_intact=not opts.exhaustive_offtarget)
                offtarget_cache[duplex] = ot.summarise(hits)
            cand.offtarget = offtarget_cache[duplex]
            cand.components['specificity'] = cand.offtarget.specificity
            if cand.offtarget.n_identical > 1:
                cand.warnings.append(
                    'the target duplex occurs %d times in the genome'
                    % cand.offtarget.n_identical)
            if cand.offtarget.n_cleavage_risk:
                cand.warnings.append(
                    '%d off-target site(s) retain both seeds and score as '
                    'cleavage risks' % cand.offtarget.n_cleavage_risk)
        else:
            cand.warnings.append(
                'not screened for off-targets: pass --genome to score '
                'specificity, which is usually the deciding criterion')

        for name, paralog in opts.paralog_seqs.items():
            duplex = ot.duplex_for_spacers(target.spacer_a, target.spacer_b,
                                           target.gap)
            hits = ot.scan_sequence(duplex, paralog, name, target.spacer_len,
                                    target.gap, opts.max_mismatches)
            risky = [h for h in hits if h.category in ('identical', 'cleavage-risk')]
            if risky:
                cand.paralog_hits[name] = len(risky)
                cand.warnings.append(
                    'also predicted to cut %s at %d site(s)' % (name, len(risky)))

        out.append(cand)

    return out


def design(seq: str, seq_name: str = 'target', offset: int = 0,
           opts: Optional[DesignOptions] = None) -> List[DesignCandidate]:
    """Enumerate, score and rank TasR designs over ``seq``."""
    opts = opts or DesignOptions()
    targets = enumerate_targets(
        seq, seq_name=seq_name, offset=offset,
        spacer_len=opts.scaffold.spacer_len, gaps=tuple(opts.gaps),
        stagger=opts.stagger, orientations=tuple(opts.orientations))
    candidates = score_candidates(targets, seq, opts)
    keep = [c for c in candidates if not c.rejected]
    keep.sort(key=lambda c: -c.score)
    return keep
