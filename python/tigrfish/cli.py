"""Command line interface for tigrfish."""

from __future__ import annotations

import argparse
import json
import sys
from typing import List, Optional

from . import __version__
from . import offtarget as ot
from .design import DesignCandidate, DesignOptions, WEIGHTS, design
from .fasta import read_fasta, read_single
from .geometry import MAX_TOLERATED_GAP, reverse_complement
from .scaffold import SCAFFOLDS, TASR_SCAFFOLD, ScaffoldError, to_dna, to_rna

DESIGN_COLUMNS = [
    'rank', 'name', 'seq_name', 'site_start_1based', 'site_end_1based',
    'orientation', 'gap_bp', 'spacer_a', 'spacer_b', 'target_duplex',
    'tigrna_36nt', 'insert_dna_27nt',
    'cut_point_1based', 'bottom_nick_1based', 'top_nick_1based',
    'overhang_1based', 'score', 'out_of_frame_pct', 'self_pairing_bp',
    'gc_a', 'gc_b', 'offtarget_screened', 'offtarget_identical',
    'offtarget_cleavage_risk', 'offtarget_nick_risk', 'specificity',
    'paralog_hits', 'warnings',
]


def _gc(seq: str) -> float:
    return sum(seq.count(b) for b in 'GC') / len(seq) if seq else 0.0


def _row(idx: int, cand: DesignCandidate) -> dict:
    t = cand.target
    summary = cand.offtarget
    return {
        'rank': idx,
        'name': '%s_%d' % (t.seq_name, t.genomic_cut_point),
        'seq_name': t.seq_name,
        'site_start_1based': t.offset + t.start + 1,
        'site_end_1based': t.offset + t.end,
        'orientation': t.orientation,
        'gap_bp': t.gap,
        'spacer_a': t.spacer_a,
        'spacer_b': t.spacer_b,
        'target_duplex': t.target_seq,
        'tigrna_36nt': cand.tigrna,
        'insert_dna_27nt': cand.insert_dna,
        'cut_point_1based': t.genomic_cut_point,
        'bottom_nick_1based': t.offset + t.nick_bottom + 1,
        'top_nick_1based': t.offset + t.nick_top + 1,
        'overhang_1based': ('%d-%d' % (t.offset + t.overhang[0] + 1,
                                       t.offset + t.overhang[1] + 1)
                            if t.overhang else 'none'),
        'score': round(cand.score, 2),
        'out_of_frame_pct': cand.components.get('out_of_frame_pct', ''),
        'self_pairing_bp': int(cand.components.get('self_pairing_bp', 0)),
        'gc_a': round(_gc(t.spacer_a), 3),
        'gc_b': round(_gc(t.spacer_b), 3),
        'offtarget_screened': 'yes' if summary else 'no',
        'offtarget_identical': summary.n_identical if summary else '',
        'offtarget_cleavage_risk': summary.n_cleavage_risk if summary else '',
        'offtarget_nick_risk': summary.n_nick_risk if summary else '',
        'specificity': round(summary.specificity, 4) if summary else '',
        'paralog_hits': (';'.join('%s:%d' % kv for kv in cand.paralog_hits.items())
                         or 'none'),
        'warnings': ' | '.join(cand.warnings) or 'none',
    }


def _parse_region(text: str):
    """Parse ``name:start-end`` (1-based inclusive) into (name, start0, end)."""
    if ':' not in text:
        return text, None, None
    name, span = text.rsplit(':', 1)
    lo, _, hi = span.partition('-')
    return name, int(lo.replace(',', '')) - 1, int(hi.replace(',', ''))


def _load_variant_positions(path: str, seq_name: str, offset: int,
                            length: int) -> set:
    """Read a VCF and return variant positions in target-sequence coordinates.

    Only records on ``seq_name`` are used. VCF POS is 1-based.
    """
    keep = set()
    with open(path) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 5:
                continue
            chrom, pos = fields[0], fields[1]
            if chrom != seq_name and chrom.lstrip('chr') != seq_name.lstrip('chr'):
                continue
            ref = fields[3]
            try:
                start = int(pos) - 1 - offset
            except ValueError:
                continue
            for i in range(max(0, start), min(length, start + max(1, len(ref)))):
                keep.add(i)
    return keep


# ---------------------------------------------------------------------------
# subcommands
# ---------------------------------------------------------------------------

def cmd_design(args) -> int:
    seq_name, seq = read_single(args.target)
    offset = args.offset

    if args.region:
        region_name, lo, hi = _parse_region(args.region)
        if lo is not None:
            if lo < 0 or hi > len(seq):
                sys.stderr.write(
                    'Region %s lies outside the %d bp supplied sequence.\n'
                    % (args.region, len(seq)))
                return 2
            seq = seq[lo:hi]
            offset += lo
        seq_name = region_name or seq_name
    if args.seq_name:
        seq_name = args.seq_name

    variant_positions = None
    if args.variants:
        variant_positions = _load_variant_positions(
            args.variants, seq_name, offset, len(seq))
        sys.stderr.write('Excluding %d variant position(s) from %s\n'
                         % (len(variant_positions), args.variants))

    paralogs = {}
    for path in args.paralog or []:
        paralogs.update(read_fasta(path))

    cds_interval = None
    if args.cds:
        lo, _, hi = args.cds.partition('-')
        cds_interval = (int(lo) - 1 - offset, int(hi) - offset)

    opts = DesignOptions(
        scaffold=SCAFFOLDS[args.scaffold],
        gaps=tuple(int(g) for g in args.gaps.split(',')),
        orientations=('+', '-') if args.both_orientations else ('+',),
        stagger=args.stagger,
        genome=args.genome,
        max_mismatches=args.max_mismatches,
        exhaustive_offtarget=args.exhaustive_offtarget,
        variant_positions=variant_positions,
        cds_interval=cds_interval,
        cds_total_len=args.cds_length,
        top=args.top,
    )
    opts.paralog_seqs = paralogs

    candidates = design(seq, seq_name, offset, opts)
    if not candidates:
        sys.stderr.write('No candidate survived the filters.\n')
        return 1

    kept = candidates[:args.top]
    rows = [_row(i + 1, c) for i, c in enumerate(kept)]

    if args.tsv:
        with open(args.tsv, 'w') as handle:
            handle.write('\t'.join(DESIGN_COLUMNS) + '\n')
            for row in rows:
                handle.write('\t'.join(str(row[c]) for c in DESIGN_COLUMNS) + '\n')
        sys.stderr.write('Wrote %d designs to %s\n' % (len(rows), args.tsv))

    if args.json:
        with open(args.json, 'w') as handle:
            json.dump({'version': __version__, 'designs': rows}, handle, indent=2)
        sys.stderr.write('Wrote %s\n' % args.json)

    if not args.quiet:
        print('%d candidate sites scored; showing top %d'
              % (len(candidates), len(kept)))
        if not args.genome:
            print('NOTE: no --genome given, so specificity was not scored. For '
                  'a PAM-free nuclease this is the criterion that usually '
                  'decides; treat this ranking as provisional.')
        print()
        header = ('%-4s %-22s %-10s %-10s %6s %7s %5s  %s'
                  % ('rank', 'site', 'spacerA', 'spacerB', 'score', 'oof%',
                     'selfP', 'flags'))
        print(header)
        print('-' * len(header))
        for i, cand in enumerate(kept, 1):
            t = cand.target
            flags = 'ok' if not cand.warnings else '%d warning(s)' % len(cand.warnings)
            print('%-4d %-22s %-10s %-10s %6.1f %7s %5d  %s'
                  % (i, t.site_label, t.spacer_a, t.spacer_b, cand.score,
                     cand.components.get('out_of_frame_pct', '-'),
                     int(cand.components.get('self_pairing_bp', 0)), flags))

        best = kept[0]
        print()
        print('Top design %s' % best.target.site_label)
        print(best.target.schematic(seq))
        print()
        print('  tigRNA (36 nt, RNA)  %s' % best.tigrna)
        print('  cassette (DNA, 27nt) %s' % best.insert_dna)
        print('    = spacer A + loop repeat + spacer B; the edge repeats come')
        print('      from the U6 scaffold vector, so this is what you clone in.')
        print()
        print('  analyse the edit with:')
        print('    %s' % best.crispresso_command())
        for warning in best.warnings:
            print('  ! %s' % warning)
    return 0


def cmd_inspect(args) -> int:
    scaffold = SCAFFOLDS[args.scaffold]
    try:
        spacer_a, spacer_b = scaffold.decompose(args.tigrna)
    except ScaffoldError as exc:
        sys.stderr.write('%s\n' % exc)
        return 2
    duplex = to_dna(spacer_a) + reverse_complement(to_dna(spacer_b))
    print('scaffold         %s' % scaffold.name)
    print('tigRNA           %s (%d nt)' % (to_rna(args.tigrna), len(args.tigrna)))
    print("5' edge repeat   %s" % scaffold.five_edge)
    print('spacer A         %s' % spacer_a)
    print('loop repeat      %s' % scaffold.loop)
    print('spacer B         %s' % spacer_b)
    print("3' edge repeat   %s" % scaffold.three_edge)
    print()
    print('target duplex    %s' % duplex)
    print('                 (half-site A then half-site B; spacer B pairs with')
    print('                  the top strand, so the duplex carries its reverse')
    print('                  complement)')
    print()
    print('analyse with     CRISPResso ... --tigr_guide %s+%s'
          % (to_dna(spacer_a), to_dna(spacer_b)))
    return 0


def cmd_build(args) -> int:
    scaffold = SCAFFOLDS[args.scaffold]
    try:
        tigrna = scaffold.build(args.spacer_a, args.spacer_b)
        insert = scaffold.insert(args.spacer_a, args.spacer_b)
    except ScaffoldError as exc:
        sys.stderr.write('%s\n' % exc)
        return 2
    a, b = to_dna(args.spacer_a), to_dna(args.spacer_b)
    print('tigRNA (RNA, 36 nt)      %s' % tigrna)
    print('tigRNA (DNA, 36 nt)      %s' % to_dna(tigrna))
    print('cassette (DNA, 27 nt)    %s' % insert)
    print('cassette, bottom strand  %s' % reverse_complement(insert))
    print('target duplex            %s' % (a + reverse_complement(b)))
    print()
    print('For zebrafish the simplest route is to order the 36 nt tigRNA as a')
    print('synthetic RNA and co-inject it with TasR mRNA or protein; at 36 nt it')
    print('is well within chemical synthesis, unlike a ~100 nt sgRNA.')
    print()
    print('For a U6 plasmid route, the published scaffold carries two inverted')
    print('BbsI sites and the cassette above goes in by Golden Gate as two')
    print('annealed oligos. The overhangs depend on your vector, so they are not')
    print('printed here -- add your own 4 nt BbsI overhangs to the cassette.')
    print()
    print('analyse with  CRISPResso ... --tigr_guide %s+%s' % (a, b))
    return 0


def cmd_offtarget(args) -> int:
    duplex = ot.duplex_for_spacers(to_dna(args.spacer_a), to_dna(args.spacer_b),
                                   args.gap)
    print('target duplex %s' % duplex, file=sys.stderr)

    def progress(name, length):
        if args.verbose:
            sys.stderr.write('  scanning %s (%d bp)\n' % (name, length))

    hits = ot.scan_genome(
        duplex, args.genome, len(to_dna(args.spacer_a)), args.gap,
        args.max_mismatches, require_seed_intact=not args.exhaustive,
        progress=progress)
    summary = ot.summarise(hits, keep=args.top)

    print('identical sites      %d' % summary.n_identical)
    print('cleavage-risk sites  %d' % summary.n_cleavage_risk)
    print('nick-risk sites      %d' % summary.n_nick_risk)
    print('low-risk matches     %d' % summary.n_low)
    print('specificity          %.4f' % summary.specificity)
    print()
    cols = ['seq_name', 'start_1based', 'strand', 'matched_seq', 'n_mismatches',
            'mismatches_spacer_a', 'mismatches_spacer_b', 'seed_intact',
            'dsb_score', 'category']
    print('\t'.join(cols))
    for hit in summary.hits:
        row = hit.as_row()
        print('\t'.join(str(row[c]) for c in cols))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog='tigrfish',
        description=('Design TasR (TIGR-Tas) tigRNA guides for zebrafish. '
                     'TIGR-Tas needs no PAM, so every position is targetable '
                     'and the job is ranking, not searching.'))
    parser.add_argument('--version', action='version',
                        version='tigrfish ' + __version__)
    subs = parser.add_subparsers(dest='command', required=True)

    common = dict(scaffold=dict(choices=sorted(SCAFFOLDS), default='tasr',
                                help='tigRNA scaffold (default: tasr)'))

    p = subs.add_parser('design', help='enumerate and rank guides over a target')
    p.add_argument('target', help='FASTA file or bare nucleotide sequence')
    p.add_argument('--region', help='restrict to name:start-end (1-based)')
    p.add_argument('--seq-name', help='override the sequence name in output')
    p.add_argument('--offset', type=int, default=0,
                   help='1-based genomic coordinate of the first base, minus 1, '
                        'so that reported positions are absolute')
    p.add_argument('--genome', help='genome FASTA for off-target screening')
    p.add_argument('--variants', help='VCF of background strain variants to avoid')
    p.add_argument('--paralog', action='append',
                   help='FASTA of a paralog to check for cross-reactivity; '
                        'repeatable')
    p.add_argument('--cds', help='coding interval as start-end (1-based, '
                                 'absolute) for frameshift scoring')
    p.add_argument('--cds-length', type=int,
                   help='total CDS length in bp, for position scoring')
    p.add_argument('--gaps', default='0',
                   help='comma-separated half-site gaps to consider, 0-%d '
                        '(default 0)' % MAX_TOLERATED_GAP)
    p.add_argument('--both-orientations', action='store_true',
                   help='also emit the A/B-swapped tigRNA for each site. Only '
                        'the default orientation matches the published '
                        'construct, so these are offered but not assumed equal')
    p.add_argument('--stagger', type=int, default=8,
                   help='staggered-break width in nt (default 8)')
    p.add_argument('--max-mismatches', type=int, default=4)
    p.add_argument('--exhaustive-offtarget', action='store_true',
                   help='do not require intact seeds when scanning; much slower')
    p.add_argument('--top', type=int, default=20)
    p.add_argument('--tsv', help='write the ranked table here')
    p.add_argument('--json', help='write the ranked table as JSON here')
    p.add_argument('--quiet', action='store_true')
    p.add_argument('--scaffold', **common['scaffold'])
    p.set_defaults(func=cmd_design)

    p = subs.add_parser('inspect', help='decompose a 36 nt tigRNA into its parts')
    p.add_argument('tigrna')
    p.add_argument('--scaffold', **common['scaffold'])
    p.set_defaults(func=cmd_inspect)

    p = subs.add_parser('build', help='assemble a tigRNA from two spacers')
    p.add_argument('--spacer-a', required=True)
    p.add_argument('--spacer-b', required=True)
    p.add_argument('--scaffold', **common['scaffold'])
    p.set_defaults(func=cmd_build)

    p = subs.add_parser('offtarget', help='scan a genome for off-target sites')
    p.add_argument('--spacer-a', required=True)
    p.add_argument('--spacer-b', required=True)
    p.add_argument('--genome', required=True)
    p.add_argument('--gap', type=int, default=0)
    p.add_argument('--max-mismatches', type=int, default=4)
    p.add_argument('--exhaustive', action='store_true')
    p.add_argument('--top', type=int, default=50)
    p.add_argument('--verbose', action='store_true')
    p.set_defaults(func=cmd_offtarget)

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == '__main__':
    sys.exit(main())
