"""Tests for the command line interface."""

import json

import pytest

from tigrfish.cli import main
from tigrfish.scaffold import CXCR4_TIGRNA

TYR = 'examples/tyr_GRCz11_chr15_43799258_43800457.fa'


def test_inspect_recovers_the_deposited_spacers(capsys):
    assert main(['inspect', CXCR4_TIGRNA]) == 0
    out = capsys.readouterr().out
    assert 'AAUGUACAA' in out and 'UUCAAACGU' in out
    assert '--tigr_guide AATGTACAA+TTCAAACGT' in out


def test_inspect_rejects_a_foreign_tigrna(capsys):
    assert main(['inspect', 'A' * 36]) == 2


def test_build_round_trips_through_inspect(capsys):
    assert main(['build', '--spacer-a', 'AATGTACAA',
                 '--spacer-b', 'TTCAAACGT']) == 0
    out = capsys.readouterr().out
    assert CXCR4_TIGRNA in out


def test_build_rejects_a_wrong_length_spacer():
    assert main(['build', '--spacer-a', 'AATG', '--spacer-b', 'TTCAAACGT']) == 2


def test_design_on_the_zebrafish_fixture_writes_a_table(tmp_path, capsys):
    tsv = tmp_path / 'designs.tsv'
    code = main(['design', TYR, '--offset', '43799257', '--seq-name', 'tyr',
                 '--top', '5', '--tsv', str(tsv)])
    assert code == 0
    lines = tsv.read_text().strip().split('\n')
    assert len(lines) == 6
    header = lines[0].split('\t')
    assert 'spacer_a' in header and 'tigrna_36nt' in header
    for row in lines[1:]:
        fields = dict(zip(header, row.split('\t')))
        assert len(fields['spacer_a']) == 9
        assert len(fields['tigrna_36nt']) == 36
        assert int(fields['site_start_1based']) > 43799257


def test_design_warns_when_no_genome_is_given(capsys):
    main(['design', TYR, '--top', '2'])
    out = capsys.readouterr().out
    assert 'no --genome' in out


def test_design_json_output_is_valid(tmp_path):
    out = tmp_path / 'd.json'
    assert main(['design', TYR, '--top', '3', '--json', str(out),
                 '--quiet']) == 0
    payload = json.loads(out.read_text())
    assert len(payload['designs']) == 3
    assert payload['designs'][0]['rank'] == 1


def test_design_region_restricts_and_shifts_coordinates(tmp_path):
    out = tmp_path / 'd.json'
    main(['design', TYR, '--region', 'tyr:100-300', '--top', '3',
          '--json', str(out), '--quiet'])
    payload = json.loads(out.read_text())
    for row in payload['designs']:
        assert 100 <= row['site_start_1based'] <= 300


def test_design_rejects_an_out_of_range_region(capsys):
    assert main(['design', TYR, '--region', 'tyr:1-99999']) == 2


def test_offtarget_subcommand_runs(tmp_path, capsys):
    genome = tmp_path / 'g.fa'
    genome.write_text('>chr1\n%s\n' % ('ACGT' * 30 + 'AATGTACAAACGTTTGAA'
                                       + 'TGCA' * 30))
    assert main(['offtarget', '--spacer-a', 'AATGTACAA',
                 '--spacer-b', 'TTCAAACGT', '--genome', str(genome)]) == 0
    out = capsys.readouterr().out
    assert 'identical sites      1' in out
