"""Minimal FASTA reading, with no third-party dependency."""

from __future__ import annotations

import gzip
import io
import os
from typing import Dict, Iterator, Tuple

__all__ = ['open_maybe_gzip', 'iter_fasta', 'read_fasta', 'read_single']


def open_maybe_gzip(path: str):
    if str(path).endswith(('.gz', '.bgz')):
        return io.TextIOWrapper(gzip.open(path, 'rb'))
    return open(path, 'r')


def iter_fasta(path: str) -> Iterator[Tuple[str, str]]:
    """Yield ``(name, sequence)`` per record, streaming one record at a time.

    ``name`` is the first whitespace-delimited token of the header, which is how
    genome FASTA files name chromosomes.
    """
    name = None
    chunks = []
    with open_maybe_gzip(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(chunks).upper()
                name = line[1:].strip().split()[0] if line[1:].strip() else ''
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, ''.join(chunks).upper()


def read_fasta(path: str) -> Dict[str, str]:
    """Read every record into a dict. Fine for a locus; not for a genome."""
    return dict(iter_fasta(path))


def read_single(path_or_seq: str) -> Tuple[str, str]:
    """Accept either a FASTA path or a bare sequence string.

    Returns ``(name, sequence)``. A bare sequence is named ``"input"``.
    """
    candidate = str(path_or_seq)
    if os.path.exists(candidate):
        records = list(iter_fasta(candidate))
        if not records:
            raise ValueError('No FASTA records in %s' % candidate)
        if len(records) > 1:
            raise ValueError(
                '%s holds %d records; pass a single-record FASTA or name one '
                'with --seq-name' % (candidate, len(records)))
        return records[0]
    cleaned = ''.join(candidate.split()).upper()
    if cleaned and set(cleaned) <= set('ACGTNU'):
        return 'input', cleaned.replace('U', 'T')
    raise ValueError('%r is neither an existing file nor a nucleotide sequence'
                     % path_or_seq)
