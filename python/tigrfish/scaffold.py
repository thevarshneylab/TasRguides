"""
tigRNA scaffold assembly and decomposition.

A mature tigRNA is 36 nt and is built, 5' to 3', as

    [3' half of an edge repeat] spacer A [loop repeat] spacer B [5' half of an edge repeat]

because the processed species "started from the middle of an edge repeat,
followed by spacer A, loop repeat, and spacer B, and ended in the middle of a
second edge repeat" (Faure, Saito et al., Science 2025).

Every repeat in a TIGR array begins with box D (``UG``) and ends with box C
(``CCA``). That rule pins the scaffold down. Taking the only TasR tigRNA
deposited with the paper -- Addgene 238213, pMIIS948-CXCR4, whose 36-nt insert
is ``AGCCAAAUGUACAAUGAAACCCAUUCAAACGUUGCG`` -- there is exactly one way to split
it into 5' edge half + 9 nt spacer + loop repeat + 9 nt spacer + 3' edge half
such that the 5' half ends in ``CCA``, the loop starts with ``UG`` and ends with
``CCA``, and the 3' half starts with ``UG``:

    AGCCA | AAUGUACAA | UGAAACCCA | UUCAAACGU | UGCG
    5'edge  spacer A     loop        spacer B   3'edge

``tests/test_scaffold.py`` re-derives this by brute force rather than trusting
the constants below.

Provenance note: the constant parts were reconstructed from the deposited
construct plus the paper's box C / box D definitions, not copied from a
published scaffold table. They reproduce the deposited tigRNA exactly. The
spacer pair recovered for CXCR4 was not re-checked against the human genome.
"""

from __future__ import annotations

from dataclasses import dataclass

__all__ = [
    'TigrScaffold',
    'TASR_SCAFFOLD',
    'SCAFFOLDS',
    'BOX_C',
    'BOX_D',
    'ScaffoldError',
    'to_rna',
    'to_dna',
]

#: Box C closes every repeat, box D opens it.
BOX_C = 'CCA'
BOX_D = 'UG'


class ScaffoldError(ValueError):
    """Raised when a tigRNA or spacer does not fit the scaffold."""


def to_rna(seq: str) -> str:
    return seq.strip().upper().replace('T', 'U')


def to_dna(seq: str) -> str:
    return seq.strip().upper().replace('U', 'T')


@dataclass(frozen=True)
class TigrScaffold:
    """The constant parts of a tigRNA, and the spacer length it expects.

    All sequences are held as RNA; :meth:`build` can emit either alphabet.
    """

    name: str
    five_edge: str
    loop: str
    three_edge: str
    spacer_len: int
    reference: str = ''

    # -- invariants --------------------------------------------------------

    def __post_init__(self) -> None:
        if not self.five_edge.endswith(BOX_C):
            raise ScaffoldError(
                '%s: the 5\' edge-repeat half is the 3\' end of a repeat, so it '
                'must end with box C (%s); got %r'
                % (self.name, BOX_C, self.five_edge))
        if not self.loop.startswith(BOX_D) or not self.loop.endswith(BOX_C):
            raise ScaffoldError(
                '%s: the loop repeat is a whole repeat, so it must start with '
                'box D (%s) and end with box C (%s); got %r'
                % (self.name, BOX_D, BOX_C, self.loop))
        if not self.three_edge.startswith(BOX_D):
            raise ScaffoldError(
                '%s: the 3\' edge-repeat half is the 5\' end of a repeat, so it '
                'must start with box D (%s); got %r'
                % (self.name, BOX_D, self.three_edge))

    @property
    def mature_len(self) -> int:
        """Length of the assembled tigRNA (36 nt for TasR)."""
        return (len(self.five_edge) + len(self.loop) + len(self.three_edge)
                + 2 * self.spacer_len)

    @property
    def insert_len(self) -> int:
        """Length of the variable cassette: spacer A + loop + spacer B."""
        return 2 * self.spacer_len + len(self.loop)

    # -- assembly ----------------------------------------------------------

    def build(self, spacer_a: str, spacer_b: str, rna: bool = True) -> str:
        """Assemble the mature tigRNA from two spacers."""
        a, b = self._check_spacers(spacer_a, spacer_b)
        seq = self.five_edge + a + self.loop + b + self.three_edge
        return seq if rna else to_dna(seq)

    def insert(self, spacer_a: str, spacer_b: str, rna: bool = False) -> str:
        """The variable cassette only.

        The paper's cloning route keeps the edge repeats in the vector: the
        scaffold carries "two inverted BbsI type IIS restriction sites" behind
        the U6 promoter, and the split guide is dropped in by Golden Gate as two
        annealed complementary oligonucleotides. That insert is this.
        """
        a, b = self._check_spacers(spacer_a, spacer_b)
        seq = a + self.loop + b
        return seq if rna else to_dna(seq)

    def _check_spacers(self, spacer_a: str, spacer_b: str):
        a, b = to_rna(spacer_a), to_rna(spacer_b)
        for label, spacer in (('A', a), ('B', b)):
            if len(spacer) != self.spacer_len:
                raise ScaffoldError(
                    'Spacer %s is %d nt but %s expects %d nt.'
                    % (label, len(spacer), self.name, self.spacer_len))
            bad = sorted(set(spacer) - set('ACGU'))
            if bad:
                raise ScaffoldError(
                    'Spacer %s contains non-nucleotide characters: %s'
                    % (label, ' '.join(bad)))
        return a, b

    # -- decomposition -----------------------------------------------------

    def decompose(self, tigrna: str):
        """Recover ``(spacer_a, spacer_b)`` from a mature tigRNA.

        Raises :class:`ScaffoldError` if the sequence does not carry this
        scaffold, which is the useful check when someone pastes in a tigRNA of
        unknown provenance.
        """
        seq = to_rna(tigrna)
        if len(seq) != self.mature_len:
            raise ScaffoldError(
                'A %s tigRNA is %d nt; got %d nt.'
                % (self.name, self.mature_len, len(seq)))
        if not seq.startswith(self.five_edge):
            raise ScaffoldError(
                'tigRNA does not start with the %s 5\' edge-repeat half (%s).'
                % (self.name, self.five_edge))
        if not seq.endswith(self.three_edge):
            raise ScaffoldError(
                'tigRNA does not end with the %s 3\' edge-repeat half (%s).'
                % (self.name, self.three_edge))

        start_a = len(self.five_edge)
        spacer_a = seq[start_a:start_a + self.spacer_len]
        start_loop = start_a + self.spacer_len
        loop = seq[start_loop:start_loop + len(self.loop)]
        if loop != self.loop:
            raise ScaffoldError(
                'Expected the %s loop repeat (%s) between the spacers; found %s.'
                % (self.name, self.loop, loop))
        start_b = start_loop + len(self.loop)
        spacer_b = seq[start_b:start_b + self.spacer_len]
        return spacer_a, spacer_b


#: The TasR scaffold, reconstructed as described in this module's docstring.
TASR_SCAFFOLD = TigrScaffold(
    name='TasR',
    five_edge='AGCCA',
    loop='UGAAACCCA',
    three_edge='UGCG',
    spacer_len=9,
    reference=('Faure, Saito et al., Science 387:eadv9789 (2025); scaffold '
               'reconstructed from Addgene 238213 (pMIIS948-CXCR4)'),
)

SCAFFOLDS = {'tasr': TASR_SCAFFOLD}

#: The deposited CXCR4 tigRNA, kept as a regression fixture.
CXCR4_TIGRNA = 'AGCCAAAUGUACAAUGAAACCCAUUCAAACGUUGCG'
