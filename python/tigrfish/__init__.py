"""tigrfish -- TasR (TIGR-Tas) guide RNA design for zebrafish.

TIGR-Tas nucleases are guided by a 36 nt tigRNA carrying two 9 nt spacers that
pair with opposite strands of an 18 bp target, need no PAM, and cut with an 8 nt
3' overhang. This package designs and ranks those guides, and emits the matching
CRISPResso2 ``--tigr_guide`` command so that design and analysis share one
geometry model.

Reference: Faure, Saito et al., Science 387:eadv9789 (2025).
"""

from .geometry import TigrTarget, enumerate_targets, reverse_complement
from .scaffold import SCAFFOLDS, TASR_SCAFFOLD, TigrScaffold
from .design import DesignCandidate, DesignOptions, design

__version__ = '0.1.0'

__all__ = [
    'TigrTarget', 'enumerate_targets', 'reverse_complement',
    'TigrScaffold', 'TASR_SCAFFOLD', 'SCAFFOLDS',
    'DesignCandidate', 'DesignOptions', 'design',
    '__version__',
]
