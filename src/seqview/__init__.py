r"""seqview: Interactive Multiple Sequence Alignment viewer for marimo and the terminal.

Exposes the `MSAWidget` AnyWidget component, standalone HTML builder `render_msa`,
and sequence/alignment loaders for FASTA, DataFrames, `minimap2 --cs=long` PAF,
and `rammappy` alignment batches.

Attributes:
    __version__ (str): Installed package version or `"unknown"` when uninstalled.
"""

import importlib.metadata
from typing import TYPE_CHECKING, Any

from seqview.html import HtmlMSA, render_msa
from seqview.parser import (
    AlignmentData,
    SeqRecord,
    load_alignment,
    parse_fasta,
    parse_paf_cs,
    parse_rammappy_batch,
    translate_nt_alignment,
)

if TYPE_CHECKING:
    from seqview.widget import MSAWidget

try:
    __version__ = importlib.metadata.version("seqview")
except importlib.metadata.PackageNotFoundError:
    __version__ = "unknown"

__all__ = [
    "AlignmentData",
    "HtmlMSA",
    "MSAWidget",
    "SeqRecord",
    "__version__",
    "load_alignment",
    "parse_fasta",
    "parse_paf_cs",
    "parse_rammappy_batch",
    "render_msa",
    "translate_nt_alignment",
]


def __getattr__(name: str) -> Any:
    """Lazily import `MSAWidget` so CLI startup remains stdlib-only."""
    if name == "MSAWidget":
        from seqview.widget import MSAWidget

        return MSAWidget
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
