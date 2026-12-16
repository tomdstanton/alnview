r"""AnyWidget MSA component for marimo and Jupyter notebooks."""

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, final

import anywidget
import traitlets

from alnview.parser import AlignmentData, GeneticCode, MoleculeMode, PaletteName


@final
class MSAWidget(anywidget.AnyWidget):
    r"""Interactive Multiple Sequence Alignment AnyWidget.

    Wrap with `mo.ui.anywidget(MSAWidget(...))` in marimo to read reactive
    `widget.value["selected_ids"]` and `widget.value["selected_cols"]` selections.

    Attributes:
        alignment: Normalized `AlignmentData` backing this widget instance.
    """

    _esm = Path(__file__).with_name("viewer.js")
    _css = Path(__file__).with_name("viewer.css")

    payload = traitlets.Dict().tag(sync=True)
    molecule = traitlets.Unicode("aa").tag(sync=True)
    diff_only = traitlets.Bool(True).tag(sync=True)
    palette = traitlets.Unicode("zappo").tag(sync=True)
    reference_id = traitlets.Unicode("__pinned__").tag(sync=True)
    search_query = traitlets.Unicode("").tag(sync=True)
    max_height = traitlets.Int(520).tag(sync=True)
    selected_ids = traitlets.List(traitlets.Unicode()).tag(sync=True)
    selected_cols = traitlets.List(traitlets.Int()).tag(sync=True)

    def __init__(
        self,
        sequences: AlignmentData | Path | str | Mapping[str, str] | Sequence[tuple[str, str]] | Any,
        *,
        ref: Any = None,
        molecule: MoleculeMode = "auto",
        diff_only: bool = True,
        palette: PaletteName = "zappo",
        genetic_code: GeneticCode = 11,
        translate_nt: bool = True,
        queries: Sequence[Any] | None = None,
        deduplicate: bool | None = None,
        primary_only: bool = True,
        target: bytes | str | None = None,
        max_height: int = 520,
        id_col: str = "id",
        seq_col: str = "seq",
        aa_col: str | None = None,
        nt_col: str | None = None,
        meta_col: str | None = None,
        badges_col: str | None = None,
        title: str = "",
    ) -> None:
        r"""Initialize an interactive `MSAWidget` from aligned sequences or `cs` alignments.

        Args:
            sequences: Input alignment (`AlignmentData`, FASTA path/string, PAF path/string,
                `MappingBatch`/`MappingIterator`, dict, `(id, seq)` pairs, or DataFrame).
            ref: Optional reference sequence (`str`, `bytes`, `(name, seq)`, `Path`, or record).
            molecule: Initial track to display (`"auto"`, `"aa"`, or `"nt"`).
            diff_only: Start in match-dot (`·`) difference mode relative to the reference.
            palette: Initial color scheme (`"zappo"`, `"clustal"`, `"hydrophobicity"`, `"mismatch"`, `"none"`).
            genetic_code: NCBI translation table (`11` bacterial/plastid or `1` standard).
            translate_nt: Automatically translate codon-aligned nucleotide alignments in-frame.
            queries: Optional query records/names used to label per-hit rows for `MappingBatch`.
            deduplicate: Collapse identical `cs` alleles (`True` by default when `queries` is `None`).
            primary_only: Exclude secondary alignments when loading a `MappingBatch`.
            target: Optional target sequence name filter for multi-contig `MappingBatch` inputs.
            max_height: Maximum scrollable viewport height in pixels.
            id_col: Sequence identifier column name for DataFrame inputs.
            seq_col: Fallback sequence column name for DataFrame inputs.
            aa_col: Explicit amino-acid sequence column name for DataFrame inputs.
            nt_col: Explicit nucleotide sequence column name for DataFrame inputs.
            meta_col: Optional count/metadata column name for DataFrame inputs.
            badges_col: Optional warning badge column name for DataFrame inputs.
            title: Optional heading string stored in the alignment metadata.

        Raises:
            ValueError: If `palette`, `molecule`, or `max_height` is invalid.
        """
        if palette not in AlignmentData.VALID_PALETTES:
            raise ValueError(f"Unsupported palette {palette!r}; choose from {sorted(AlignmentData.VALID_PALETTES)}.")
        if molecule not in AlignmentData.VALID_MOLECULES:
            raise ValueError(f"Unsupported molecule {molecule!r}; choose from {sorted(AlignmentData.VALID_MOLECULES)}.")
        if max_height <= 0:
            raise ValueError(f"max_height must be positive, got {max_height}.")

        data = AlignmentData.load(
            sequences,
            ref=ref,
            molecule=molecule,
            genetic_code=genetic_code,
            translate_nt=translate_nt,
            queries=queries,
            deduplicate=deduplicate,
            primary_only=primary_only,
            target=target,
            id_col=id_col,
            seq_col=seq_col,
            aa_col=aa_col,
            nt_col=nt_col,
            meta_col=meta_col,
            badges_col=badges_col,
            title=title,
        )
        resolved_mol = data.resolve_molecule(molecule)

        super().__init__(
            payload=data.to_payload(),
            molecule=resolved_mol,
            diff_only=diff_only,
            palette=palette,
            reference_id="__pinned__",
            search_query="",
            max_height=max_height,
            selected_ids=[],
            selected_cols=[],
        )
        self.alignment: AlignmentData = data
