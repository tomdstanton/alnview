r"""Self-contained interactive HTML MSA builder sharing the exact JS/CSS core with `MSAWidget`."""

import html
import json
import uuid
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, ClassVar, final

from alnview.parser import AlignmentData, GeneticCode, MoleculeMode, PaletteName


@final
class HtmlMSA(str):
    r"""HTML string subclass implementing `_repr_html_()` and standalone rendering for alignments."""

    _ASSET_DIR: ClassVar[Path] = Path(__file__).parent

    def _repr_html_(self) -> str:
        r"""Return self for IPython, Jupyter, and marimo HTML rendering."""
        return str(self)

    @classmethod
    def _standalone_js_bundle(cls) -> str:
        raw_js = (cls._ASSET_DIR / "viewer.js").read_text(encoding="utf-8")
        cleaned = raw_js.replace("export function mountStandalone", "function mountStandalone")
        return cleaned.replace("export default { render };", "")

    @classmethod
    def render(
        cls,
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
        max_height: int = 680,
        id_col: str = "id",
        seq_col: str = "seq",
        aa_col: str | None = None,
        nt_col: str | None = None,
        meta_col: str | None = None,
        badges_col: str | None = None,
        title: str = "",
        standalone: bool = True,
    ) -> HtmlMSA:
        r"""Render an alignment into a self-contained, zero-CDN interactive HTML document or fragment.

        Args:
            sequences: Input alignment (`AlignmentData`, FASTA, PAF, `MappingBatch`, dict, or DataFrame).
            ref: Optional reference sequence (`str`, `bytes`, `(name, seq)`, `Path`, or record).
            molecule: Initial sequence track (`"auto"`, `"aa"`, or `"nt"`).
            diff_only: Start in match-dot (`·`) difference view relative to the active reference.
            palette: Initial residue color scheme (`"zappo"`, `"clustal"`, `"hydrophobicity"`, `"mismatch"`, `"none"`).
            genetic_code: NCBI genetic code (`11` bacterial/plastid or `1` standard).
            translate_nt: Translate codon-aligned nucleotide alignments in-frame automatically.
            queries: Optional query records/names used to label per-hit `MappingBatch` rows.
            deduplicate: Collapse identical `cs` alleles (`True` by default when `queries` is `None`).
            primary_only: Exclude secondary alignments when loading a `MappingBatch`.
            target: Optional target contig name filter for multi-target `MappingBatch` inputs.
            max_height: Maximum scrollable viewport height in pixels.
            id_col: Sequence identifier column name for DataFrame inputs.
            seq_col: Fallback sequence column name for DataFrame inputs.
            aa_col: Explicit amino-acid MSA column name for DataFrame inputs.
            nt_col: Explicit nucleotide MSA column name for DataFrame inputs.
            meta_col: Optional count/metadata column name for DataFrame inputs.
            badges_col: Optional badge list column name for DataFrame inputs.
            title: Optional heading displayed above standalone HTML documents.
            standalone: Wrap output in a complete `<!DOCTYPE html>` page when `True`.

        Returns:
            Self-contained HTML document or embeddable fragment.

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

        css_text = (cls._ASSET_DIR / "viewer.css").read_text(encoding="utf-8")
        js_text = cls._standalone_js_bundle()
        mount_id = f"sqv-{uuid.uuid4().hex[:10]}"
        initial_state = {
            "payload": data.to_payload(),
            "molecule": resolved_mol,
            "diff_only": diff_only,
            "palette": palette,
            "reference_id": "__pinned__",
            "search_query": "",
            "max_height": max_height,
            "selected_ids": [],
            "selected_cols": [],
        }
        json_state = json.dumps(initial_state).replace("</", "<\\/")
        doc_title = html.escape(data.title or "alnview MSA")

        fragment = f"""<style>{css_text}</style>
<div id="{mount_id}"></div>
<script>
(() => {{
{js_text}
const el = document.getElementById({json.dumps(mount_id)});
mountStandalone(el, {json_state});
}})();
</script>"""

        if not standalone:
            return cls(fragment)

        heading_html = (
            f'<h1 style="font-size:15px;font-weight:600;margin:0 0 10px 0;opacity:0.88;">{doc_title}</h1>'
            if data.title
            else ""
        )
        full_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1" />
  <title>{doc_title}</title>
  <style>
    :root {{ color-scheme: light dark; }}
    body {{
      margin: 0;
      padding: 16px;
      font-family: ui-sans-serif, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
      background: #f8fafc;
      color: #0f172a;
    }}
    @media (prefers-color-scheme: dark) {{
      body {{ background: #020617; color: #e2e8f0; }}
    }}
  </style>
</head>
<body>
  {heading_html}
  {fragment}
</body>
</html>
"""
        return cls(full_doc)
