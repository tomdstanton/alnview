"""Self-contained interactive HTML MSA builder sharing the exact JS/CSS core with `MSAWidget`."""

import html
import json
import uuid
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

from alnview.parser import VALID_MOLECULES, VALID_PALETTES, AlignmentData, GeneticCode, load_alignment

_ASSET_DIR = Path(__file__).parent


class HtmlMSA(str):
    """HTML string subclass implementing `_repr_html_()` for rich display in notebooks."""

    def _repr_html_(self) -> str:
        """Return self for IPython, Jupyter, and marimo HTML rendering."""
        return str(self)


def _standalone_js_bundle() -> str:
    raw_js = (_ASSET_DIR / "viewer.js").read_text(encoding="utf-8")
    cleaned = raw_js.replace("export function mountStandalone", "function mountStandalone")
    cleaned = cleaned.replace("export default { render };", "")
    return cleaned


def render_msa(
    sequences: AlignmentData | Path | str | Mapping[str, str] | Sequence[tuple[str, str]] | Any,
    *,
    ref: Any = None,
    molecule: Literal["auto", "aa", "nt"] = "auto",
    diff_only: bool = True,
    palette: Literal["zappo", "clustal", "hydrophobicity", "mismatch", "none"] = "zappo",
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
    """Render an alignment into a self-contained, zero-CDN interactive HTML document or fragment.

    Args:
        sequences: Input alignment (`AlignmentData`, FASTA, PAF, `MappingBatch`, dict, or DataFrame).
        ref: Optional reference sequence (`str`, `bytes`, `(name, seq)`, `Path`, or `Record`).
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
        HtmlMSA: Self-contained HTML document or embeddable fragment.

    Raises:
        ValueError: If `palette` or `molecule` is invalid.
    """
    if palette not in VALID_PALETTES:
        raise ValueError(f"Unsupported palette {palette!r}; choose from {sorted(VALID_PALETTES)}.")
    if molecule not in VALID_MOLECULES:
        raise ValueError(f"Unsupported molecule {molecule!r}; choose from {sorted(VALID_MOLECULES)}.")

    data = load_alignment(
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
    resolved_mol = data.default_molecule if molecule == "auto" else molecule
    if resolved_mol == "aa" and not data.has_aa:
        resolved_mol = "nt"
    elif resolved_mol == "nt" and not data.has_nt:
        resolved_mol = "aa"

    css_text = (_ASSET_DIR / "viewer.css").read_text(encoding="utf-8")
    js_text = _standalone_js_bundle()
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
        return HtmlMSA(fragment)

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
    return HtmlMSA(full_doc)
