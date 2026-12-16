# `alnview`

Interactive Multiple Sequence Alignment (MSA) viewer powered by a single vanilla JS + CSS core for **marimo / Jupyter (`AnyWidget`)** and **standalone zero-CDN HTML exports**.

## Highlights

- **Single lightweight dependency (`anywidget`), zero CDN requests:** Works offline in dark and light mode across marimo, Jupyter, Quarto, and standalone `.html` files.
- **Interactive toolbar:** Toggle **AA / NT**, **Diff (`·`) / Full**, **Reference** (pinned ref, dynamic Consensus, or click `📌` on any row), **Color palettes** (Zappo, Clustal, Hydrophobicity, Mismatch, Monochrome), **Search/motif filter**, and **Copy FASTA**.
- **Bidirectional marimo reactivity:** Clicking rows or dragging across columns on the ruler/conservation bar syncs `selected_ids` and `selected_cols` back to Python.
- **Zero-Polars loaders:**
  - Duck-typed `MappingBatch` / `MappingIterator` (`cs_long=True`),
  - Aligned FASTA (`.faa`, `.fna`, `.aln`, `.gz`, `.zst`),
  - `minimap2 --cs=long` PAF (`.paf`, `.paf.zst`) with automatic reference reconstruction and allele deduplication,
  - Python dicts/tuples and Polars/Pandas DataFrames (duck-typed), plus built-in NCBI Table 11 & Table 1 codon translation.

## Installation

```bash
uv add alnview
```

## Usage

### In marimo

```python
import marimo as mo
from alnview.widget import MSAWidget

viewer = mo.ui.anywidget(MSAWidget("aligned.fna", genetic_code=11))
viewer
```

In a downstream cell:

```python
viewer.value["selected_ids"]   # e.g. ["allele_001", "allele_003"]
viewer.value["selected_cols"]  # e.g. [108, 117]
```

### Standalone HTML export & alignment loading

```python
from pathlib import Path
from alnview.html import HtmlMSA
from alnview.parser import AlignmentData

alignment = AlignmentData.load("aligned.fna", genetic_code=11)
html_doc = HtmlMSA.render(alignment, palette="zappo", diff_only=True)
Path("msa.html").write_text(html_doc, encoding="utf-8")
```

### Direct `MappingBatch` (`cs_long=True`) — zero Polars

Pass a duck-typed `MappingBatch` (or `MappingIterator` / `PairedMappingBatch`) straight into `MSAWidget` or `HtmlMSA.render` (see `examples/rammappy_cs.py`):

```python
import marimo as mo
import rammappy
from alnview.widget import MSAWidget

index = rammappy.Index.build([(b"ref_cds", ref_bytes)], k=15, w=10)
aligner = rammappy.Aligner(index, preset=rammappy.Preset.Asm20, cs_long=True, threads=4)
batch = aligner.map_batch(contigs)

# 1. Population view: deduplicates identical `cs` strings into ranked `allele_001…` rows with hit counts
mo.ui.anywidget(MSAWidget(batch, genetic_code=11))

# 2. Per-query view: pass `queries=contigs` to show one row per hit labeled by `Record.name` + strand
mo.ui.anywidget(MSAWidget(batch, queries=contigs, genetic_code=11))
```
