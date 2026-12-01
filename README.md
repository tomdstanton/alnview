# `seqview`

Interactive Multiple Sequence Alignment (MSA) viewer powered by a single vanilla JS + CSS core for **marimo / Jupyter (`AnyWidget`)** and **standalone browser HTML (`seqview` CLI)**.

## Highlights

- **Single lightweight dependency (`anywidget`), zero CDN requests:** Works offline in dark and light mode across marimo, Jupyter, Quarto, and standalone `.html` files; CLI startup imports only the Python standard library.
- **Interactive toolbar:** Toggle **AA / NT**, **Diff (`·`) / Full**, **Reference** (pinned ref, dynamic Consensus, or click `📌` on any row), **Color palettes** (Zappo, Clustal, Hydrophobicity, Mismatch, Monochrome), **Search/motif filter**, and **Copy FASTA**.
- **Bidirectional marimo reactivity:** Clicking rows or dragging across columns on the ruler/conservation bar syncs `selected_ids` and `selected_cols` back to Python.
- **Bioinformatics-ready loaders (no Polars required):**
  - **`rammappy` `MappingBatch` / `MappingIterator`** (`cs_long=True`, duck-typed with zero hard dependency),
  - Aligned FASTA (`.faa`, `.fna`, `.aln`, `.gz`, `.zst`, `stdin`),
  - `minimap2 --cs=long` PAF (`.paf`, `.paf.zst`) with automatic reference reconstruction and allele deduplication,
  - Python dicts/tuples and Polars/Pandas DataFrames (duck-typed), plus built-in NCBI Table 11 & Table 1 codon translation.

## Usage

### In marimo

```python
import marimo as mo
from seqview import MSAWidget

viewer = mo.ui.anywidget(MSAWidget("aligned.fna", genetic_code=11))
viewer
```

In a downstream cell:

```python
viewer.value["selected_ids"]   # e.g. ["allele_001", "allele_003"]
viewer.value["selected_cols"]  # e.g. [108, 117]
```

### Direct `rammappy` `MappingBatch` (`cs_long=True`) — zero Polars

Pass a `rammappy` `MappingBatch` (or `MappingIterator` / `PairedMappingBatch`) straight into `MSAWidget` or `render_msa` (see [`examples/rammappy_cs.py`](examples/rammappy_cs.py)):

```python
import marimo as mo
import rammappy
from seqview import MSAWidget

index = rammappy.Index.build([(b"ref_cds", ref_bytes)], k=15, w=10)
aligner = rammappy.Aligner(index, preset=rammappy.Preset.Asm20, cs_long=True, threads=4)
batch = aligner.map_batch(contigs)

# 1. Population view: deduplicates identical `cs` strings into ranked `allele_001…` rows with hit counts
mo.ui.anywidget(MSAWidget(batch, genetic_code=11))

# 2. Per-query view: pass `queries=contigs` to show one row per hit labeled by `Record.name` + strand
mo.ui.anywidget(MSAWidget(batch, queries=contigs, genetic_code=11))
```

### From the terminal

```bash
# Auto-opens interactive MSA in your default browser when run in a terminal TTY
seqview aligned.faa

# Reconstruct NT + AA MSA directly from compressed minimap2 --cs=long PAF
seqview hfp_hits.paf.zst

# Write self-contained HTML via stdout redirection or -o
seqview aligned.faa > msa.html
seqview aligned.faa -o msa.html
```
