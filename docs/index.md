---
title: Home
description: Interactive MSA viewer for marimo (AnyWidget) and the terminal
author: Tom Stanton
icon: lucide/home
hide:
  - title
---

<div align="center">
  <h1>alnview</h1>
  <p>Interactive Multiple Sequence Alignment viewer for <strong>marimo / Jupyter (AnyWidget)</strong> and the <strong>terminal</strong></p>
  <a href="https://pypi.org/project/alnview/">
    <img src="https://img.shields.io/pypi/v/alnview.svg?logo=PyPI" alt="PyPI">
  </a>&nbsp;
  <a href="https://pypi.org/project/alnview/">
    <img src="https://img.shields.io/pypi/pyversions/alnview" alt="Python Version">
  </a>&nbsp;
  <a href="https://github.com/astral-sh/ruff">
    <img src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json" alt="ruff">
  </a>&nbsp;
  <a href="https://github.com/astral-sh/ty">
    <img src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ty/main/assets/badge/v0.json" alt="ty">
  </a>
</div>

---

## Quickstart

### 1. Install `alnview`

=== "uv"

    ```bash
    uv add alnview
    ```

=== "uvx (one-off CLI)"

    ```bash
    uvx alnview aligned.faa
    ```

=== "pip"

    ```bash
    pip install alnview
    ```

### 2. Interactive `AnyWidget` in marimo

```python
import marimo as mo
from alnview import MSAWidget

viewer = mo.ui.anywidget(MSAWidget("aligned.fna", genetic_code=11))
viewer
```

In a downstream cell, read live row and column selections synced from the browser:

```python
viewer.value["selected_ids"]   # e.g. ["allele_001", "allele_003"]
viewer.value["selected_cols"]  # e.g. [108, 117]
```

### 3. Direct `rammappy` `MappingBatch` (`cs_long=True`) — Zero Polars

`alnview` duck-types `rammappy` `MappingBatch`, `PairedMappingBatch`, and `MappingIterator` objects directly without requiring `polars` or intermediate PAF files:

```python
import marimo as mo
import rammappy
from alnview import MSAWidget

index = rammappy.Index.build([(b"EW045_RS24735", ref_bytes)], k=19, w=10)
aligner = rammappy.Aligner(index, preset=rammappy.Preset.Asm20, cs_long=True, threads=4)
batch = aligner.map_batch(contigs)

# Population view: deduplicates identical `cs` strings into ranked `allele_001…` rows
mo.ui.anywidget(MSAWidget(batch, genetic_code=11))

# Per-query view: pass `queries=contigs` to label each hit by `Record.name` + strand
mo.ui.anywidget(MSAWidget(batch, queries=contigs, genetic_code=11))
```
