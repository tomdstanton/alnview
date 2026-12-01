# Changelog

## 0.1.0

- Initial release of `alnview`:
  - Unified vanilla JS + dark/light CSS MSA engine powering both `MSAWidget` (`AnyWidget`) in marimo/Jupyter and standalone `.html` files via the `alnview` CLI.
  - Built-in loaders for aligned FASTA (`.faa`, `.fna`, `.aln`, `.gz`, `.zst`), `minimap2 --cs=long` PAF (`.paf`, `.paf.zst`), `rammappy` `MappingBatch` / `MappingIterator`, Python dicts/tuples, and Polars/Pandas DataFrames.
  - In-frame NCBI Table `11` and Table `1` translation, interactive **AA / NT** & **Diff (`·`) / Full** toggles, dynamic reference pinning & consensus switching, conservation sparkbar, search/motif filtering, **Copy FASTA**, and synced `selected_ids` / `selected_cols` selection in marimo.
