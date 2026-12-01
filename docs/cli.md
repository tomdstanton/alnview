# CLI Usage

The `alnview` command renders aligned FASTA (`.faa`, `.fna`, `.aln`, `.gz`, `.zst`) or `minimap2 --cs=long` PAF (`.paf`, `.paf.zst`) files into self-contained, zero-CDN HTML documents using the exact same interactive engine as `MSAWidget`.

```bash
# Auto-opens interactive MSA in your default browser when run in an interactive TTY
alnview aligned.faa

# Reconstruct NT + AA MSA directly from compressed minimap2 --cs=long PAF
alnview hfp_hits.paf.zst

# Write self-contained HTML via stdout redirection or -o
alnview aligned.faa > msa.html
alnview aligned.faa -o msa.html --palette clustal --genetic-code 11
```

## Options

| Flag | Default | Description |
| :--- | :--- | :--- |
| `INPUT` | *(required)* | Aligned FASTA, `minimap2 --cs=long` PAF (`.gz` / `.zst` supported), or `-` for `stdin`. |
| `-o`, `--output` | `None` | Write self-contained HTML to path (`-` for `stdout`). |
| `-b`, `--open` / `--no-open` | `True` | Auto-open in your default browser in an interactive TTY (`--no-open` prints to `stdout`). |
| `-r`, `--ref` | `None` | Reference sequence ID, `'consensus'`, or path to reference FASTA. |
| `-m`, `--molecule` | `'auto'` | Initial sequence track (`auto`, `aa`, `nt`). |
| `-g`, `--genetic-code` | `11` | NCBI translation table (`11` bacterial/plastid, `1` standard). |
| `--translate-nt` / `--no-translate-nt` | `True` | Translate codon-aligned nucleotide alignments in-frame. |
| `--diff-only` / `--no-diff-only` | `True` | Start in match-dot (`·`) difference mode. |
| `-p`, `--palette` | `'zappo'` | Residue color scheme (`zappo`, `clustal`, `hydrophobicity`, `mismatch`, `none`). |
| `--max-height` | `720` | Maximum scrollable viewport height in pixels. |
| `-t`, `--title` | `''` | Optional heading displayed above standalone HTML output. |
