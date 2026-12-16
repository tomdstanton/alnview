# Changelog

All notable changes to `alnview` will be documented in this file.

## [Unreleased]

- Migrated to the Python `3.14+` `python-template` stack (`hatch-vcs`, `ruff`, `ty`, `prek`, `ast-grep` architecture enforcement, `zensical` + `api-autonav` + `llmstxt` docs, `justfile`, and GitHub Actions CI/Docs/Release workflows).
- Refactored `src/alnview/` to 100% class-encapsulated modules (`AlignmentData`, `SeqRecord`, `HtmlMSA`, `MSAWidget`) with a `0`-byte `__init__.py` and removed the CLI.
- Standardized licensing to `GPL-3.0-only`.

## 0.1.0

- Initial release of `alnview` with `MSAWidget`, standalone HTML export, FASTA/PAF/`MappingBatch`/DataFrame loaders, and NCBI Table 11 / Table 1 codon translation.
