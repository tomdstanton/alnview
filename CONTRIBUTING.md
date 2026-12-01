# Contributing to `seqview`

Contributions, bug reports, and feature suggestions are welcome at <https://github.com/tomdstanton/seqview/issues>.

## Local Development Setup

```bash
git clone https://github.com/tomdstanton/seqview.git
cd seqview
uv sync --dev
uv run prek install
```

## Verification Checks

Before opening a pull request, ensure formatting, linting, type-checking, docs, and tests pass:

```bash
uv run ruff format --check src/
uv run ruff check src/
uv run ty check src/
uv run zensical build --strict
uv run pytest
```
