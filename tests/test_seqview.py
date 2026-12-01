"""Unit and CLI integration tests for `seqview`."""

import gzip
import importlib.util
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, cast

import polars as pl
import pytest

from seqview import (
    HtmlMSA,
    MSAWidget,
    load_alignment,
    parse_fasta,
    parse_paf_cs,
    parse_rammappy_batch,
    render_msa,
)
from seqview.cli import main as cli_main

SAMPLE_NT_FASTA = """\
>ref_seq
TTGGCTAAATGATAA
>alt_syn
TTGGCTAAGTGATAA
>alt_missense
TTGGCTGAATGATAA
"""

SAMPLE_PAF = "\n".join(
    [
        "s1#ctg1\t5000\t100\t115\t+\ttarget_gene\t15\t0\t15\t15\t15\t60\ttp:A:P\tcs:Z:=GTGGCTAAACGATAA",
        "s2#ctg1\t8000\t200\t215\t+\ttarget_gene\t15\t0\t15\t15\t15\t60\ttp:A:P\tcs:Z:=GTGGCTAAACGATAA",
        "s3#ctg2\t4000\t50\t65\t+\ttarget_gene\t15\t0\t15\t14\t15\t60\ttp:A:P\tcs:Z:=GTGGCT*ag=AACGATAA",
        "s4#ctg9\t3000\t10\t24\t+\ttarget_gene\t15\t0\t15\t14\t15\t60\ttp:A:P\tcs:Z:=GTGGCT-a=AACGATAA",
        "s5#ctg4\t6000\t10\t28\t+\ttarget_gene\t15\t0\t15\t15\t18\t60\ttp:A:P\tcs:Z:=GTGGCT+ttt=AAACGATAA",
    ]
)


@dataclass
class _MockMapping:
    query_id: int
    target_name: bytes
    target_len: int
    target_start: int
    target_end: int
    matches: int
    block_len: int
    strand: int
    is_primary: bool
    cs: bytes | None


class _MockBatch:
    def __init__(self, items: list[_MockMapping]) -> None:
        self._items = items

    def iter_mappings(self) -> Any:
        return iter(self._items)


def test_fasta_nt_translation_table_11_vs_1() -> None:
    """Verify NCBI Table 11 vs Table 1 initiation codon translation on FASTA inputs."""
    pairs = parse_fasta(SAMPLE_NT_FASTA)
    assert len(pairs) == 3

    aln11 = load_alignment(SAMPLE_NT_FASTA, genetic_code=11)
    assert aln11.has_nt and aln11.has_aa
    assert aln11.ref_aa == "MAK**"
    assert aln11.rows[1].aa == "MAK**"
    assert aln11.rows[2].aa == "MAE**"

    gtg_fasta = ">s1\nGTGGCTAAATAA\n>s2\nGTGGCTGAATAA\n"
    assert load_alignment(gtg_fasta, genetic_code=11).ref_aa == "MAK*"
    assert load_alignment(gtg_fasta, genetic_code=1).ref_aa == "VAK*"


def test_paf_cs_long_deduplication_and_zstd(tmp_path: Path) -> None:
    """Verify minimap2 `--cs=long` deduplication, indel MSA expansion, and `.zst`/`.gz` loading."""
    data = parse_paf_cs(SAMPLE_PAF, genetic_code=11)
    assert data.ref_id == "target_gene"
    assert len(data.rows) == 4
    assert data.rows[0].meta == "2"
    assert data.rows[0].variants == "exact"

    assert data.ref_nt is not None
    assert len(data.ref_nt) == 18
    assert all(r.nt is not None and len(r.nt) == 18 for r in data.rows)

    fs_rows = [r for r in data.rows if "fs" in r.badges]
    assert len(fs_rows) == 1

    if sys.version_info >= (3, 14):
        from compression import zstd

        zst_path = tmp_path / "hits.paf.zst"
        zst_path.write_bytes(zstd.compress(SAMPLE_PAF.encode("utf-8")))
        loaded_zst = load_alignment(zst_path)
        assert len(loaded_zst.rows) == 4
        assert loaded_zst.ref_aa == "MAKR*"

    gz_path = tmp_path / "seqs.faa.gz"
    gz_path.write_bytes(gzip.compress(b">a\nMKWVTFISLL\n>b\nMKWVTFLSLL\n"))
    loaded_gz = load_alignment(gz_path)
    assert loaded_gz.has_aa and not loaded_gz.has_nt
    assert loaded_gz.rows[1].aa == "MKWVTFLSLL"


def test_duck_typed_mapping_batch_offline() -> None:
    """Verify zero-dependency duck-typed `MappingBatch` reconstruction in both row modes."""
    batch = _MockBatch(
        [
            _MockMapping(0, b"geneA", 15, 0, 15, 14, 15, 1, True, b"=GTGGCT*ag=AACGATAA"),
            _MockMapping(1, b"geneA", 15, 0, 15, 14, 15, -1, True, b"=GTGGCT*ag=AACGATAA"),
            _MockMapping(2, b"geneA", 15, 0, 15, 15, 18, 1, True, b"=GTGGCT+ttt=AAACGATAA"),
            _MockMapping(3, b"geneA", 15, 0, 15, 14, 15, 1, True, b"=GTGGCT-a=AACGATAA"),
            _MockMapping(4, b"geneA", 15, 0, 15, 10, 15, 1, False, b"=GTGGCTAAACGATAA"),
        ]
    )
    dedup = MSAWidget(batch, genetic_code=11).alignment
    assert dedup.ref_id == "geneA"
    assert len(dedup.rows) == 3  # secondary skipped; q0+q1 collapsed
    assert dedup.rows[0].meta == "2"
    assert dedup.rows[0].variants == "K3E"
    assert any("fs" in r.badges for r in dedup.rows)

    per_query = parse_rammappy_batch(batch, queries=[b"iso1", b"iso2_rev", b"iso3_ins", b"iso4_fs", b"sec"])
    assert [r.id for r in per_query.rows] == ["iso1", "iso2_rev", "iso3_ins", "iso4_fs"]
    assert "(-)" in per_query.rows[1].meta

    no_cs = _MockBatch([_MockMapping(0, b"geneA", 15, 0, 15, 15, 15, 1, True, None)])
    with pytest.raises(ValueError, match="cs_long=True"):
        MSAWidget(no_cs)


def test_live_rammappy_integration_if_installed() -> None:
    """Verify end-to-end `rammappy` `MappingBatch` alignment when `rammappy` is installed."""
    if importlib.util.find_spec("rammappy") is None:
        pytest.skip("rammappy not installed in environment")
    import rammappy  # type: ignore[import-not-found]

    if not hasattr(rammappy, "Preset"):
        pytest.skip("rammappy < 0.2 installed")

    comp = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
    ref_cds = (
        b"ATGAGTGAAGCATTAAAGGTACTGAACAATATTCGTATACTTCGCGCACAGGCTCGTGAA"
        b"ACTGATCTGGAAACGCTGGAAGAGATGCTGGAAAAACTCTCTGTTATCGTGGATGAGCGC"
        b"CGTGAGGAAGAACATGCAGTACTCAAGGAACAAGAACAACGTCAGGCTAAGCTTGAAGCC"
        b"TTCCGCCGGAAACTGTTAGAAGATGGTATCGATCCTGCGGAGCTACTTTCAGCGGTAGGT"
        b"TCCACTAAGCCTAAAACCAAATCGACACGCACTCCACGCCCTGCTAAATATAAATATACA"
        b"GATGATAACGGTAATGAGCAGACTTGGACTGGTCAGGGCCGTACTCCGAAAGCAATAGTG"
        b"GCTGCTATTGAGGCAGGTAAAACACTGGAAGATTTCCAGATTTAA"
    )
    flank = b"CGTACGTAGCTAGCTAGCTGATCGATCGATCGGATCGTAGCTAGCTAG"
    index = rammappy.Index.build([(b"EW045_RS24735", ref_cds)], k=19, w=10)
    aligner = rammappy.Aligner(index, preset=rammappy.Preset.Asm20, cs_long=True)

    snp_cds = bytearray(ref_cds)
    snp_cds[37] = ord("C")  # I13T
    contigs = [
        rammappy.Record(b"s1_fwd", flank + bytes(snp_cds) + flank),
        rammappy.Record(b"s2_rev", (flank + bytes(snp_cds) + flank).translate(comp)[::-1]),
    ]
    batch = aligner.map_batch(contigs)
    aln = MSAWidget(batch, genetic_code=11).alignment
    assert len(aln.rows) == 1
    assert aln.rows[0].meta == "2"
    assert aln.rows[0].variants == "I13T"


def test_polars_dataframe_duck_typing() -> None:
    """Verify duck-typed Polars DataFrame loading with metadata and frameshift badges."""
    df = pl.DataFrame(
        {
            "allele_id": ["allele_001", "allele_002"],
            "aa_msa": ["MSEALK*", "MSEVLK*"],
            "nt_msa": ["ATGAGCGAAGCTTTGAAATAA", "ATGAGCGAAGTTTTGAAATAA"],
            "n_hits": [6938, 459],
            "has_frameshift": [False, True],
        }
    )
    aln = load_alignment(df, ref=("AJ218_ref", "MSEALK*"))
    assert aln.ref_id == "AJ218_ref"
    assert aln.rows[0].meta == "6,938"
    assert aln.rows[1].badges == ["fs"]


def test_anywidget_and_html_export() -> None:
    """Verify `MSAWidget` traitlets, validation, and safe `<script>` escaping in `render_msa`."""
    widget = MSAWidget({"wt</script>": "MSEALK", "mut": "MSEVLK"}, diff_only=True, palette="clustal")
    assert widget.molecule == "aa"
    assert widget.palette == "clustal"
    assert widget.selected_ids == []

    with pytest.raises(ValueError, match="Unsupported palette"):
        MSAWidget({"a": "MSEALK"}, palette=cast(Any, "rainbow"))

    html_out = render_msa({"wt</script>": "MSEALK", "mut": "MSEVLK"}, title="Test MSA")
    assert isinstance(html_out, HtmlMSA)
    assert html_out._repr_html_().startswith("<!DOCTYPE html>")
    assert "</script><script>" not in html_out
    assert "<\\/script>" in html_out
    assert "mountStandalone" in html_out


def test_cli_modes(tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify `-o`, `--no-open`, and interactive TTY browser auto-open in the `seqview` CLI."""
    faa = tmp_path / "input.faa"
    faa.write_text(">ref\nMSEALKVLNN\n>var1\nMSEILKVLNN\n", encoding="utf-8")

    out_html = tmp_path / "out.html"
    cli_main([str(faa), "-o", str(out_html), "--palette", "hydrophobicity"])
    assert out_html.is_file()
    content = out_html.read_text(encoding="utf-8")
    assert "MSEILKVLNN" in content

    cli_main([str(faa), "--no-open"])
    captured = capsys.readouterr()
    assert captured.out.startswith("<!DOCTYPE html>")
    assert captured.err == ""

    opened_urls: list[str] = []
    monkeypatch.setattr("webbrowser.open", lambda url: opened_urls.append(url) or True)
    monkeypatch.setattr("sys.stdout.isatty", lambda: True)
    cli_main([str(faa)])
    tty_cap = capsys.readouterr()
    assert len(opened_urls) == 1
    assert opened_urls[0].startswith("file://")
    assert "Opened interactive MSA" in tty_cap.err
