"""Zero-dependency stdlib `argparse` CLI for previewing FASTA and minimap2 `--cs=long` PAF alignments."""

import argparse
import sys
import tempfile
import webbrowser
from collections.abc import Sequence
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import cast

from alnview.html import render_msa
from alnview.parser import GeneticCode


def build_parser() -> argparse.ArgumentParser:
    """Construct the `alnview` command-line argument parser.

    Returns:
        argparse.ArgumentParser: Configured CLI parser instance.
    """
    try:
        pkg_ver = version("alnview")
    except PackageNotFoundError:
        pkg_ver = "0.1.0"

    parser = argparse.ArgumentParser(
        prog="alnview",
        description="Render an interactive Multiple Sequence Alignment to HTML or open it in your browser.",
    )
    parser.add_argument("-v", "--version", action="version", version=f"%(prog)s {pkg_ver}")
    parser.add_argument(
        "alignment",
        metavar="INPUT",
        help="Aligned FASTA (.faa/.fna/.aln/.gz/.zst), minimap2 PAF (--cs=long, .paf/.paf.zst), or '-' for stdin.",
    )

    out_grp = parser.add_argument_group("Output")
    out_grp.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write self-contained HTML to file ('-' for stdout).",
    )
    out_grp.add_argument(
        "-b",
        "--open",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Auto-open HTML in your default browser in an interactive TTY (--no-open writes to stdout).",
    )

    bio_grp = parser.add_argument_group("Biology")
    bio_grp.add_argument(
        "-r",
        "--ref",
        default=None,
        help="Reference sequence ID, 'consensus', or path to reference FASTA.",
    )
    bio_grp.add_argument(
        "-m",
        "--molecule",
        choices=["auto", "aa", "nt"],
        default="auto",
        help="Initial sequence track.",
    )
    bio_grp.add_argument(
        "-g",
        "--genetic-code",
        type=int,
        choices=[1, 11],
        default=11,
        help="NCBI genetic code for nucleotide translation (11 = bacterial, 1 = standard).",
    )
    bio_grp.add_argument(
        "--translate-nt",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Translate codon-aligned nucleotide inputs in-frame so AA/NT can be toggled.",
    )

    disp_grp = parser.add_argument_group("Display")
    disp_grp.add_argument(
        "--diff-only",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Start in match-dot ('·') difference view relative to the active reference.",
    )
    disp_grp.add_argument(
        "-p",
        "--palette",
        choices=["zappo", "clustal", "hydrophobicity", "mismatch", "none"],
        default="zappo",
        help="Initial residue color palette.",
    )
    disp_grp.add_argument("--max-height", type=int, default=720, help="Maximum scrollable viewport height in pixels.")
    disp_grp.add_argument("-t", "--title", default="", help="Optional heading displayed above the alignment.")
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """Execute the `alnview` console-script entry point.

    Args:
        argv: Optional list of CLI tokens (defaults to `sys.argv[1:]`).
    """
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        html_doc = render_msa(
            args.alignment,
            ref=args.ref,
            molecule=args.molecule,
            diff_only=args.diff_only,
            palette=args.palette,
            genetic_code=cast(GeneticCode, args.genetic_code),
            translate_nt=args.translate_nt,
            max_height=args.max_height,
            title=args.title,
            standalone=True,
        )
    except (FileNotFoundError, ValueError) as exc:
        parser.exit(status=1, message=f"alnview: error: {exc}\n")

    if args.output is not None and str(args.output) == "-":
        sys.stdout.write(html_doc)
        return

    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(html_doc, encoding="utf-8")
        return

    if args.open and sys.stdout.isatty():
        stem = "stdin" if args.alignment == "-" else Path(args.alignment).stem.split(".")[0]
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            prefix=f"alnview-{stem}-",
            suffix=".html",
            delete=False,
        ) as tmp:
            tmp.write(html_doc)
            tmp_path = Path(tmp.name)
        webbrowser.open(tmp_path.resolve().as_uri())
        sys.stderr.write(f"Opened interactive MSA -> {tmp_path.resolve().as_uri()}\n")
        return

    sys.stdout.write(html_doc)


if __name__ == "__main__":
    main()
