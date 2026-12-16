r"""Sequence alignment parsers (FASTA, DataFrame, dicts, PAF, MappingBatch) and NCBI codon translation."""

import gzip
import itertools
import re
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from compression import zstd
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, ClassVar, Literal, final

type GeneticCode = Literal[1, 11]
type MoleculeMode = Literal["auto", "aa", "nt"]
type PaletteName = Literal["zappo", "clustal", "hydrophobicity", "mismatch", "none"]


@final
@dataclass(slots=True)
class SeqRecord:
    r"""Single aligned sequence entry with optional amino-acid/nucleotide tracks and annotations.

    Attributes:
        id: Sequence or allele identifier.
        aa: Optional aligned amino-acid sequence.
        nt: Optional aligned nucleotide sequence.
        meta: Optional count or auxiliary metadata label.
        badges: Short status badges such as `"fs"` or `"stop"`.
        variants: Human-readable summary of variant differences.
    """

    id: str
    aa: str | None = None
    nt: str | None = None
    meta: str = ""
    badges: list[str] = field(default_factory=list)
    variants: str = ""

    def to_dict(self) -> dict[str, Any]:
        r"""Serialize this sequence record into a JSON-compatible dictionary.

        Returns:
            Dictionary matching the frontend sequence row schema.
        """
        return {
            "id": self.id,
            "aa": self.aa,
            "nt": self.nt,
            "meta": self.meta,
            "badges": list(self.badges),
            "variants": self.variants,
        }


@final
@dataclass(slots=True)
class AlignmentData:
    r"""Normalized alignment payload consumed by `MSAWidget` and standalone HTML export.

    Attributes:
        rows: Ordered sequence records in the alignment.
        ref_id: Identifier of the pinned reference sequence.
        ref_aa: Optional aligned reference amino-acid sequence.
        ref_nt: Optional aligned reference nucleotide sequence.
        meta_label: Column header label for row metadata values.
        title: Optional heading displayed above the alignment.
        genetic_code: NCBI translation table (`11` bacterial/plastid or `1` standard).
    """

    VALID_PALETTES: ClassVar[frozenset[str]] = frozenset({"zappo", "clustal", "hydrophobicity", "mismatch", "none"})
    VALID_MOLECULES: ClassVar[frozenset[str]] = frozenset({"auto", "aa", "nt"})

    # Standard (Table 1) and Bacterial/Archaeal/Plant Plastid (Table 11) codon tables share sense/stop assignments;
    # they differ in alternative initiation codons (Table 11: TTG, CTG, ATT, ATC, ATA, ATG, GTG -> M at start).
    # fmt: off
    CODON_TABLE: ClassVar[dict[str, str]] = {
        "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
        "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
        "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
        "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
        "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
        "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
        "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
        "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
        "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
        "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
        "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
        "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
        "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
        "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
        "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    }
    # fmt: on

    START_CODONS: ClassVar[dict[int, frozenset[str]]] = {
        1: frozenset({"ATG", "TTG", "CTG"}),
        11: frozenset({"TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"}),
    }

    _CS_LONG_TOKEN_RE: ClassVar[re.Pattern[str]] = re.compile(r"(=[ACGTNacgtn]+|\*[acgtn]{2}|\+[acgtn]+|-[acgtn]+)")
    _CS_ANY_TOKEN_RE: ClassVar[re.Pattern[str]] = re.compile(
        r"(:[0-9]+|=[ACGTNacgtn]+|\*[acgtn]{2}|\+[acgtn]+|-[acgtn]+)"
    )
    _PAF_CS_RE: ClassVar[re.Pattern[str]] = re.compile(r"(?:^|\t)cs:Z:([^\t]+)")

    rows: list[SeqRecord]
    ref_id: str
    ref_aa: str | None = None
    ref_nt: str | None = None
    meta_label: str = ""
    title: str = ""
    genetic_code: GeneticCode = 11

    @property
    def has_aa(self) -> bool:
        r"""Whether every row and the reference carry an amino-acid sequence."""
        return self.ref_aa is not None and all(r.aa is not None for r in self.rows)

    @property
    def has_nt(self) -> bool:
        r"""Whether every row and the reference carry a nucleotide sequence."""
        return self.ref_nt is not None and all(r.nt is not None for r in self.rows)

    @property
    def default_molecule(self) -> Literal["aa", "nt"]:
        r"""Preferred default molecule track (`'aa'` if available, else `'nt'`)."""
        return "aa" if self.has_aa else "nt"

    def resolve_molecule(self, molecule: MoleculeMode = "auto") -> Literal["aa", "nt"]:
        r"""Resolve the active display track against available amino-acid and nucleotide data.

        Args:
            molecule: Requested sequence track (`"auto"`, `"aa"`, or `"nt"`).

        Returns:
            Concrete sequence track (`"aa"` or `"nt"`).
        """
        resolved = self.default_molecule if molecule == "auto" else molecule
        if resolved == "aa" and not self.has_aa:
            return "nt"
        if resolved == "nt" and not self.has_nt:
            return "aa"
        return resolved

    def to_payload(self) -> dict[str, Any]:
        r"""Serialize the normalized alignment into the frontend JSON state payload.

        Returns:
            JSON-serializable viewer payload dictionary.
        """
        return {
            "title": self.title,
            "refId": self.ref_id,
            "refAa": self.ref_aa,
            "refNt": self.ref_nt,
            "metaLabel": self.meta_label,
            "geneticCode": self.genetic_code,
            "rows": [r.to_dict() for r in self.rows],
        }

    @classmethod
    def translate_codon(cls, codon: str, *, genetic_code: GeneticCode = 11, is_init: bool = False) -> str:
        r"""Translate a 3-base DNA/RNA codon under NCBI Table 1 or Table 11.

        Args:
            codon: Three-character nucleotide codon.
            genetic_code: NCBI translation table (`11` bacterial/plastid or `1` standard).
            is_init: Whether the codon is at the translation initiation position.

        Returns:
            Single-letter amino-acid symbol, `"-"`, `"*"`, or `"X"`.
        """
        c = codon.upper().replace("U", "T")
        if len(c) != 3 or c == "---":
            return "-"
        if "-" in c:
            return "X"
        if is_init and c in cls.START_CODONS.get(genetic_code, cls.START_CODONS[11]):
            return "M"
        return cls.CODON_TABLE.get(c, "X")

    @classmethod
    def translate_gapped_nt(cls, nt_seq: str, *, genetic_code: GeneticCode = 11) -> str:
        r"""Translate a codon-aligned nucleotide string (`len % 3 == 0`) into an aligned amino-acid string.

        Args:
            nt_seq: Gapped codon-aligned nucleotide sequence.
            genetic_code: NCBI translation table (`11` bacterial/plastid or `1` standard).

        Returns:
            Translated amino-acid alignment string.
        """
        n_codons = len(nt_seq) // 3
        first_ungapped = next((c for c in range(n_codons) if nt_seq[3 * c : 3 * c + 3] != "---"), -1)
        return "".join(
            cls.translate_codon(
                nt_seq[3 * c : 3 * c + 3],
                genetic_code=genetic_code,
                is_init=(c == 0 and first_ungapped == 0),
            )
            for c in range(n_codons)
        )

    @staticmethod
    def parse_fasta(text: str) -> list[tuple[str, str]]:
        r"""Parse FASTA records into `(record_id, sequence)` tuples.

        Args:
            text: Raw FASTA-formatted text.

        Returns:
            Ordered list of `(record_id, sequence)` tuples.

        Raises:
            ValueError: If no FASTA records are found in `text`.
        """
        records: list[tuple[str, str]] = []
        cur_id: str | None = None
        chunks: list[str] = []
        for raw_line in text.splitlines():
            line = raw_line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, "".join(chunks)))
                header = line[1:].strip()
                cur_id = header.split()[0] if header else f"seq_{len(records) + 1}"
                chunks = []
            else:
                chunks.append(re.sub(r"\s+", "", line))
        if cur_id is not None:
            records.append((cur_id, "".join(chunks)))
        if not records:
            raise ValueError("No FASTA records found in input.")
        return records

    @classmethod
    def from_paf_cs(
        cls,
        text: str,
        *,
        ref_seq: str | None = None,
        ref_id: str | None = None,
        genetic_code: GeneticCode = 11,
        title: str = "",
    ) -> AlignmentData:
        r"""Deduplicate minimap2 `--cs=long` PAF alignments and reconstruct NT + AA MSAs.

        Args:
            text: Raw PAF text containing `cs:Z:` alignment tags.
            ref_seq: Optional reference nucleotide sequence required for short `:N` tags.
            ref_id: Optional override for the reference identifier.
            genetic_code: NCBI translation table (`11` bacterial/plastid or `1` standard).
            title: Optional heading stored on the returned alignment.

        Returns:
            Normalized `AlignmentData` with deduplicated allele rows.

        Raises:
            ValueError: If no valid `cs:Z:` PAF records exist or short `cs` tags lack `ref_seq`.
        """
        groups: dict[tuple[int, int, int, str], dict[str, Any]] = {}
        inferred_tname = "reference"

        for raw_line in text.splitlines():
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 13:
                continue
            qname = cols[0]
            tname = cols[5]
            inferred_tname = tname
            tlen = int(cols[6])
            tstart = int(cols[7])
            tend = int(cols[8])
            nmatch = int(cols[9])
            alen = max(int(cols[10]), 1)

            cs_match = cls._PAF_CS_RE.search("\t".join(cols[12:]))
            if cs_match is None:
                continue
            cs_str = cs_match.group(1)
            if ":" in cs_str and ref_seq is None:
                raise ValueError(
                    "Short numeric `cs` tags (e.g. `:42`) do not contain reference bases; "
                    "run minimap2 with `--cs=long` or supply a reference sequence."
                )

            key = (tstart, tend, tlen, cs_str)
            sample = qname.split("#", 1)[0] if "#" in qname else qname
            bucket = groups.get(key)
            if bucket is None:
                groups[key] = {
                    "tstart": tstart,
                    "tend": tend,
                    "tlen": tlen,
                    "cs": cs_str,
                    "n_hits": 1,
                    "samples": {sample},
                    "pct_id": round(nmatch / alen * 100, 2),
                }
            else:
                bucket["n_hits"] += 1
                bucket["samples"].add(sample)

        if not groups:
            raise ValueError("No valid PAF alignments containing a `cs:Z:` tag were found.")

        sorted_alleles = sorted(
            groups.values(),
            key=lambda d: (d["n_hits"], d["tend"] - d["tstart"], d["pct_id"]),
            reverse=True,
        )
        width_digits = max(3, len(str(len(sorted_alleles))))
        for idx, item in enumerate(sorted_alleles, start=1):
            item["row_id"] = f"allele_{idx:0{width_digits}d}"
            item["meta"] = f"{item['n_hits']:,}"

        return cls._reconstruct_cs_msa(
            sorted_alleles,
            tlen=int(sorted_alleles[0]["tlen"]),
            inferred_tname=inferred_tname,
            ref_seq=ref_seq,
            ref_id=ref_id,
            genetic_code=genetic_code,
            meta_label="hits",
            title=title or f"PAF MSA ({inferred_tname})",
        )

    @classmethod
    def from_mapping_batch(
        cls,
        batch: Any,
        *,
        queries: Sequence[Any] | None = None,
        deduplicate: bool | None = None,
        primary_only: bool = True,
        target: bytes | str | None = None,
        ref: Any = None,
        genetic_code: GeneticCode = 11,
        title: str = "",
    ) -> AlignmentData:
        r"""Reconstruct NT + AA MSAs directly from a duck-typed `MappingBatch` or `MappingIterator`.

        Args:
            batch: Duck-typed mapping batch, paired batch, iterator, or sequence of mappings with `cs` tags.
            queries: Optional query records or names used to label per-hit rows.
            deduplicate: Collapse identical `cs` alleles (`True` by default when `queries` is `None`).
            primary_only: Exclude secondary alignments when `True`.
            target: Optional target sequence name filter for multi-target batches.
            ref: Optional reference sequence (`str`, `bytes`, `(name, seq)`, `Path`, or record object).
            genetic_code: NCBI translation table (`11` bacterial/plastid or `1` standard).
            title: Optional heading stored on the returned alignment.

        Returns:
            Normalized `AlignmentData` reconstructed from the mapping `cs` tags.

        Raises:
            ValueError: If mappings lack `cs` tags, match no targets, or contain no alignments.
        """
        mappings_iter: Iterable[Any]
        if hasattr(batch, "iter_mappings"):
            mappings_iter = batch.iter_mappings()
        elif hasattr(batch, "read1") and hasattr(batch, "read2"):
            mappings_iter = itertools.chain(batch.read1.iter_mappings(), batch.read2.iter_mappings())
        else:
            mappings_iter = batch

        ref_id_arg, ref_seq_arg = cls._unpack_ref_arg(ref)
        target_filter = cls._to_str(target) if target is not None else None
        query_names = cls._extract_query_names(queries)
        effective_dedup = (queries is None) if deduplicate is None else deduplicate

        seen_any_mapping = False
        raw_hits: list[dict[str, Any]] = []
        for m in mappings_iter:
            if primary_only and not bool(getattr(m, "is_primary", True)):
                continue
            seen_any_mapping = True
            tname = cls._to_str(m.target_name)
            if target_filter is not None and tname != target_filter:
                continue
            raw_cs = m.cs
            if raw_cs is None:
                continue
            cs_str = cls._to_str(raw_cs).removeprefix("cs:Z:")
            if ":" in cs_str and ref_seq_arg is None:
                raise ValueError(
                    "Short numeric `cs` tags (e.g. `:42`) do not contain reference bases; "
                    "construct `Aligner(..., cs_long=True)` or pass `ref=`."
                )
            qid = int(getattr(m, "query_id", len(raw_hits)))
            qlabel = query_names[qid] if (query_names is not None and 0 <= qid < len(query_names)) else f"query_{qid}"
            nmatch = int(getattr(m, "matches", 0))
            blen = max(int(getattr(m, "block_len", 1)), 1)
            strand_val = int(getattr(m, "strand", 1))
            raw_hits.append(
                {
                    "qlabel": qlabel,
                    "tname": tname,
                    "tlen": int(m.target_len),
                    "tstart": int(m.target_start),
                    "tend": int(m.target_end),
                    "cs": cs_str,
                    "pct_id": round(nmatch / blen * 100, 2),
                    "strand": "+" if strand_val >= 0 else "-",
                }
            )

        if not raw_hits:
            if seen_any_mapping and target_filter is None:
                raise ValueError(
                    "Mappings do not contain `cs` tags; construct `Aligner(..., cs_long=True)` "
                    "(or `do_cs=True` together with `ref=`)."
                )
            if target_filter is not None:
                raise ValueError(f"No primary alignments with `cs` tags matched target {target_filter!r}.")
            raise ValueError("MappingBatch contains no alignments to display.")

        chosen_target = target_filter or Counter(h["tname"] for h in raw_hits).most_common(1)[0][0]
        target_hits = [h for h in raw_hits if h["tname"] == chosen_target]
        tlen = int(target_hits[0]["tlen"])

        if effective_dedup:
            groups: dict[tuple[int, int, int, str], dict[str, Any]] = {}
            for h in target_hits:
                key = (h["tstart"], h["tend"], h["tlen"], h["cs"])
                bucket = groups.get(key)
                if bucket is None:
                    groups[key] = {
                        "tstart": h["tstart"],
                        "tend": h["tend"],
                        "tlen": h["tlen"],
                        "cs": h["cs"],
                        "n_hits": 1,
                        "pct_id": h["pct_id"],
                    }
                else:
                    bucket["n_hits"] += 1

            entries = sorted(
                groups.values(),
                key=lambda d: (d["n_hits"], d["tend"] - d["tstart"], d["pct_id"]),
                reverse=True,
            )
            width_digits = max(3, len(str(len(entries))))
            for idx, item in enumerate(entries, start=1):
                item["row_id"] = f"allele_{idx:0{width_digits}d}"
                item["meta"] = f"{item['n_hits']:,}"
            meta_label = "hits"
        else:
            counts_by_label = Counter(h["qlabel"] for h in target_hits)
            seen_by_label: Counter[str] = Counter()
            entries = []
            for h in target_hits:
                base = h["qlabel"]
                seen_by_label[base] += 1
                row_id = f"{base} #{seen_by_label[base]}" if counts_by_label[base] > 1 else base
                entries.append(
                    {
                        "row_id": row_id,
                        "tstart": h["tstart"],
                        "tend": h["tend"],
                        "tlen": h["tlen"],
                        "cs": h["cs"],
                        "meta": f"{h['pct_id']:.1f}% ({h['strand']})",
                    }
                )
            meta_label = "id (strand)"

        return cls._reconstruct_cs_msa(
            entries,
            tlen=tlen,
            inferred_tname=chosen_target,
            ref_seq=ref_seq_arg,
            ref_id=ref_id_arg,
            genetic_code=genetic_code,
            meta_label=meta_label,
            title=title or f"Mapping MSA ({chosen_target})",
        )

    @classmethod
    def load(
        cls,
        source: AlignmentData | Path | str | Mapping[str, str] | Sequence[tuple[str, str]] | Any,
        *,
        ref: Any = None,
        molecule: MoleculeMode = "auto",
        genetic_code: GeneticCode = 11,
        translate_nt: bool = True,
        queries: Sequence[Any] | None = None,
        deduplicate: bool | None = None,
        primary_only: bool = True,
        target: bytes | str | None = None,
        id_col: str = "id",
        seq_col: str = "seq",
        aa_col: str | None = None,
        nt_col: str | None = None,
        meta_col: str | None = None,
        badges_col: str | None = None,
        title: str = "",
    ) -> AlignmentData:
        r"""Load an alignment from FASTA, PAF (`--cs=long`), `MappingBatch`, dicts, or DataFrames.

        Args:
            source: Input alignment (`AlignmentData`, FASTA path/text, PAF path/text,
                `MappingBatch`/`MappingIterator`, dict, `(id, seq)` pairs, or DataFrame).
            ref: Optional reference sequence (`str`, `bytes`, `(name, seq)`, `Path`, or record).
            molecule: Sequence track hint (`"auto"`, `"aa"`, or `"nt"`).
            genetic_code: NCBI translation table (`11` bacterial/plastid or `1` standard).
            translate_nt: Automatically translate codon-aligned nucleotide alignments in-frame.
            queries: Optional query records/names used to label per-hit `MappingBatch` rows.
            deduplicate: Collapse identical `cs` alleles (`True` by default when `queries` is `None`).
            primary_only: Exclude secondary alignments when loading a `MappingBatch`.
            target: Optional target sequence name filter for multi-contig `MappingBatch` inputs.
            id_col: Sequence identifier column name for DataFrame inputs.
            seq_col: Fallback sequence column name for DataFrame inputs.
            aa_col: Explicit amino-acid MSA column name for DataFrame inputs.
            nt_col: Explicit nucleotide MSA column name for DataFrame inputs.
            meta_col: Optional count/metadata column name for DataFrame inputs.
            badges_col: Optional badge column name for DataFrame inputs.
            title: Optional heading string stored in alignment metadata.

        Returns:
            Normalized `AlignmentData` instance.

        Raises:
            FileNotFoundError: If a path-like string does not point to an existing file.
            ValueError: If the input contains no valid sequences or required columns are missing.
        """
        if isinstance(source, AlignmentData):
            return source

        if cls._is_mapping_source(source):
            return cls.from_mapping_batch(
                source,
                queries=queries,
                deduplicate=deduplicate,
                primary_only=primary_only,
                target=target,
                ref=ref,
                genetic_code=genetic_code,
                title=title,
            )

        if isinstance(source, (Path, str)):
            src_str = str(source)
            path_candidate = None if ("\n" in src_str or src_str.lstrip().startswith(">")) else Path(src_str)

            if path_candidate is not None and path_candidate.is_file():
                raw_text = cls._read_text(path_candidate)
                inferred_title = title or path_candidate.name
                is_paf_name = ".paf" in path_candidate.suffixes
                if is_paf_name or cls._looks_like_paf(raw_text):
                    ref_id_arg, ref_seq_arg = cls._unpack_ref_arg(ref)
                    return cls.from_paf_cs(
                        raw_text,
                        ref_seq=ref_seq_arg,
                        ref_id=ref_id_arg,
                        genetic_code=genetic_code,
                        title=inferred_title,
                    )
                return cls._from_simple_pairs(
                    cls.parse_fasta(raw_text),
                    ref=ref,
                    molecule=molecule,
                    genetic_code=genetic_code,
                    translate_nt=translate_nt,
                    title=inferred_title,
                )

            if "\n" in src_str or src_str.lstrip().startswith(">"):
                if cls._looks_like_paf(src_str):
                    ref_id_arg, ref_seq_arg = cls._unpack_ref_arg(ref)
                    return cls.from_paf_cs(
                        src_str,
                        ref_seq=ref_seq_arg,
                        ref_id=ref_id_arg,
                        genetic_code=genetic_code,
                        title=title or "PAF alignment",
                    )
                return cls._from_simple_pairs(
                    cls.parse_fasta(src_str),
                    ref=ref,
                    molecule=molecule,
                    genetic_code=genetic_code,
                    translate_nt=translate_nt,
                    title=title or "FASTA alignment",
                )
            raise FileNotFoundError(f"Alignment file not found: {src_str!r}")

        if isinstance(source, Mapping):
            return cls._from_simple_pairs(
                [(cls._to_str(k), cls._to_str(s)) for k, s in source.items()],
                ref=ref,
                molecule=molecule,
                genetic_code=genetic_code,
                translate_nt=translate_nt,
                title=title,
            )

        df_any: Any = source
        dict_rows: list[dict[str, Any]] | None = None
        if callable(getattr(df_any, "iter_rows", None)) and hasattr(df_any, "columns"):
            dict_rows = list(df_any.iter_rows(named=True))
        elif callable(getattr(df_any, "to_dict", None)) and hasattr(df_any, "columns"):
            dict_rows = list(df_any.to_dict(orient="records"))

        if dict_rows is not None:
            return cls._from_dataframe_rows(
                dict_rows,
                columns=list(df_any.columns),
                ref=ref,
                molecule=molecule,
                genetic_code=genetic_code,
                translate_nt=translate_nt,
                id_col=id_col,
                seq_col=seq_col,
                aa_col=aa_col,
                nt_col=nt_col,
                meta_col=meta_col,
                badges_col=badges_col,
                title=title,
            )

        return cls._from_simple_pairs(
            [(cls._to_str(k), cls._to_str(s)) for k, s in source],
            ref=ref,
            molecule=molecule,
            genetic_code=genetic_code,
            translate_nt=translate_nt,
            title=title,
        )

    @staticmethod
    def _read_text(path: Path) -> str:
        raw = path.read_bytes()
        if path.suffix == ".gz" or raw[:2] == b"\x1f\x8b":
            return gzip.decompress(raw).decode("utf-8", errors="replace")
        if path.suffix == ".zst" or raw[:4] == b"\x28\xb5\x2f\xfd":
            return zstd.decompress(raw).decode("utf-8", errors="replace")
        return raw.decode("utf-8", errors="replace")

    @staticmethod
    def _to_str(val: Any) -> str:
        if isinstance(val, str):
            return val
        if isinstance(val, (bytes, bytearray, memoryview)):
            return bytes(val).decode("utf-8", errors="replace")
        return str(val)

    @classmethod
    def _unpack_ref_arg(cls, ref: Any) -> tuple[str | None, str | None]:
        if ref is None:
            return None, None
        if hasattr(ref, "name") and hasattr(ref, "sequence"):
            return cls._to_str(ref.name), cls._to_str(ref.sequence)
        if isinstance(ref, tuple) and len(ref) == 2:
            return cls._to_str(ref[0]), cls._to_str(ref[1])
        if isinstance(ref, (bytes, bytearray, memoryview)):
            return None, cls._to_str(ref)
        if isinstance(ref, Path):
            return cls.parse_fasta(cls._read_text(ref))[0]
        if isinstance(ref, str) and "\n" not in ref and Path(ref).is_file():
            return cls.parse_fasta(cls._read_text(Path(ref)))[0]
        return None, str(ref)

    @staticmethod
    def _detect_molecule(seqs: Sequence[str]) -> Literal["aa", "nt"]:
        letters = {ch.upper() for s in seqs for ch in s if ch.isalpha()}
        if not letters:
            return "nt"
        return "nt" if letters.issubset(set("ACGTUN")) else "aa"

    @staticmethod
    def _looks_like_paf(text: str) -> bool:
        for line in text.splitlines():
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            cols = stripped.split("\t")
            return len(cols) >= 12 and cols[4] in ("+", "-") and "cs:Z:" in stripped
        return False

    @classmethod
    def _reconstruct_cs_msa(
        cls,
        entries: list[dict[str, Any]],
        *,
        tlen: int,
        inferred_tname: str,
        ref_seq: str | None,
        ref_id: str | None,
        genetic_code: GeneticCode,
        meta_label: str,
        title: str,
    ) -> AlignmentData:
        if ref_seq is None:
            ref_chars = ["N"] * tlen
            for item in entries:
                pos = int(item["tstart"])
                for tok in cls._CS_LONG_TOKEN_RE.findall(item["cs"]):
                    op, val = tok[0], tok[1:].upper()
                    if op in ("=", "-"):
                        ref_chars[pos : pos + len(val)] = list(val)
                        pos += len(val)
                    elif op == "*":
                        ref_chars[pos] = val[0]
                        pos += 1
            resolved_ref_nt = "".join(ref_chars)
        else:
            resolved_ref_nt = re.sub(r"\s+", "", ref_seq).upper()
            if len(resolved_ref_nt) != tlen:
                raise ValueError(f"Reference length ({len(resolved_ref_nt)}) does not match target length ({tlen}).")

        n_codons = tlen // 3
        ref_aa_chars = [
            cls.translate_codon(resolved_ref_nt[3 * c : 3 * c + 3], genetic_code=genetic_code, is_init=(c == 0))
            for c in range(n_codons)
        ]
        resolved_ref_aa = "".join(ref_aa_chars) if n_codons > 0 else None

        max_ins = [0] * (tlen + 1)
        parsed_items: list[tuple[dict[str, Any], str, list[str], dict[int, str], list[tuple[int, str, str, str]]]] = []

        for item in entries:
            pos = int(item["tstart"])
            qry_chunks: list[str] = []
            ref_grid = ["-"] * tlen
            ins_at: dict[int, str] = {}
            events: list[tuple[int, str, str, str]] = []

            for tok in cls._CS_ANY_TOKEN_RE.findall(item["cs"]):
                op, val = tok[0], tok[1:].upper()
                if op == ":":
                    span = int(val)
                    seg = resolved_ref_nt[pos : pos + span]
                    ref_grid[pos : pos + span] = list(seg)
                    qry_chunks.append(seg)
                    pos += span
                elif op == "=":
                    ref_grid[pos : pos + len(val)] = list(val)
                    qry_chunks.append(val)
                    pos += len(val)
                elif op == "*":
                    ref_b, alt_b = val[0], val[1]
                    ref_grid[pos] = alt_b
                    qry_chunks.append(alt_b)
                    events.append((pos, "sub", ref_b, alt_b))
                    pos += 1
                elif op == "-":
                    events.append((pos, "del", val, ""))
                    pos += len(val)
                elif op == "+":
                    merged = ins_at.get(pos, "") + val
                    ins_at[pos] = merged
                    if len(merged) > max_ins[pos]:
                        max_ins[pos] = len(merged)
                    qry_chunks.append(val)
                    events.append((pos, "ins", "", val))

            parsed_items.append((item, "".join(qry_chunks), ref_grid, ins_at, events))

        ref_nt_parts: list[str] = []
        for p in range(tlen):
            if max_ins[p]:
                ref_nt_parts.append("-" * max_ins[p])
            ref_nt_parts.append(resolved_ref_nt[p])
        if max_ins[tlen]:
            ref_nt_parts.append("-" * max_ins[tlen])
        gapped_ref_nt = "".join(ref_nt_parts)

        records: list[SeqRecord] = []
        for item, nt_seq, ref_grid, ins_at, events in parsed_items:
            tstart = int(item["tstart"])
            msa_parts: list[str] = []
            for p in range(tlen):
                if max_ins[p]:
                    msa_parts.append(ins_at.get(p, "").ljust(max_ins[p], "-"))
                msa_parts.append(ref_grid[p])
            if max_ins[tlen]:
                msa_parts.append(ins_at.get(tlen, "").ljust(max_ins[tlen], "-"))
            nt_msa = "".join(msa_parts)

            has_fs = any(
                kind in ("del", "ins") and (len(alt_b) - len(ref_b)) % 3 != 0 for _, kind, ref_b, alt_b in events
            )
            aa_msa: str | None = None
            premature_stop = False

            if n_codons > 0:
                frame_offset = (-tstart) % 3
                first_codon = (tstart + frame_offset) // 3
                trimmed = nt_seq[frame_offset:]
                bio_aas = [
                    cls.translate_codon(
                        trimmed[3 * i : 3 * i + 3],
                        genetic_code=genetic_code,
                        is_init=(tstart == 0 and i == 0),
                    )
                    for i in range(len(trimmed) // 3)
                ]
                premature_stop = any(aa == "*" and (first_codon + i) < (n_codons - 1) for i, aa in enumerate(bio_aas))
                aa_chars = ["-"] * n_codons
                if not has_fs and not ins_at:
                    for c in range(n_codons):
                        aa_chars[c] = cls.translate_codon(
                            "".join(ref_grid[3 * c : 3 * c + 3]),
                            genetic_code=genetic_code,
                            is_init=(c == 0),
                        )
                else:
                    for i, aa in enumerate(bio_aas):
                        if first_codon + i < n_codons:
                            aa_chars[first_codon + i] = aa
                aa_msa = "".join(aa_chars)

            badges: list[str] = list(item.get("extra_badges", ()))
            if has_fs:
                badges.append("fs")
            if premature_stop:
                badges.append("stop")

            var_labels: list[str] = []
            if aa_msa is not None and resolved_ref_aa is not None and not has_fs:
                for c_idx, (r_ch, a_ch) in enumerate(zip(resolved_ref_aa, aa_msa, strict=False), start=1):
                    if a_ch != "-" and a_ch != r_ch:
                        var_labels.append(f"{r_ch}{c_idx}{a_ch}")
            if not var_labels and events:
                for pos0, kind, ref_b, alt_b in events[:6]:
                    if kind == "sub":
                        var_labels.append(f"{pos0 + 1}{ref_b}>{alt_b}")
                    elif kind == "del":
                        var_labels.append(f"{pos0 + 1}del{ref_b}")
                    else:
                        var_labels.append(f"{pos0}_{pos0 + 1}ins{alt_b}")

            records.append(
                SeqRecord(
                    id=str(item["row_id"]),
                    aa=aa_msa,
                    nt=nt_msa,
                    meta=str(item["meta"]),
                    badges=badges,
                    variants=", ".join(var_labels[:8]) if var_labels else "exact",
                )
            )

        return cls(
            rows=records,
            ref_id=ref_id or inferred_tname,
            ref_aa=resolved_ref_aa,
            ref_nt=gapped_ref_nt,
            meta_label=meta_label,
            title=title or f"MSA ({inferred_tname})",
            genetic_code=genetic_code,
        )

    @staticmethod
    def _is_mapping_obj(obj: Any) -> bool:
        return all(hasattr(obj, attr) for attr in ("cs", "target_start", "target_end", "target_len", "target_name"))

    @classmethod
    def _is_mapping_source(cls, source: Any) -> bool:
        if hasattr(source, "iter_mappings"):
            return True
        if hasattr(source, "read1") and hasattr(source, "read2") and hasattr(source.read1, "iter_mappings"):
            return True
        if type(source).__name__ in ("MappingIterator", "QueryMappings"):
            return True
        return (
            isinstance(source, Sequence)
            and not isinstance(source, (str, bytes, bytearray, memoryview))
            and len(source) > 0
            and cls._is_mapping_obj(source[0])
        )

    @classmethod
    def _extract_query_names(cls, queries: Sequence[Any] | None) -> list[str] | None:
        if queries is None:
            return None
        names: list[str] = []
        for q in queries:
            if hasattr(q, "name"):
                names.append(cls._to_str(q.name))
            elif isinstance(q, tuple) and len(q) >= 1:
                names.append(cls._to_str(q[0]))
            else:
                names.append(cls._to_str(q))
        return names

    @staticmethod
    def _normalize_lengths(seqs: Sequence[str]) -> list[str]:
        if not seqs:
            return []
        max_len = max(len(s) for s in seqs)
        min_len = min(len(s) for s in seqs)
        if max_len != min_len:
            return [s.ljust(max_len, "-") for s in seqs]
        return list(seqs)

    @staticmethod
    def _compute_consensus(seqs: Sequence[str]) -> str:
        if not seqs:
            return ""
        width = len(seqs[0])
        out: list[str] = []
        for col in range(width):
            non_gap = [s[col] for s in seqs if col < len(s) and s[col] not in ("-", ".")]
            out.append(Counter(non_gap).most_common(1)[0][0] if non_gap else "-")
        return "".join(out)

    @classmethod
    def _resolve_ref_pair(
        cls,
        pairs: list[tuple[str, str]],
        ref: Any,
    ) -> tuple[str, str, list[tuple[str, str]]]:
        if not pairs:
            raise ValueError("Alignment contains no sequences.")
        if ref is None:
            ref_id, ref_seq = pairs[0]
            return ref_id, ref_seq, pairs
        r_id, r_seq = cls._unpack_ref_arg(ref)
        if r_id is not None and r_seq is not None:
            return r_id, r_seq, pairs
        assert r_seq is not None
        if r_seq.lower() == "consensus":
            norm = cls._normalize_lengths([s for _, s in pairs])
            return "Consensus", cls._compute_consensus(norm), list(zip([k for k, _ in pairs], norm, strict=True))
        for k, s in pairs:
            if k == r_seq:
                return k, s, pairs
        return "reference", re.sub(r"\s+", "", r_seq), pairs

    @classmethod
    def _from_simple_pairs(
        cls,
        pairs: list[tuple[str, str]],
        *,
        ref: Any,
        molecule: MoleculeMode,
        genetic_code: GeneticCode,
        translate_nt: bool,
        title: str,
    ) -> AlignmentData:
        ref_id, ref_seq, rows_pairs = cls._resolve_ref_pair(pairs, ref)
        all_norm = cls._normalize_lengths([ref_seq, *[s for _, s in rows_pairs]])
        ref_norm, row_seqs = all_norm[0].upper(), [s.upper() for s in all_norm[1:]]

        mol = cls._detect_molecule([ref_norm, *row_seqs]) if molecule == "auto" else molecule
        if mol == "aa":
            records = [SeqRecord(id=rid, aa=seq) for (rid, _), seq in zip(rows_pairs, row_seqs, strict=True)]
            return cls(
                rows=records,
                ref_id=ref_id,
                ref_aa=ref_norm,
                ref_nt=None,
                title=title,
                genetic_code=genetic_code,
            )

        can_translate = translate_nt and len(ref_norm) >= 3 and len(ref_norm) % 3 == 0
        ref_aa = cls.translate_gapped_nt(ref_norm, genetic_code=genetic_code) if can_translate else None
        records = [
            SeqRecord(
                id=rid,
                nt=seq,
                aa=cls.translate_gapped_nt(seq, genetic_code=genetic_code) if can_translate else None,
            )
            for (rid, _), seq in zip(rows_pairs, row_seqs, strict=True)
        ]
        return cls(
            rows=records,
            ref_id=ref_id,
            ref_aa=ref_aa,
            ref_nt=ref_norm,
            title=title,
            genetic_code=genetic_code,
        )

    @classmethod
    def _from_dataframe_rows(
        cls,
        rows: list[dict[str, Any]],
        *,
        columns: list[str],
        ref: Any,
        molecule: MoleculeMode,
        genetic_code: GeneticCode,
        translate_nt: bool,
        id_col: str,
        seq_col: str,
        aa_col: str | None,
        nt_col: str | None,
        meta_col: str | None,
        badges_col: str | None,
        title: str,
    ) -> AlignmentData:
        if not rows:
            raise ValueError("DataFrame contains 0 rows.")

        resolved_id = id_col if id_col in columns else ("allele_id" if "allele_id" in columns else columns[0])
        resolved_aa = aa_col or ("aa_msa" if "aa_msa" in columns else None)
        resolved_nt = nt_col or ("nt_msa" if "nt_msa" in columns else None)
        resolved_meta = meta_col or ("n_hits" if "n_hits" in columns else None)

        if resolved_aa is None and resolved_nt is None:
            if seq_col not in columns:
                raise ValueError(f"Column {seq_col!r} not found in DataFrame columns {columns!r}.")
            sample_seqs = [str(r[seq_col]) for r in rows]
            inferred = cls._detect_molecule(sample_seqs) if molecule == "auto" else molecule
            if inferred == "aa":
                resolved_aa = seq_col
            else:
                resolved_nt = seq_col

        aa_list = cls._normalize_lengths([str(r[resolved_aa]).upper() for r in rows]) if resolved_aa else None
        nt_list = cls._normalize_lengths([str(r[resolved_nt]).upper() for r in rows]) if resolved_nt else None

        if aa_list is None and nt_list is not None and translate_nt and len(nt_list[0]) % 3 == 0:
            aa_list = [cls.translate_gapped_nt(s, genetic_code=genetic_code) for s in nt_list]

        records: list[SeqRecord] = []
        for i, r in enumerate(rows):
            raw_meta = r.get(resolved_meta) if resolved_meta else ""
            meta_str = f"{raw_meta:,}" if isinstance(raw_meta, int) else (str(raw_meta) if raw_meta is not None else "")
            badges: list[str] = []
            if badges_col and r.get(badges_col):
                val = r[badges_col]
                badges.extend([str(x) for x in val] if isinstance(val, (list, tuple)) else [str(val)])
            else:
                if r.get("has_frameshift"):
                    badges.append("fs")
                if r.get("has_premature_stop"):
                    badges.append("stop")
            variants = str(r.get("aa_variants") or r.get("nt_variants") or "")
            records.append(
                SeqRecord(
                    id=str(r[resolved_id]),
                    aa=aa_list[i] if aa_list is not None else None,
                    nt=nt_list[i] if nt_list is not None else None,
                    meta=meta_str,
                    badges=badges,
                    variants=variants,
                )
            )

        ref_id = "reference"
        ref_aa = aa_list[0] if aa_list else None
        ref_nt = nt_list[0] if nt_list else None
        if ref is None:
            ref_id = records[0].id
        else:
            r_id, r_seq = cls._unpack_ref_arg(ref)
            if r_id is None and r_seq is not None:
                matched = next((rec for rec in records if rec.id == r_seq), None)
                if matched is not None:
                    ref_id, ref_aa, ref_nt = matched.id, matched.aa, matched.nt
                    r_seq = None
            if r_seq is not None:
                ref_id = r_id or "reference"
                raw_ref = r_seq.upper()
                if cls._detect_molecule([raw_ref]) == "nt" and nt_list is not None:
                    ref_nt = raw_ref.ljust(len(nt_list[0]), "-")
                    if aa_list is not None and len(raw_ref) % 3 == 0:
                        ref_aa = cls.translate_gapped_nt(raw_ref, genetic_code=genetic_code).ljust(len(aa_list[0]), "-")
                elif aa_list is not None:
                    ref_aa = raw_ref.ljust(len(aa_list[0]), "-")

        return cls(
            rows=records,
            ref_id=ref_id,
            ref_aa=ref_aa,
            ref_nt=ref_nt,
            meta_label=resolved_meta or "",
            title=title,
            genetic_code=genetic_code,
        )
