import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium")

with app.setup:
    import marimo as mo
    import rammappy

    from seqview import MSAWidget


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    # Zero-Polars `rammappy` `cs_long` $\rightarrow$ `seqview` MSA

    `seqview.MSAWidget` duck-types `rammappy.MappingBatch` (and `MappingIterator` / `PairedMappingBatch`) directly — reconstructing both the nucleotide and translated amino-acid MSAs straight from `cs_long=True` byte tags with **no Polars DataFrame or intermediate PAF file**.
    """)
    return


@app.cell
def _():
    _COMP = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")

    def revcomp(seq: bytes) -> bytes:
        return seq.translate(_COMP)[::-1]

    # Full 405 bp (134 aa + stop) AJ218 EW045_RS24735 (hfp) reference coding sequence
    ref_cds = (
        b"ATGAGTGAAGCATTAAAGGTACTGAACAATATTCGTATACTTCGCGCACAGGCTCGTGAA"
        b"ACTGATCTGGAAACGCTGGAAGAGATGCTGGAAAAACTCTCTGTTATCGTGGATGAGCGC"
        b"CGTGAGGAAGAACATGCAGTACTCAAGGAACAAGAACAACGTCAGGCTAAGCTTGAAGCC"
        b"TTCCGCCGGAAACTGTTAGAAGATGGTATCGATCCTGCGGAGCTACTTTCAGCGGTAGGT"
        b"TCCACTAAGCCTAAAACCAAATCGACACGCACTCCACGCCCTGCTAAATATAAATATACA"
        b"GATGATAACGGTAATGAGCAGACTTGGACTGGTCAGGGCCGTACTCCGAAAGCAATAGTG"
        b"GCTGCTATTGAGGCAGGTAAAACACTGGAAGATTTCCAGATTTAA"
    )
    flank_5p = b"CGTACGTAGCTAGCTAGCTGATCGATCGATCGGATCGTAGCTAGCTAG"
    flank_3p = b"GCTAGCTAGCTAGCATCGATCGATCGATCGATTAGCTAGCTAGCGATC"

    index = rammappy.Index.build([(b"EW045_RS24735", ref_cds)], k=19, w=10)
    aligner = rammappy.Aligner(index, preset=rammappy.Preset.Asm20, cs_long=True)

    def make_contig(name: bytes, mut_cds: bytes, *, reverse: bool = False) -> rammappy.Record:
        assembled = flank_5p + mut_cds + flank_3p
        return rammappy.Record(name, revcomp(assembled) if reverse else assembled)

    # Simulate assembly contigs (forward & reverse-complement, clonal repeats, SNPs, +3 bp insertion, frameshift)
    allele_1 = bytearray(ref_cds)
    allele_1[37] = ord("C")   # I13T missense (ATA -> ACA)
    allele_1[134] = ord("G")  # H45Q missense (CAT -> CAG)
    allele_1[187] = ord("A")  # R63Q missense (CGG -> CAG)

    allele_ins = ref_cds[:240] + b"AAA" + ref_cds[240:]  # +1 Lys insertion in basic linker
    allele_fs = ref_cds[:91] + ref_cds[92:]              # 1-bp deletion frameshift at codon 31

    contigs = [
        make_contig(b"ST258_iso1#ctg1", bytes(allele_1)),
        make_contig(b"ST258_iso2#ctg4", bytes(allele_1), reverse=True),
        make_contig(b"ST258_iso3#ctg2", bytes(allele_1)),
        make_contig(b"AJ218_like#ctg1", ref_cds, reverse=True),
        make_contig(b"ST101_insK#ctg3", allele_ins),
        make_contig(b"rare_pseudo#ctg8", allele_fs, reverse=True),
    ]

    batch = aligner.map_batch(contigs)
    return batch, contigs


@app.cell
def _(batch):
    # Mode 1: One-liner population view — collapses identical `cs` strings into ranked `allele_001…` rows
    allele_msa = mo.ui.anywidget(MSAWidget(batch, genetic_code=11, max_height=280))
    allele_msa
    return (allele_msa,)


@app.cell
def _(batch, contigs):
    # Mode 2: Pass `queries=contigs` to view one row per contig labeled by `Record.name` + strand
    contig_msa = mo.ui.anywidget(MSAWidget(batch, queries=contigs, genetic_code=11, max_height=310))
    contig_msa
    return (contig_msa,)


@app.cell(hide_code=True)
def _(allele_msa, contig_msa):
    mo.md(f"""
    **Live selections synced back to Python:**
    - **Allele view:** `selected_ids={allele_msa.value["selected_ids"]}`, `selected_cols={allele_msa.value["selected_cols"]}`
    - **Per-contig view:** `selected_ids={contig_msa.value["selected_ids"]}`, `selected_cols={contig_msa.value["selected_cols"]}`
    """)
    return


if __name__ == "__main__":
    app.run()
