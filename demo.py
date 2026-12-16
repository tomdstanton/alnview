import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium")

with app.setup:
    import marimo as mo

    from alnview.widget import MSAWidget


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    # `alnview` — Interactive MSA AnyWidget Demo

    Click rows (`Cmd`/`Shift` for multi-select), drag across the **Position / Conservation** header to brush a column range, switch the reference or color palette, or toggle **AA / NT** and **Diff (`·`) / Full**.
    """)
    return


@app.cell
def _():
    sample_cds_fasta = """
    >AJ218_Hfp
    ATGAGCGAAGCTTTGAAAGTGCTGAACAACATTCGTATTCTGCGTGCTCAGGCTCGTGAAACCGACCTGGAAACCCTGGAAGAAATGCTGGAAAAACTG
    >CG258_allele_001
    ATGAGCGAAGCTTTGAAAGTGCTGAACAACATTCGTACTCTGCGTGCTCAGGCTCGTGAAACCGACCTGGAAACCCTGGAAGAAATGCTGGAAAAACTG
    >ST101_allele_007
    ATGAGCGAAGCTTTGAAAATCCTGAACAACATTCGTATTCTGCGTGCTCAGGCTCGTGAATGCGACCTGGAAACCCTGGAAGAAATGCTGGAAAAACTG
    >frameshift_var
    ATGAGCGAAGCTTTGAAAGTGCTGAACAACATTCGTATTCTGCGTGCTCAGGCTCG---AACCGACCTGGAAACCCTGGAAGAAATGCTGGAAAAACTG
    """
    msa = mo.ui.anywidget(MSAWidget(sample_cds_fasta, genetic_code=11, max_height=340))
    msa
    return (msa,)


@app.cell(hide_code=True)
def _(msa):
    mo.md(f"""
    **Synced widget state in Python:**
    - `selected_ids`: `{msa.value["selected_ids"]}`
    - `selected_cols`: `{msa.value["selected_cols"]}`
    - `molecule`: `{msa.value["molecule"]}` · `diff_only`: `{msa.value["diff_only"]}` · `reference_id`: `{msa.value["reference_id"]}`
    """)
    return


if __name__ == "__main__":
    app.run()
