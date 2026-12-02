# APB AnnData Proteomics Spec

> [!WARNING]
> **ALPHA — for testing and drafting only.** This implements a *draft* specification that is still changing; its output format will change with it. It is not affiliated with or endorsed by HUPO-PSI, and its output is not a validated or compliant artifact.

APB extension for the 0.5.0 draft of HUPO-PSI's [AnnData-Proteomics-Spec](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec) ([schema](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/blob/200b9c52f78f707a4b711191cb49b6aa533a9bce/schemas/miape-anndata/0.5.0/schema.md)): an exporter and the `anndata_spec_alpha` catalog set for [apb-catalog](https://github.com/anndata-omics-bridge/apb-catalog).

Run the commands from this repository's folder, with [apb2](https://github.com/anndata-omics-bridge/apb2) and [apb-catalog](https://github.com/anndata-omics-bridge/apb-catalog) cloned next to it.

## Without data: which vendors can supply the spec's fields

```bash
uv sync --group dev
uv run apb-catalog check anndata_spec_alpha           # every packaged APB2 rule level
uv run apb-catalog check anndata_spec_alpha dia-nn    # one software, field by field
uv run apb-catalog check anndata_spec_alpha --with apb-fasta   # count the fields apb-fasta adds after conversion
```

The check reads APB2's packaged rules, no vendor files. Each row is a rule level: `FAIL` misses a required field (the command then exits 1), `WARN` a recommended one, `PASS` none. The whole check as Markdown tables, one page per requirement a level fails on (`--fail-on`), written by `make coverage`:

- [failing on required](docs/coverage_required.md): the default; a missing recommended field warns
- [failing on recommended](docs/coverage_recommended.md): a missing required or recommended field fails
- [failing on optional](docs/coverage_optional.md): any missing field fails

How many tools supply each term of the spec, per level, in at least one version; hatched bars are columns APB2 computes, such as the ProForma `peptidoform_ion`, not columns the tool writes; dotted bars are columns apb-fasta writes from the search FASTA after conversion (`is_unique`, `protein_ids`). The counts are in [terms_by_tools.tsv](docs/terms_by_tools.tsv), the long table behind them in [coverage.tsv](docs/coverage.tsv) (`apb-catalog check anndata_spec_alpha --format tsv`).

![Spec terms supplied per level by APB2's packaged rules](docs/terms_by_tools.png)

The first rows in the terminal, failing on required:

```text
  Verdict   Software        Version         Level             Missing required   Missing recommended                                             Missing optional
 ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
  WARN      AlphaDIA        1.10            peptidoform_ion                      is_unique, protein_ids, q_value
  WARN      AlphaDIA        1.12            peptidoform_ion                      is_unique, protein_ids, q_value
  WARN      AlphaDIA        2.x             peptidoform_ion                      is_unique, protein_ids, q_value
  WARN      AlphaDIA        2.x             protein                              gene_name, organism, n_peptides_used, is_contaminant, q_value   protein_description
  WARN      AlphaPept       0.5             peptidoform_ion                      is_unique, protein_ids, q_value
  WARN      DIA-NN          1.0–1.7         peptidoform_ion                      is_unique
  WARN      DIA-NN          1.0–1.7         protein                              organism, n_peptides_used, is_contaminant                       protein_description
  WARN      DIA-NN          1.8–1.9         peptidoform_ion                      is_unique
```

## With data: export a result

These need your own files; the names below are placeholders. The SDRF needs one row per acquisition with ontology IDs for organism, assay and disease ([export](docs/export.md)).

```bash
# a vendor report, converted by APB2 on the way
uv run anndata-proteomics-spec report.tsv result.h5mu --params report.log.txt --sdrf samples.sdrf.tsv
# a stored APB2 result, one level
uv run anndata-proteomics-spec apb-result.h5mu protein.h5ad --level protein --sdrf samples.sdrf.tsv
```

- [Catalog mappings and coverage](docs/catalogue.md)
- [Exporter inputs, outputs and limitations](docs/export.md)
- [Comments on the draft](docs/draft_comments.md)

## Development

```bash
uv sync --group dev
make check
.venv/bin/pre-commit install --hook-type pre-commit --hook-type pre-push
```
