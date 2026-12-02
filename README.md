# APB AnnData Proteomics Spec

> [!WARNING]
> **ALPHA — for testing and drafting only.** This implements a *draft* specification that is still changing; its output format will change with it. It is not affiliated with or endorsed by HUPO-PSI, and its output is not a validated or compliant artifact.

APB extension for the HUPO-PSI [MIAPE-AnnData 0.5.0 draft](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/blob/200b9c52f78f707a4b711191cb49b6aa533a9bce/schemas/miape-anndata/0.5.0/schema.md) of [AnnData-Proteomics-Spec](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec): an exporter and the `anndata_spec_alpha` catalog set for [apb-catalog](https://github.com/anndata-omics-bridge/apb-catalog).

```bash
uv sync --group dev
uv run apb-catalog check anndata_spec_alpha
uv run anndata-proteomics-spec report.tsv result.h5mu --params report.log.txt --sdrf samples.sdrf.tsv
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
