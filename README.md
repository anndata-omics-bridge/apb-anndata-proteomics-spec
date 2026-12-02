# APB MIAPE

APB extension for the HUPO-PSI [MIAPE-AnnData 0.5.0 draft](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/blob/200b9c52f78f707a4b711191cb49b6aa533a9bce/schemas/miape-anndata/0.5.0/schema.md).

```bash
uv sync --group dev
uv run apb-catalog check miape
uv run apb-miape report.tsv result.h5mu --params report.log.txt --sdrf samples.sdrf.tsv
uv run apb-miape apb-result.h5mu protein.h5ad --level protein --sdrf samples.sdrf.tsv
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
