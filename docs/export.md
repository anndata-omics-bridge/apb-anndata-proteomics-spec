# AnnData-Proteomics-Spec export

> [!WARNING]
> **ALPHA — for testing and drafting only.** The specification is a draft and this output will change; not affiliated with or endorsed by HUPO-PSI.

`anndata-proteomics-spec` exports label-free APB results against the public 0.5.0 draft of [AnnData-Proteomics-Spec](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec) ([schema](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/blob/200b9c52f78f707a4b711191cb49b6aa533a9bce/schemas/miape-anndata/0.5.0/schema.md)). It reads a stored APB result or converts a vendor report with APB2.

```bash
anndata-proteomics-spec report.tsv result.h5mu --params report.log.txt --sdrf samples.sdrf.tsv
anndata-proteomics-spec apb-result.h5mu protein.h5ad --level protein --sdrf samples.sdrf.tsv
```

- Supply one SDRF row per acquisition, with `comment[data file]`, an LFQ label, biological and technical replicates, and organism and assay accessions. Human samples also require a disease accession, including `PATO:0000461` for healthy samples. The exporter accepts bare CURIEs or SDRF `NT=…;AC=…` values and checks their syntax. Validator-populated fields such as ontology labels are left to a validator.
- One selected level writes `.h5ad`. Multiple levels write `.h5mu` and must share assay identities and satisfy the draft's upward linkage rules. Repeat `--level` to select levels explicitly. The default selects the available protein, peptide, peptidoform and peptidoform-ion levels.
- The exporter preserves dense engine-output quantities and NaN missingness in `X` and `layers["raw"]`. The catalog supplies the source layer, which can already include engine-side normalization. The JSON provenance records that source, any parsed FDR settings and the number of decoy features removed from each modality. Engine name and version come from APB provenance or the corresponding command options.
- The [catalog](catalogue.md) supplies global q-values and protein accessions where reviewed fields are available. The original protein group remains the index and foreign key. Normalized accessions go in `protein_ids`. MuData feature links are symmetric boolean CSR entries between matching features, including resolvable links to protein groups.
- The exporter currently handles LFQ acquisitions at run granularity. Multiplexed observations, aggregated acquisitions, site quantification and ontology resolution are outside this implementation. Verification uses APB and HDF5 round trips. An upstream automated validator is still in development.

Problems met while implementing the draft are collected for the working group in [draft comments](draft_comments.md).
