# Comments on the AnnData-Proteomics-Spec 0.5.0 draft

Problems met while implementing `anndata-proteomics-spec` against the 0.5.0 draft of [AnnData-Proteomics-Spec](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec) ([schema](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/blob/200b9c52f78f707a4b711191cb49b6aa533a9bce/schemas/miape-anndata/0.5.0/schema.md)). Each is filed as an issue, which carries the evidence.

- [#23](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/issues/23): CURIEs, `is_unique`, `is_contaminant`, `is_decoy`, one `obs` index, placeholder names
- [#24](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/issues/24), fix in [#25](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/pull/25): Spectronaut `EG.Qvalue` example
- [#26](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/issues/26): peptidoform ion fields compared with what downstream tools read and engines write ([figure](figures/key_by_target_and_tool_peptidoform_ion_v2.png))
- [#27](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/issues/27): `obs` copies the SDRF templates' columns; use SDRF-Proteomics as it is instead of own fields ([figure](figures/key_by_target_and_tool_peptidoform_ion_v4.png))
- [#28](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/issues/28): compose the specification from a small core and versioned specs, as SDRF 2.0 composes its templates
