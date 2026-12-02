# Comments on the AnnData-Proteomics-Spec 0.5.0 draft

Problems met while implementing `anndata-proteomics-spec` against the 0.5.0 draft of [AnnData-Proteomics-Spec](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec) ([schema](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec/blob/200b9c52f78f707a4b711191cb49b6aa533a9bce/schemas/miape-anndata/0.5.0/schema.md)), one item each, for a comment to the working group. Evidence is APB2's 21 packaged rules and the `apb-catalog check anndata_spec_alpha` coverage.

## Ontology CURIEs that SDRF does not carry

- `organism_ontology_term_id`, `assay_ontology_term_id`, `disease_ontology_term_id`: MUST be CURIEs
- SDRF-Proteomics files that pass `sdrf-pipelines` validation, such as ProteoBench's module SDRFs, name these by label only (`homo sapiens`)
- Result: a valid SDRF cannot produce a compliant artifact without an ontology lookup the producer does not own
- Ask: let the validator resolve labels, as it already fills labels from CURIEs (§CURIE columns), or make the CURIE a SHOULD when the label is present

## `is_unique`: few engines write it

- Group-specific flags, the draft's meaning: MaxQuant `Unique (Groups)` (`yes`/`no`, peptide tables) and Spectronaut `PEP.IsProteinGroupSpecific`; the exporter reads both
- Most engines write only a proteotypic flag (one protein, not one group): DIA-NN `Proteotypic`, Spectronaut `PEP.IsProteotypic`, MaxQuant `Unique (Proteins)`; proteotypic implies group-specific, but not the reverse
- Elsewhere it is computable only from `protein_ids`, `protein_group` and the group's members on the protein modality, so a single-level `.h5ad` without a protein modality cannot carry it
- Ask: say the producer computes it where the engine writes no group-specific flag, and what to write when the protein modality is absent

## `is_unique`: the name reads as proteotypic

- In common usage a "unique peptide" maps to one protein; engines follow it: MaxQuant `Unique (Proteins)`, and `Unique (Groups)` for the group case
- The draft's `is_unique` means group-specific: a peptide of proteins A and B, grouped together, is unique but not proteotypic
- Readers and producers will map engine "unique" columns to it and get the proteotypic meaning
- Ask: rename to `is_group_specific`, or state the difference from proteotypic in the field's first sentence

## `raw` as "unmodified engine output"

- An engine's principal quantity is often already normalised: DIA-NN `Precursor.Normalised`, MaxQuant `LFQ intensity`
- The draft defers engine-side normalisation to the second pass; until then a producer cannot tell whether such a column may be `raw`
- Ask: state in this cut that `raw` is the engine's reported quantity, normalised or not, with the normalisation recorded in step 1

## Experiment-wide `q_value` on ions

- The draft cites Spectronaut `EG.Qvalue` as experiment-wide; it is per run (one value per precursor and run), and APB2 keeps it as a layer
- Most engines report precursor q-values per run only; among APB2's rules only DIA-NN's `Global.Q.Value` answers the ion `q_value`
- Ask: correct the Spectronaut example; say whether a per-feature minimum over runs is acceptable or the field stays empty

## Peptidoform without positions

- `peptidoform` MUST be ProForma 2.1 with positions; MaxQuant's modification-specific peptides give modifications without positions (`2 Oxidation (M)`)
- ProForma's unknown-position form (`[UNIMOD:35]?PEPTMIDEMK`) expresses exactly that; the draft does not say whether "Level 1-ProForma 2.1" admits it
- What we do (*): the catalog maps `peptidoform` to APB2's `ProForma_peptidoform_unlocalized` for MaxQuant, so its peptidoform modality is indexed by unknown-position strings
- Ask: say whether unknown-position modifications are allowed in `peptidoform`

## One `obs` index across modalities

- Sample alignment MUST hold element-wise across modalities; MaxQuant reports ions per raw file and peptides and proteins per experiment
- With fractions, one `.h5mu` needs an aggregation step the engine did not perform; otherwise two artifacts
- Ask: an example of the two-artifact case, and how the two artifacts reference each other

## Step-1 accession

- No Quantification CV term exists for reading engine output; `anndata-proteomics-spec` writes `PLACEHOLDER:engine_output_read`
- Ask: publish the placeholder names producers should use until the CV is released, so artifacts from different producers agree
