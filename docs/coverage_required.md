# anndata_spec_alpha: coverage by APB2's packaged rules, failing on required

Written by `apb-catalog check anndata_spec_alpha --format md`. FAIL: a rule level misses a required field; WARN: a recommended one; PASS: none; ----: the set states no requirements. Fields an app writes after conversion are listed but do not count.

| Verdict | Software | Version | Level | Missing required | Missing recommended | Missing optional |
| --- | --- | --- | --- | --- | --- | --- |
| WARN | AlphaDIA | 1.10 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` | `protein_group` |
| WARN | AlphaDIA | 1.12 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| WARN | AlphaDIA | 2.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| WARN | AlphaDIA | 2.x | protein |  | `gene_name`, `organism`, `n_peptides_used`, `is_contaminant`, `q_value` | `protein_description` |
| WARN | AlphaPept | 0.5 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| WARN | DIA-NN | 1.0–1.7 | peptidoform_ion |  | `is_unique` |  |
| WARN | DIA-NN | 1.0–1.7 | protein |  | `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| WARN | DIA-NN | 1.8–1.9 | peptidoform_ion |  | `is_unique` |  |
| WARN | DIA-NN | 1.8–1.9 | protein |  | `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| WARN | DIA-NN | 2.x | peptidoform_ion |  | `is_unique` |  |
| WARN | DIA-NN | 2.x | protein |  | `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| WARN | FragPipe | 22–23 | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group` |
| WARN | i2MassChroQ | 1.x | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group`, `is_decoy` |
| WARN | MaxQuant | 1.5, 1.6, 2.x | peptidoform_ion |  | `is_unique`, `q_value` |  |
| WARN | MaxQuant | 1.5, 1.6, 2.x | peptidoform |  | `q_value` | `protein_group`, `n_psms` |
| WARN | MaxQuant | 1.5, 1.6, 2.x | peptide |  | `q_value` | `n_psms` |
| WARN | MaxQuant | 1.5, 1.6, 2.x | protein |  | `organism` |  |
| WARN | MetaMorpheus | 1.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| WARN | MSAngel | 2.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` | `is_decoy` |
| WARN | MSAngel | 2.x | protein |  | `organism`, `n_peptides_used`, `is_contaminant`, `q_value` |  |
| WARN | pb_custom | any | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group`, `is_decoy` |
| WARN | PEAKS | 13 | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group`, `is_decoy` |
| WARN | ProlineStudio | 2.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` | `is_decoy` |
| WARN | quantms | 1.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| WARN | Sage | 0.x | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group` |
| WARN | Sage | 0.x | peptidoform |  | `is_unique`, `q_value` | `protein_group`, `n_psms` |
| WARN | Spectronaut | 19–20 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| WARN | Spectronaut | 19–20 | protein |  | `gene_name`, `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| WARN | Spectronaut | 15 | peptidoform_ion |  | `protein_ids`, `q_value` |  |
| WARN | Spectronaut | 15 | protein |  | `n_peptides_used`, `is_contaminant`, `q_value` | `protein_description` |
| WARN | Spectronaut | 21 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| WARN | Spectronaut | 21 | protein |  | `gene_name`, `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| WARN | WOMBAT-P | 0.9.11 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` | `is_decoy` |
| WARN | WOMBAT-P | 0.9.11 | peptidoform |  | `is_unique`, `protein_ids`, `q_value` | `n_psms` |
