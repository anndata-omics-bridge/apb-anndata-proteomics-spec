# anndata_spec_alpha: coverage by APB2's packaged rules, failing on recommended

Written by `apb-catalog check anndata_spec_alpha --fail-on recommended --format md`. FAIL: a rule level misses a required or recommended field; PASS: none; ----: the set states no requirements. Fields an app writes after conversion are listed but do not count.

| Verdict | Software | Version | Level | Missing required | Missing recommended | Missing optional |
| --- | --- | --- | --- | --- | --- | --- |
| FAIL | AlphaDIA | 1.10 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` | `protein_group` |
| FAIL | AlphaDIA | 1.12 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| FAIL | AlphaDIA | 2.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| FAIL | AlphaDIA | 2.x | protein |  | `gene_name`, `organism`, `n_peptides_used`, `is_contaminant`, `q_value` | `protein_description` |
| FAIL | AlphaPept | 0.5 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| FAIL | DIA-NN | 1.0–1.7 | peptidoform_ion |  | `is_unique` |  |
| FAIL | DIA-NN | 1.0–1.7 | protein |  | `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| FAIL | DIA-NN | 1.8–1.9 | peptidoform_ion |  | `is_unique` |  |
| FAIL | DIA-NN | 1.8–1.9 | protein |  | `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| FAIL | DIA-NN | 2.x | peptidoform_ion |  | `is_unique` |  |
| FAIL | DIA-NN | 2.x | protein |  | `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| FAIL | FragPipe | 22–23 | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group` |
| FAIL | i2MassChroQ | 1.x | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group`, `is_decoy` |
| FAIL | MaxQuant | 1.5, 1.6, 2.x | peptidoform_ion |  | `is_unique`, `q_value` |  |
| FAIL | MaxQuant | 1.5, 1.6, 2.x | peptidoform |  | `q_value` | `protein_group`, `n_psms` |
| FAIL | MaxQuant | 1.5, 1.6, 2.x | peptide |  | `q_value` | `n_psms` |
| FAIL | MaxQuant | 1.5, 1.6, 2.x | protein |  | `organism` |  |
| FAIL | MetaMorpheus | 1.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| FAIL | MSAngel | 2.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` | `is_decoy` |
| FAIL | MSAngel | 2.x | protein |  | `organism`, `n_peptides_used`, `is_contaminant`, `q_value` |  |
| FAIL | pb_custom | any | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group`, `is_decoy` |
| FAIL | PEAKS | 13 | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group`, `is_decoy` |
| FAIL | ProlineStudio | 2.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` | `is_decoy` |
| FAIL | quantms | 1.x | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| FAIL | Sage | 0.x | peptidoform_ion |  | `is_unique`, `q_value` | `protein_group` |
| FAIL | Sage | 0.x | peptidoform |  | `is_unique`, `q_value` | `protein_group`, `n_psms` |
| FAIL | Spectronaut | 19–20 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| FAIL | Spectronaut | 19–20 | protein |  | `gene_name`, `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| FAIL | Spectronaut | 15 | peptidoform_ion |  | `protein_ids`, `q_value` |  |
| FAIL | Spectronaut | 15 | protein |  | `n_peptides_used`, `is_contaminant`, `q_value` | `protein_description` |
| FAIL | Spectronaut | 21 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` |  |
| FAIL | Spectronaut | 21 | protein |  | `gene_name`, `organism`, `n_peptides_used`, `is_contaminant` | `protein_description` |
| FAIL | WOMBAT-P | 0.9.11 | peptidoform_ion |  | `is_unique`, `protein_ids`, `q_value` | `is_decoy` |
| FAIL | WOMBAT-P | 0.9.11 | peptidoform |  | `is_unique`, `protein_ids`, `q_value` | `n_psms` |
