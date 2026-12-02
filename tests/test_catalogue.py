"""The anndata_spec_alpha set: lookups by field name, its data's consistency, and its rule check."""

from __future__ import annotations

import polars as pl
from apb_catalog.api import DataCatalog, catalog_table, rule_coverage

from apb_anndata_proteomics_spec.features import feature_table
from conftest import (
    DIANN_ION,
    catalogue_entries,
    declared_var_column,
    entries_for,
    packaged_rule_levels,
    result,
    retained_var,
    rule_of,
    run,
    vendor_entries,
)

MAXQUANT = ("maxquant_wide/rules.json", ["Intensity", "PEP", "Score"])


def test_protein_columns_are_found_by_their_field_names() -> None:
    """DIA-NN's protein columns are found by the names the draft gives them."""
    parsed = result(
        "diann/v2/rules.json",
        ["PG_MaxLFQ", "Genes_MaxLFQ"],
        {"Genes": ["G1", "G2"], "Protein_Ids": ["P1", "P2"]},
        level="protein",
    )
    catalog = DataCatalog(parsed, "anndata_spec_alpha")
    protein = catalog.levels["protein"]
    assert protein.var.keys() == {
        "gene_name",
        "protein_group",
        "protein_ids",
    }, "anndata_spec_alpha's keys alone: a catalog composes only the sets named"
    assert protein.layers.keys() == {"raw"}
    genes = protein.var.get("gene_name")
    assert genes is not None
    assert genes.to_list() == ["G1", "G2"]
    assert protein.layers.name("raw") == "PG_MaxLFQ"


def test_an_ion_level_answers_the_proposed_ion_modality() -> None:
    """The peptidoform-ion modality answers both vendor and APB fields."""
    parsed = result("diann/v2/rules.json", ["Ms1_Normalised", "Q_Value"], DIANN_ION)
    catalog = DataCatalog(parsed, "anndata_spec_alpha")
    level = catalog.levels["peptidoform_ion"]
    assert level.var.keys() == {
        "charge",
        "is_decoy",
        "peptidoform",
        "peptidoform_ion",
        "protein_group",
    }, "anndata_spec_alpha's own keys"
    assert level.var.name("peptidoform", origin="apb2") == "ProForma_peptidoform"
    assert level.layers.name("raw") == "Ms1_Normalised"
    ion = level.var.get("peptidoform_ion")
    assert ion is not None
    assert ion.name == "ProForma_ion"


def test_an_ion_protein_group_is_its_protein_assignment() -> None:
    """MaxQuant's ions carry the group's Protein IDs, the column APB2 links ions to proteins by."""
    catalog = DataCatalog(
        result(*MAXQUANT, var={"Protein_IDs": ["P1", "P2"]}), "anndata_spec_alpha"
    )
    group = catalog.levels["peptidoform_ion"].var.get("protein_group")
    assert group is not None
    assert group.name == "Protein_IDs"


def test_a_vendor_group_specific_flag_answers_is_unique() -> None:
    """Spectronaut 15 writes PEP.IsProteinGroupSpecific, the spec's is_unique."""
    parsed = result(
        "spectronaut/v15/rules.json", ["FG_Quantity"], {"PEP_IsProteinGroupSpecific": [True, False]}
    )
    flag = DataCatalog(parsed, "anndata_spec_alpha").levels["peptidoform_ion"].var.get("is_unique")
    assert flag is not None
    assert flag.to_list() == [True, False]


def test_the_export_reads_maxquant_yes_and_no_as_booleans() -> None:
    """MaxQuant's Unique (Groups) is yes or no; the exported is_unique is a boolean."""
    parsed = result(*MAXQUANT, var={"Unique_Groups": ["yes", "no"]}, level="peptide")
    catalog = DataCatalog(parsed, "anndata_spec_alpha")
    var, _ = feature_table("peptide", parsed.levels["peptide"], catalog)
    assert var["is_unique"].dtype == "boolean"
    assert var["is_unique"].to_list() == [True, False]


def test_an_entry_id_names_the_field_apb_catalog_reads() -> None:
    """``<source>/<version>/<level>/<slot>/<layer or table>/<column>``, as apb-catalog parses it:
    each id names the source, level, slot, ``varm`` table and column of its cataloged field."""
    for row in catalog_table("anndata_spec_alpha").iter_rows(named=True):
        source, _, level, attribute, key, column = row["entry_id"].split("/")
        assert (source, level, attribute) == (row["source"], row["level"], row["slot"])
        assert row["table"] == (key if attribute == "varm" else None)
        assert row["name"] == (key if attribute == "layers" else column)


def test_each_entry_declares_the_origin_of_its_source() -> None:
    """A software's entries hold the vendor's fields or the ProForma columns APB2 computes for
    it."""
    wrong = [
        entry["entry_id"]
        for entry in catalogue_entries()
        if entry["qualifiers"]["origin"]
        != ("apb2" if entry["reference"].startswith("ProForma_") else "vendor")
    ]
    assert wrong == []


def test_vendor_entries_hold_no_apb2_columns() -> None:
    """APB2's canonical ProForma columns are not the vendor's; entries of origin apb2 hold them."""
    canonical = [
        entry["entry_id"]
        for entry in vendor_entries()
        if entry["reference"].startswith("ProForma_")
    ]
    assert canonical == []


def test_vendor_flags_answer_only_where_the_rule_reads_the_vendor() -> None:
    """A decoy or contaminant flag with no vendor input is false by declaration, not reported."""
    constant = [
        f"{entry['entry_id']} under {pattern}"
        for entry in vendor_entries()
        if entry["reference"] in ("apb_Decoy", "apb_Contaminant")
        for pattern in entry["software_version_pattern"]
        if not declared_var_column(
            rule_of(entry["source"], pattern, entry["level"]), entry["level"], entry["reference"]
        ).get("inputs")
    ]
    assert constant == []


def test_apb2_entries_name_columns_the_rules_write() -> None:
    """Every entry of origin apb2 names a canonical column its software's rule writes."""
    unwritten = [
        f"{entry['entry_id']} under {pattern}"
        for entry in catalogue_entries()
        if entry["qualifiers"]["origin"] == "apb2"
        for pattern in entry["software_version_pattern"]
        if not entry["reference"].startswith("ProForma_")
        or entry["reference"]
        not in retained_var(rule_of(entry["source"], pattern, entry["level"]), entry["level"])
    ]
    assert unwritten == []


def test_every_peptide_derived_level_names_a_protein_group() -> None:
    """The draft requires ``protein_group`` on peptide, peptidoform and peptidoform_ion levels."""
    missing = [
        f"{rule} {level}"
        for rule, level in packaged_rule_levels()
        if level in ("peptide", "peptidoform", "peptidoform_ion")
        and not any(
            entry["qualifiers"]["kind"] == "protein_group" for entry in entries_for(rule, level)
        )
    ]
    assert missing == []


def test_an_ion_protein_group_joins_the_protein_level() -> None:
    """Where a rule also has a protein level, the ion's group is the column APB2 links them by."""
    with_proteins = {rule for rule, level in packaged_rule_levels() if level == "protein"}
    unjoined = [
        f"{rule}: {entry['reference']}"
        for rule in sorted(with_proteins)
        for entry in entries_for(rule, "peptidoform_ion")
        if entry["qualifiers"]["kind"] == "protein_group"
        and "protein_assignment"
        not in (declared_var_column(rule, "peptidoform_ion", entry["reference"]).get("roles") or [])
    ]
    assert unjoined == []


def test_packaged_verdicts() -> None:
    """No vendor column supplies the recommended ``is_unique``; the exporter computes it."""
    judged = (
        rule_coverage("anndata_spec_alpha")
        .filter(pl.col("verdict").is_not_null())
        .unique(["software", "software_version_pattern", "level"])
        .group_by("level")
        .agg(pl.col("verdict").unique().sort())
    )
    verdicts = dict(judged.iter_rows())
    assert verdicts["protein"] == ["warn"]
    assert verdicts["peptidoform_ion"] == ["warn"]


def test_maxquant_peptidoform_is_its_unlocalized_proforma() -> None:
    """MaxQuant names modifications without positions; its peptidoform is ProForma's
    unknown-position form, so no level misses a required field and only --fail-on recommended
    fails it."""
    checked = run("apb-catalog", "check", "anndata_spec_alpha", "--format", "md")
    assert checked.returncode == 0, checked.stderr
    assert (
        "| WARN | MaxQuant | 1.5, 1.6, 2.x | peptidoform |  | `q_value` | `n_psms` |"
        in checked.stdout
    )
    assert "| WARN | DIA-NN | 2.x | peptidoform_ion |  | `is_unique` |  |" in checked.stdout
    strict = run(
        "apb-catalog", "check", "anndata_spec_alpha", "--fail-on", "recommended", "--format", "md"
    )
    assert strict.returncode == 1
    assert "| FAIL | MaxQuant | 1.5, 1.6, 2.x | peptidoform |" in strict.stdout


def test_the_check_names_every_field_of_one_software() -> None:
    """The vendor's own columns and their origins are named."""
    checked = run("apb-catalog", "check", "anndata_spec_alpha", "spectronaut", "--format", "md")
    fields = checked.stdout
    assert "| `protein_group` | origin=vendor | required | `PG_ProteinGroups` |" in fields
    assert "| `protein_ids` | origin=vendor | required | `PG_ProteinGroups` |" in fields
    assert "| `q_value` | origin=vendor | recommended | `PG_Qvalue` |" in fields
    assert "DIA-NN" not in fields
