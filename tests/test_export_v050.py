"""Round-trip the public draft format through AnnData and MuData."""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import replace
from pathlib import Path

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import polars as pl
import pytest
from apb2.api import FinalLayerTable, ParsedLevel, ParseRuleCompiler, write_parsed_levels
from scipy import sparse

from apb_anndata_proteomics_spec.assays import Assays
from apb_anndata_proteomics_spec.exporter import main, write_export
from apb_anndata_proteomics_spec.features import feature_mapping
from conftest import RUNS, DiannInput, run

_HEADERS: tuple[str, ...] = (
    "source name",
    "comment[data file]",
    "comment[label]",
    "assay name",
    "characteristics[biological replicate]",
    "comment[technical replicate]",
    "characteristics[organism]",
    "comment[proteomics data acquisition method]",
    "characteristics[disease]",
    "factor value[treatment]",
    "factor value[time]",
)


def _sdrf(folder: Path, **changes: str) -> Path:
    path = folder / "samples.sdrf.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=_HEADERS, delimiter="\t")
        writer.writeheader()
        for n, name in enumerate(reversed(RUNS), start=1):
            writer.writerow(
                {
                    **dict(
                        zip(
                            _HEADERS,
                            (
                                f"S{n}",
                                f"{name}.raw",
                                "NT=label free sample;AC=MS:1002038",
                                f"unused-{name}",
                                str(n),
                                "1",
                                "NT=Homo sapiens;AC=NCBITaxon:9606",
                                "NT=data-independent acquisition;AC=MS:1003215",
                                "NT=normal;AC=PATO:0000461",
                                "Drug",
                                "T0",
                            ),
                            strict=True,
                        )
                    ),
                    **changes,
                }
            )
    return path


def _provenance(artifact: ad.AnnData | md.MuData) -> dict[str, object]:
    provenance = json.loads(artifact.uns["quantification_provenance"])
    step = provenance["transformations"][0]
    assert (step["step"], step["input_layer"], step["output_layer"]) == (1, None, "raw")
    return step["params"]["levels"]


def test_cli_export_of_vendor_report(
    diann: DiannInput, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    output = tmp_path / "out.h5mu"
    args = [
        str(diann.report),
        str(output),
        "--params",
        str(diann.log),
        "--sdrf",
        str(_sdrf(tmp_path)),
    ]
    monkeypatch.setattr(sys, "argv", ["anndata-proteomics-spec", *args])
    assert main() == 0

    data = md.read_h5mu(output)
    assert data.uns["miape_anndata_spec"] == "0.5.0"
    assert data.uns["level"] == "multi"
    assert data.uns["linkage_convention"] == "varp"
    assert data.uns["search_engine"] == "dia-nn"
    assert data.uns["search_engine_version"] == "1.8.1"
    assert set(_provenance(data)) == {"protein", "peptidoform_ion"}
    assert list(data.mod) == ["protein", "peptidoform_ion"]
    protein, ions = data.mod.values()
    assert list(protein.var_names) == list(protein.var["protein_group"])
    assert list(ions.var_names) == list(ions.var["peptidoform_ion"])
    assert "is_decoy" not in ions.var
    assert ions.var["q_value"].between(0, 1).all()
    assert sorted(ions.var["q_value"]) == pytest.approx([0.002, 0.004, 0.006, 0.008, 0.010, 0.012])
    assert str(ions.var["charge"].dtype) in {"int64", "Int64"}
    assert "protein_ids" in protein.var and "protein_ids" in ions.var
    assert list(ions.obs_names) == [f"{name}.raw" for name in RUNS]
    assert ions.obs_names.equals(protein.obs_names) and ions.obs_names.equals(data.obs_names)
    assert list(ions.obs_names) == list(ions.obs["assay_id"])
    assert list(ions.obs_names) == list(ions.obs["raw_file"])
    assert set(ions.obs["condition"]) == {"T0|Drug"}
    assert set(ions.obs["label"]) == {"LFQ"}
    assert set(ions.obs["assay_ontology_term_id"]) == {"MS:1003215"}
    assert set(ions.obs["organism_ontology_term_id"]) == {"NCBITaxon:9606"}
    assert set(ions.obs["disease_ontology_term_id"]) == {"PATO:0000461"}
    assert "technical_replicate" in ions.obs and "replicate" not in ions.obs
    assert ions.X is not None
    assert isinstance(ions.X, np.ndarray) and ions.X.dtype == np.float64
    layers = ions.layers
    assert layers is not None
    np.testing.assert_equal(ions.X, layers["raw"])
    assert np.isnan(ions.X).any()
    mapping = data.varp["feature_mapping"]
    assert isinstance(mapping, sparse.csr_matrix)
    assert mapping.dtype == bool
    assert (mapping != mapping.T).nnz == 0
    for j, group in enumerate(ions.var["protein_group"], start=protein.n_vars):
        parent = protein.var_names.get_loc(group)
        assert mapping[j, parent]


def test_cli_export_of_stored_apb_level(
    diann: DiannInput, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    parsed = ParseRuleCompiler.detect(diann.report, diann.log, ("protein",)).compile().parse()
    apb = tmp_path / "apb.h5ad"
    write_parsed_levels(parsed, apb)
    output = tmp_path / "export.h5ad"
    args = (str(apb), str(output), "--sdrf", str(_sdrf(tmp_path)), "--level", "protein")
    monkeypatch.setattr(sys, "argv", ["anndata-proteomics-spec", *args])
    assert main() == 0
    artifact = ad.read_h5ad(output)
    assert artifact.uns["miape_anndata_spec"] == "0.5.0"
    assert artifact.uns["level"] == "protein"
    assert "feature_mapping" not in artifact.varp
    assert set(_provenance(artifact)) == {"protein"}
    assert (retry := run("anndata-proteomics-spec", *args)).returncode == 1
    assert "refusing to overwrite" in retry.stderr


def test_marked_decoys_are_removed_from_var_and_matrix(diann: DiannInput, tmp_path: Path) -> None:
    parsed = (
        ParseRuleCompiler.detect(diann.report, diann.log, ("peptidoform_ion",)).compile().parse()
    )
    level = parsed.levels["peptidoform_ion"]
    with_decoy = (
        level.var.frame.with_row_index("position")
        .with_columns(apb_Decoy=(pl.col("position") == 0))
        .drop("position")
    )
    parsed = replace(
        parsed, levels={"peptidoform_ion": replace(level, var=replace(level.var, frame=with_decoy))}
    )
    output = tmp_path / "ions.h5ad"
    write_export(parsed, _sdrf(tmp_path), output)

    ions = ad.read_h5ad(output)
    assert ions.n_vars == level.var.frame.height - 1
    assert level.var.frame["ProForma_ion"][0] not in ions.var_names
    assert ions.X is not None
    expected = level.layers[level.primary_layer_name].quantitative_values().to_numpy().T[:, 1:]
    np.testing.assert_equal(ions.X, expected)


@pytest.mark.parametrize(
    ("changes", "error"),
    [
        ({"comment[label]": "TMT126"}, "only LFQ observations"),
        ({"characteristics[organism]": "Homo sapiens"}, "requires an NCBITaxon"),
        ({"characteristics[disease]": ""}, "requires a disease accession"),
        ({"comment[technical replicate]": "zero"}, "invalid.*technical replicate"),
        ({"comment[data file]": "same.raw"}, "multiple SDRF rows match"),
    ],
)
def test_invalid_sdrf_is_rejected(tmp_path: Path, changes: dict[str, str], error: str) -> None:
    with pytest.raises(ValueError, match=error):
        Assays(_sdrf(tmp_path, **changes))


def test_lfq_run_matching(tmp_path: Path) -> None:
    assays = Assays(_sdrf(tmp_path, **{"comment[label]": "LFQ"}))
    name = RUNS[0]
    assert list(assays.observations([f"folder/{name}.mzML"]).index) == [f"{name}.raw"]
    with pytest.raises(ValueError, match="no rows for acquisitions"):
        assays.observations(["unknown"])
    with pytest.raises(ValueError, match="same acquisition"):
        assays.observations([name, f"{name}.mzML"])


def test_requires_container_suffix_and_known_version(diann: DiannInput, tmp_path: Path) -> None:
    parsed = ParseRuleCompiler.detect(diann.report, diann.log, ("protein",)).compile().parse()
    sdrf = _sdrf(tmp_path)
    with pytest.raises(ValueError, match=r"require \.h5ad"):
        write_export(parsed, sdrf, tmp_path / "out.h5mu")
    with pytest.raises(ValueError, match="engine and version"):
        write_export(replace(parsed, uns={}), sdrf, tmp_path / "out.h5ad")


def _modality(
    level: str, index: str, features: dict[str, list[str]], runs: list[str]
) -> ad.AnnData:
    var = pd.DataFrame(features).set_index(index, drop=False).rename_axis(None)
    return ad.AnnData(
        X=np.arange(len(runs) * len(var), dtype=float).reshape(len(runs), len(var)),
        obs=pd.DataFrame(index=pd.Index(runs)),
        var=var,
        uns={"level": level},
    )


def _reorder(level: ParsedLevel, positions: list[int]) -> ParsedLevel:
    return replace(
        level,
        obs=replace(level.obs, frame=level.obs.frame[positions]),
        layers={
            name: FinalLayerTable.from_wide(
                name, layer.wide().select(layer.labels[pos] for pos in positions)
            )
            for name, layer in level.layers.items()
        },
    )


def test_multi_export_requires_shared_acquisitions(diann: DiannInput, tmp_path: Path) -> None:
    parsed = (
        ParseRuleCompiler.detect(diann.report, diann.log, ("protein", "peptidoform_ion"))
        .compile()
        .parse()
    )
    name = "peptidoform_ion"
    ions = parsed.levels[name]
    sdrf = _sdrf(tmp_path)
    output = tmp_path / "multi.h5mu"
    parsed.levels[name] = _reorder(ions, [0, 1])
    with pytest.raises(ValueError, match="different acquisition set"):
        write_export(parsed, sdrf, output)
    assert not output.exists()

    parsed.levels[name] = _reorder(ions, list(reversed(range(ions.obs.frame.height))))
    write_export(parsed, sdrf, output)
    data = md.read_h5mu(output)
    assert data.mod[name].obs_names.equals(data.mod["protein"].obs_names)
    expected = ions.layers[ions.primary_layer_name].quantitative_values().to_numpy().T
    np.testing.assert_equal(data.mod[name].X, expected)


def test_links_follow_the_hierarchy() -> None:
    protein = _modality(
        "protein", "protein_group", {"protein_group": ["P1"], "protein_ids": ["P1"]}, ["R1", "R2"]
    )
    peptide = _modality(
        "peptide", "sequence", {"sequence": ["PEPTIDE"], "protein_group": ["P1"]}, ["R1", "R2"]
    )
    form = _modality(
        "peptidoform",
        "peptidoform",
        {"peptidoform": ["PEPTIDE"], "sequence": ["PEPTIDE"]},
        ["R2", "R1"],
    )
    ion = _modality(
        "peptidoform_ion",
        "peptidoform_ion",
        {"peptidoform_ion": ["PEPTIDE/2"], "peptidoform": ["PEPTIDE"], "sequence": ["PEPTIDE"]},
        ["R1", "R2"],
    )
    links = feature_mapping(
        {"protein": protein, "peptide": peptide, "peptidoform": form, "peptidoform_ion": ion}
    )
    assert links.dtype == bool
    assert links[0, 1] and links[1, 0]
    assert links[1, 2] and links[2, 1]
    assert links[2, 3] and links[3, 2]

    ion.var["peptidoform"] = ["OTHER"]
    with pytest.raises(ValueError, match="has 'peptidoform' values absent"):
        feature_mapping(
            {"protein": protein, "peptide": peptide, "peptidoform": form, "peptidoform_ion": ion}
        )
