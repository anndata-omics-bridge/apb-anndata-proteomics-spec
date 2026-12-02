"""ALPHA, for testing the draft only: write an AnnData-Proteomics-Spec 0.5.0 artifact from APB levels.

The specification is a draft and this output format will change. Not affiliated with or endorsed
by HUPO-PSI.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import replace
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import cast

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import polars as pl
from apb2.api import (
    JsonValue,
    ParsedLevel,
    ParsedLevels,
    ParseRuleCompiler,
    QuantificationLevel,
    read_parsed_levels,
)
from apb_catalog.api import DataCatalog

from apb_anndata_proteomics_spec.assays import Assays
from apb_anndata_proteomics_spec.features import FEATURE_KEYS, feature_mapping, feature_table


def _search_parameters(parsed: ParsedLevels) -> dict[str, JsonValue]:
    provenance = parsed.uns.get("provenance")
    if isinstance(provenance, dict):
        search = provenance.get("search_parameters")
        if isinstance(search, dict):
            parameters = search.get("parameters")
            if isinstance(parameters, dict):
                return parameters
    return {}


def _text(parameters: dict[str, JsonValue], *keys: str) -> str:
    for key in keys:
        value = parameters.get(key)
        if isinstance(value, str) and value.strip():
            return value.strip()
    return ""


def _dataset_metadata(
    parsed: ParsedLevels,
    sdrf: Path,
    search_engine: str,
    search_engine_version: str,
    search_database: str,
) -> dict[str, JsonValue]:
    parameters = _search_parameters(parsed)
    recorded_engine = _text(parameters, "search_engine")
    vendor = _text(parameters, "software_name")
    engine = (search_engine or recorded_engine or vendor).strip().lower()
    recorded_version = (
        _text(parameters, "search_engine_version") if engine == recorded_engine.lower() else ""
    )
    if not recorded_version and engine == vendor.lower():
        recorded_version = _text(parameters, "software_version")
    engine_version = (search_engine_version or recorded_version).strip()
    if not engine or not engine_version:
        raise ValueError("search engine and version are required; supply parameters or both values")
    return {
        "miape_anndata_spec": "0.5.0",
        "search_engine": engine,
        "search_engine_version": engine_version,
        "labeling_type": "LFQ",
        "loader": "anndata-proteomics-spec",
        "loader_version": version("apb-anndata-proteomics-spec"),
        "loaded_at": datetime.now(UTC).isoformat(),
        "sdrf_file": sdrf.name,
        **({"search_database": search_database} if search_database else {}),
    }


def _provenance(
    parsed: ParsedLevels, sources: dict[str, dict[str, JsonValue]], loader_version: JsonValue
) -> str:
    search = _search_parameters(parsed)
    fdr = {
        key: value
        for key, value in search.items()
        if key.startswith("ident_fdr_") and value is not None
    }
    return json.dumps(
        {
            "transformations": [
                {
                    "step": 1,
                    "accession": "PLACEHOLDER:engine_output_read",
                    "name": "Read engine output",
                    "input_layer": None,
                    "output_layer": "raw",
                    "software": "anndata-proteomics-spec",
                    "software_version": loader_version,
                    "params": {"levels": sources, **fdr},
                }
            ]
        },
        allow_nan=False,
    )


def _modality(
    name: QuantificationLevel, level: ParsedLevel, catalog: DataCatalog, assays: Assays
) -> tuple[ad.AnnData, dict[str, JsonValue]]:
    if len(level.obs.key_columns) != 1 or not level.obs.frame.height:
        raise ValueError(f"{name} requires a non-empty, single acquisition key for LFQ export")
    runs = level.obs.frame[level.obs.key_columns[0]].cast(pl.String)
    if runs.null_count():
        raise ValueError(f"{name} has observations without an acquisition key")
    obs = assays.observations(runs.to_list())
    var, keep = feature_table(name, level, catalog)
    layer_name = catalog.levels[name].layers.name("raw")
    layer = level.layers[layer_name]
    matrix = layer.quantitative_values().to_numpy().T[:, keep].astype(np.float64, copy=False)
    modality = ad.AnnData(X=matrix, obs=obs, var=var, layers={"raw": matrix}, uns={"level": name})
    return modality, {
        "source_layer": layer_name,
        "decoys_removed": level.var.frame.height - len(keep),
    }


def _container(modalities: dict[str, ad.AnnData], metadata: dict[str, JsonValue]) -> md.MuData:
    obs = cast(pd.DataFrame, next(iter(modalities.values())).obs)
    for name, modality in modalities.items():
        if set(modality.obs_names) != set(obs.index):
            raise ValueError(
                f"{name} has a different acquisition set; export the levels separately"
            )
        if not modality.obs_names.equals(obs.index):
            modalities[name] = modality[obs.index].copy()
    links = feature_mapping(modalities)
    # MuData 0.4 combines observation indices by union. Equal indices make that union
    # identical to the required inner join, and use the same order in every modality.
    result = md.MuData(modalities)
    result.obs = obs.copy()
    result.uns.update(metadata, level="multi", linkage_convention="varp")
    result.varp["feature_mapping"] = links
    return result


def write_export(
    parsed: ParsedLevels,
    sdrf: Path,
    output: Path,
    *,
    search_engine: str = "",
    search_engine_version: str = "",
    search_database: str = "",
) -> None:
    """Export label-free APB levels as one new AnnData-Proteomics-Spec 0.5.0 artifact.

    Args:
        parsed: An APB2 result, or the selected subset of its levels.
        sdrf: SDRF with per-acquisition metadata and explicit ontology accessions.
        output: New .h5ad for one level or .h5mu for several aligned levels.
        search_engine: Override for the engine name in APB2 parameter provenance.
        search_engine_version: Override for the engine version in that provenance.
        search_database: Name or stable identifier of the searched database.

    Raises:
        ValueError: The result or the SDRF is missing data required for export.
        OSError: The artifact cannot be written.
    """
    levels = tuple(name for name in FEATURE_KEYS if name in parsed.levels)
    if not levels or len(levels) != len(parsed.levels):
        raise ValueError(
            f"expected spec levels from {list(FEATURE_KEYS)}, found {list(parsed.levels)}"
        )
    suffix = ".h5ad" if len(levels) == 1 else ".h5mu"
    if output.suffix != suffix:
        raise ValueError(f"the selected levels require {suffix}")
    if output.exists():
        raise FileExistsError(f"refusing to overwrite {output}")

    metadata = _dataset_metadata(
        parsed, sdrf, search_engine, search_engine_version, search_database
    )
    catalog = DataCatalog(parsed, "anndata_spec_alpha")
    assays = Assays(sdrf)
    modalities: dict[str, ad.AnnData] = {}
    sources: dict[str, dict[str, JsonValue]] = {}
    for name in levels:
        modalities[name], sources[name] = _modality(name, parsed.levels[name], catalog, assays)
    metadata["quantification_provenance"] = _provenance(parsed, sources, metadata["loader_version"])

    artifact: ad.AnnData | md.MuData
    if len(modalities) > 1:
        artifact = _container(modalities, metadata)
    else:
        artifact = next(iter(modalities.values()))
        artifact.uns.update(metadata)
        if "protein" not in modalities:
            artifact.var = cast(pd.DataFrame, artifact.var).drop(
                columns="protein_group", errors="ignore"
            )

    with (
        TemporaryDirectory(dir=output.parent) as directory,
        ad.settings.override(allow_write_nullable_strings=True),
    ):
        temporary = Path(directory) / output.name
        artifact.write(temporary, compression="gzip")
        output.hardlink_to(temporary)


def main() -> int:
    """Run the AnnData-Proteomics-Spec exporter."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="APB result or vendor report")
    parser.add_argument("output", type=Path, help="new .h5ad (one level) or .h5mu (several levels)")
    parser.add_argument(
        "--sdrf", type=Path, required=True, help="LFQ SDRF with ontology accessions"
    )
    parser.add_argument(
        "--params",
        type=Path,
        action="append",
        help="vendor parameters for a report; repeat for a tool that writes two",
    )
    parser.add_argument("--software", help="APB2 vendor rule for a report")
    parser.add_argument(
        "--level", choices=tuple(FEATURE_KEYS), action="append", help="repeat to select levels"
    )
    parser.add_argument("--search-engine", default="", help="override the recorded search engine")
    parser.add_argument(
        "--search-engine-version", default="", help="override the recorded engine version"
    )
    parser.add_argument(
        "--search-database", default="", help="searched sequence database identifier"
    )
    args = parser.parse_args()
    levels = cast(list[QuantificationLevel] | None, args.level)

    try:
        if args.params is None and args.software is None:
            parsed = read_parsed_levels(args.input)
        else:
            parsed = (
                ParseRuleCompiler.detect(
                    args.input,
                    tuple(cast(list[Path], args.params)) if args.params else None,
                    levels or FEATURE_KEYS,
                    software=args.software,
                )
                .compile()
                .parse()
            )
        if levels:
            missing = set(levels) - parsed.levels.keys()
            if missing:
                raise ValueError(f"input does not contain the requested levels {sorted(missing)}")
        selected = levels or [name for name in FEATURE_KEYS if name in parsed.levels]
        parsed = replace(parsed, levels={name: parsed.levels[name] for name in selected})
        write_export(
            parsed,
            args.sdrf,
            args.output,
            search_engine=args.search_engine,
            search_engine_version=args.search_engine_version,
            search_database=args.search_database,
        )
    except (OSError, LookupError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")
    return 0
