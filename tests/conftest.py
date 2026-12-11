"""Synthetic inputs, result builders and command runners: small, fully known, no real data."""

from __future__ import annotations

import csv
import io
import json
import subprocess
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from importlib import resources
from pathlib import Path
from typing import Any, cast

import anndata as ad
import mudata as md
import polars as pl
import pytest
from apb2.api import (
    JsonValue,
    ParsedLevel,
    ParsedLevels,
    UnsJsonCodec,
    packaged_rule_declarations,
)
from apb_catalog.api import rule_coverage

# Synthetic DIA-NN 1.8.1 report.
COLUMNS = (
    "Run",
    "Modified.Sequence",
    "Stripped.Sequence",
    "Precursor.Charge",
    "Precursor.Id",
    "Protein.Group",
    "Protein.Ids",
    "Protein.Names",
    "Genes",
    "Precursor.Quantity",
    "Precursor.Normalised",
    "Q.Value",
    "Global.Q.Value",
    "Lib.Q.Value",
    "PEP",
    "RT",
    "PG.MaxLFQ",
    "PG.Q.Value",
    "Lib.PG.Q.Value",
    "Global.PG.Q.Value",
)
RUNS = ("run_A1", "run_A2", "run_B1", "run_B2")
# Modified sequence and protein group. Covers a fixed modification, a contaminant, a
# UniProt "db|ACC|NAME" member, a marker-prefixed contaminant and a two-member group.
PRECURSORS = (
    ("PEPTIDEK", "P1"),
    ("AAC(UniMod:4)LLK", "sp|P2|P2_HUMAN"),
    ("YEASTPEPK", "P3"),
    ("CONTPEPK", "Cont_P4"),
    ("SHAREDK", "P5;CON__P6"),
    ("LASTPEPK", "P7"),
)


@dataclass(frozen=True, slots=True)
class DiannInput:
    """A synthetic DIA-NN report and its log."""

    report: Path
    log: Path


def _observed(run: int, precursor: int) -> bool:
    """Whether a precursor is reported in a run; one in five cells is absent."""
    return (run + precursor) % 5 != 4


def write_diann(folder: Path) -> DiannInput:
    """Write a DIA-NN 1.8.1 report and log without match-between-runs."""
    rows = ["\t".join(COLUMNS)]
    for run_index, run in enumerate(RUNS):
        for index, (modified, group) in enumerate(PRECURSORS):
            if not _observed(run_index, index):
                continue
            stripped = modified.replace("(UniMod:4)", "")
            scale = (run_index + 1) * (index + 1)
            values = (
                run,
                modified,
                stripped,
                2,
                f"{modified}2",
                group,
                group,
                group,
                f"G{index}",
                1000.0 * scale,
                900.0 * scale,
                0.001 * (index + 1),
                0.002 * (index + 1),
                0.0,
                0.01 * (index + 1),
                10.0 + index,
                500.0 * (index + 1),
                0.0001 * (index + 1) * (run_index + 1),
                0.0,
                0.001 * (index + 1),
            )
            rows.append("\t".join(str(value) for value in values))
    report = folder / "report.tsv"
    report.write_text("\n".join(rows) + "\n", encoding="utf-8")
    log = folder / "report.log.txt"
    log.write_text(
        "DIA-NN 1.8.1 (Data-Independent Acquisition by Neural Networks)\ndiann --unimod4\n",
        encoding="utf-8",
    )
    return DiannInput(report=report, log=log)


@pytest.fixture
def diann(tmp_path: Path) -> DiannInput:
    """A synthetic DIA-NN run without match-between-runs."""
    return write_diann(tmp_path)


def run(tool: str, *argv: str) -> subprocess.CompletedProcess[str]:
    """Run one of the environment's commands, ``apb-catalog`` or ``anndata-proteomics-spec``."""
    executable = Path(sys.executable).parent / tool
    return subprocess.run(
        [str(executable), *argv], capture_output=True, text=True, check=False, timeout=600
    )


def apb_part(namespace: Mapping[str, Any]) -> dict[str, Any]:
    """One stored APB part, decoded."""
    codec = UnsJsonCodec()
    return cast(dict[str, Any], codec.decode(namespace, codec.storage(namespace)))


def export_sources(adata: ad.AnnData | md.MuData) -> dict[str, Any]:
    """The APB source of every entry the export wrote into one AnnData."""
    owners = [
        value["apb"] for value in adata.uns.values() if isinstance(value, dict) and "apb" in value
    ]
    part = apb_part(owners[0] if owners else adata.uns["apb"])
    return cast(dict[str, Any], part["export"]["provenance"]["sources"])


# The set's own tables, read as plain CSV rows.
def _catalogue_rows(table: str) -> list[dict[str, str]]:
    text = (
        resources.files("apb_anndata_proteomics_spec.catalogue")
        .joinpath(f"{table}.csv")
        .read_text("utf-8")
    )
    return list(csv.DictReader(io.StringIO(text)))


@cache
def _version_patterns() -> dict[tuple[str, str], str]:
    """Each software version, as entries label it, to the version pattern of its APB2 rule."""
    rows = rule_coverage("anndata_spec_alpha").select(
        "software", "version", "software_version_pattern"
    )
    return {
        (software, version): pattern for software, version, pattern in rows.unique().iter_rows()
    }


def catalogue_entries() -> list[dict[str, Any]]:
    """The set's entries, one per ``fields.csv`` row: its entry id ``<source>/<version>/<level>/
    <slot>/<layer or table>/<column>`` and key, with the id's parts as ``source``, ``version``,
    ``level``, ``location``, ``table`` and ``reference``, and its versions' patterns as a list
    (``*`` every version of the source)."""
    patterns = _version_patterns()
    entries: list[dict[str, Any]] = []
    for row in _catalogue_rows("fields"):
        entry_id = f"{row['source']}/{row['location']}/{row['name']}"
        source, version, level, location, key, column = entry_id.split("/")
        entries.append(
            {
                "entry_id": entry_id,
                "key": row["key"],
                "basis": row["basis"],
                "evidence_url": row["evidence_url"],
                "source": source,
                "version": version,
                "level": level,
                "location": location,
                "table": key if location == "varm" else None,
                "reference": key if location == "layers" else column,
                "software_version_pattern": [
                    pattern
                    for (software, label), pattern in patterns.items()
                    if software == source and version in ("*", label)
                ],
            }
        )
    return entries


def writer(entry: Mapping[str, Any]) -> str:
    """Who writes an entry's field: ``apb-fasta`` for its own entries, ``apb2`` for a
    ``ProForma_`` or ``apb_`` column APB2 fixes, else ``vendor``."""
    if entry["source"] == "apb-fasta":
        return "apb-fasta"
    if entry["reference"].startswith(("ProForma_", "apb_")):
        return "apb2"
    return "vendor"


def vendor_entries() -> list[dict[str, Any]]:
    """The entries of the vendors' own fields, not those APB2 or an app writes."""
    return [entry for entry in catalogue_entries() if writer(entry) == "vendor"]


def entries_for(rule: str, level: str) -> list[dict[str, Any]]:
    """The vendor entries reviewed for one packaged rule level: its software and version."""
    software, pattern = rule_version(rule, level)
    return [
        entry
        for entry in vendor_entries()
        if entry["source"] == software
        and pattern in entry["software_version_pattern"]
        and entry["level"] == level
    ]


# APB2's packaged rules, as conversion stores them.
@cache
def _declarations() -> dict[tuple[str, str], tuple[str, ...]]:
    return packaged_rule_declarations()


def declared_rule_json(rule: str, level: str) -> str:
    """A ``rule_json`` string exactly as conversion stores it for the first variant."""
    return _declarations()[(rule, level)][0]


def effective_rule(rule: str, level: str) -> dict[str, Any]:
    """The first effective rule one packaged rule level selects."""
    return cast(dict[str, Any], json.loads(declared_rule_json(rule, level)))


def packaged_rule_levels() -> list[tuple[str, str]]:
    """Every packaged (rule, level)."""
    return list(_declarations())


def rule_version(rule: str, level: str) -> tuple[str, str]:
    """The software name and version pattern one packaged rule level declares."""
    declared = effective_rule(rule, level)
    return str(declared["software_name"]), str(declared["software_version_pattern"])


def rule_of(software: str, pattern: str, level: str) -> str:
    """The packaged rule that declares a software version pattern on a level."""
    return next(
        rule
        for rule, found in packaged_rule_levels()
        if found == level and rule_version(rule, found) == (software, pattern)
    )


def declared_var_column(rule: str, level: str, name: str) -> dict[str, Any]:
    """One var column's declaration, as the first effective rule of a level states it."""
    columns = cast(list[dict[str, Any]], effective_rule(rule, level)["columns"].get("var", []))
    return next(column for column in columns if column["name"] == name)


def retained_var(rule: str, level: str) -> set[str]:
    """The var columns a packaged rule level writes."""
    columns = cast(list[dict[str, Any]], effective_rule(rule, level)["columns"].get("var", []))
    return {column["name"] for column in columns}


# Synthetic APB2 results for catalogue lookups.
type VarColumns = Mapping[str, Sequence[float] | Sequence[str] | Sequence[bool]]

KEYS: dict[str, str] = {
    "peptidoform_ion": "ProForma_ion",
    "peptide": "ProForma_peptide",
    "protein": "Protein_Group",
}
DIANN_ION: VarColumns = {
    "ProForma_peptidoform": ["PEPTIDE", "PEPTIDEK"],
    "Precursor_Charge": [2.0, 3.0],
    "Protein_Group": ["P1", "P1;P2"],
    "apb_Decoy": [False, False],
}


def _level(
    level: str,
    rule_json: str,
    layers: Sequence[str],
    var: VarColumns,
    varm: Mapping[str, pl.DataFrame] | None,
) -> ParsedLevel:
    obs = pl.DataFrame({"Run": ["R1", "R2", "R3"]})
    key = KEYS[level]
    features = pl.DataFrame(
        {key: ["F1", "F2"], **{name: list(values) for name, values in var.items()}}
    )
    values = {
        name: pl.DataFrame(
            {f"c{column}": [float(offset + 1) / 10 + column] * 2 for column in range(obs.height)}
        )
        for offset, name in enumerate(layers)
    }
    uns: dict[str, JsonValue] = {"provenance": {"rule_json": rule_json}}
    return ParsedLevel.build(
        obs,
        ("Run",),
        features,
        (key,),
        {},
        primary_layer=layers[0],
        abundance=values,
        uns=uns,
        varm=varm,
    )


def result(
    rule: str,
    layers: Sequence[str],
    var: VarColumns | None = None,
    level: str = "peptidoform_ion",
    varm: Mapping[str, pl.DataFrame] | None = None,
    metadata: dict[str, JsonValue] | None = None,
) -> ParsedLevels:
    """A one-level APB2 result converted under a packaged rule."""
    rule_json = declared_rule_json(rule, level)
    return ParsedLevels(
        levels={level: _level(level, rule_json, layers, var or {}, varm)},
        uns={},
        metadata=metadata or {},
    )
