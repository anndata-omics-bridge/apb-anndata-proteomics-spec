"""Match LFQ acquisition rows and read the spec's observation metadata from SDRF."""

from __future__ import annotations

import csv
import re
from pathlib import Path, PurePosixPath

import pandas as pd

_OBS_COLUMNS = {
    "source name": "sample_id",
    "characteristics[biological replicate]": "biological_replicate",
    "comment[technical replicate]": "technical_replicate",
    "characteristics[individual]": "donor_id",
    "comment[fraction identifier]": "fraction",
    "comment[instrument]": "instrument",
    "comment[proteomics data acquisition method]": "acquisition_method",
    "comment[cleavage agent details]": "enzyme",
    "comment[sample preparation batch]": "prep_batch",
    "comment[lc batch]": "lc_batch",
}
_RAW = "comment[data file]"
_LABEL = "comment[label]"
_RAW_SUFFIX = re.compile(r"\.(?:raw|mzml|mzxml|d|wiff2?|mgf|dia)$", re.IGNORECASE)
_CURIE = re.compile(r"[A-Za-z][\w-]*:[\w.-]+")


def _sdrf_value(value: str) -> tuple[str, str]:
    fields = {
        key.strip().upper(): content.strip()
        for part in value.split(";")
        for key, separator, content in (part.partition("="),)
        if separator
    }
    name = fields.get("NT", value if not fields else "")
    accession = fields.get("AC", value if _CURIE.fullmatch(value) else "")
    return name, accession


def _required(row: dict[str, str], key: str) -> str:
    value = row.get(key, "")
    if not value or value.casefold() in {"not available", "not applicable", "na"}:
        raise ValueError(f"SDRF row {row.get(_RAW, '<unknown>')!r} requires {key!r}")
    return value


def _accession(row: dict[str, str], field: str, *sources: str) -> str:
    explicit = row.get(field) or row.get(f"factor value[{field}]", "")
    for value in (explicit, *(row.get(source, "") for source in sources)):
        _, accession = _sdrf_value(value)
        if _CURIE.fullmatch(accession):
            return accession
    return ""


def _row_metadata(row: dict[str, str], factors: tuple[str, ...]) -> dict[str, str]:
    raw = _required(row, _RAW)
    if any(character in raw for character in ";|"):
        raise ValueError(f"expected one acquisition file in SDRF, received {raw!r}")
    label, accession = _sdrf_value(_required(row, _LABEL))
    if label.casefold() not in {"lfq", "label free sample"} and accession != "MS:1002038":
        raise ValueError(f"only LFQ observations are supported, received {label!r} for {raw!r}")

    observation = {
        "raw_file": raw,
        "assay_id": raw,
        "label": "LFQ",
        **{name: row[source] for source, name in _OBS_COLUMNS.items() if row.get(source)},
    }
    _validate_replicates(row)
    observation.update(_ontology_metadata(row))
    if factors:
        values = [_sdrf_value(row.get(factor, ""))[0] for factor in factors]
        if all(values):
            if any("|" in value for value in values):
                raise ValueError(f"SDRF factor values for {raw!r} contain the condition separator")
            observation["condition"] = "|".join(values)
    return observation


def _validate_replicates(row: dict[str, str]) -> None:
    for field in ("characteristics[biological replicate]", "comment[technical replicate]"):
        value = _required(row, field)
        if re.fullmatch(r"[1-9][0-9]*", value):
            continue
        if field.startswith("characteristics") and value == "pooled":
            continue
        raise ValueError(f"invalid {field!r} {value!r} for {row[_RAW]!r}")


def _ontology_metadata(row: dict[str, str]) -> dict[str, str]:
    organism = _accession(row, "organism_ontology_term_id", "characteristics[organism]")
    assay = _accession(
        row,
        "assay_ontology_term_id",
        "technology type",
        "comment[proteomics data acquisition method]",
    )
    if re.fullmatch(r"NCBITaxon:[0-9]+", organism) is None:
        raise ValueError(f"SDRF row {row[_RAW]!r} requires an NCBITaxon organism accession")
    if re.fullmatch(r"(?:EFO|MS):[0-9]+", assay) is None:
        raise ValueError(f"SDRF row {row[_RAW]!r} requires an EFO or PSI-MS assay accession")
    metadata = {"organism_ontology_term_id": organism, "assay_ontology_term_id": assay}
    disease = _accession(row, "disease_ontology_term_id", "characteristics[disease]")
    if disease:
        if disease != "PATO:0000461" and re.fullmatch(r"MONDO:[0-9]+", disease) is None:
            raise ValueError(f"invalid disease accession {disease!r} for {row[_RAW]!r}")
        metadata["disease_ontology_term_id"] = disease
    elif organism == "NCBITaxon:9606":
        raise ValueError(f"human SDRF row {row[_RAW]!r} requires a disease accession")
    return metadata


def _run_key(filename: str) -> str:
    basename = PurePosixPath(filename.replace("\\", "/")).name
    return _RAW_SUFFIX.sub("", basename)


class Assays:
    """One SDRF table indexed by acquisition, with aliases for report run names."""

    def __init__(self, sdrf: Path) -> None:
        self._rows: dict[str, dict[str, str]] = {}
        with sdrf.open(encoding="utf-8-sig", newline="") as source:
            reader = csv.reader(source, delimiter="\t")
            headers = tuple(header.strip().lower() for header in next(reader, []))
            if not {_RAW, _LABEL} <= set(headers):
                raise ValueError("SDRF requires comment[data file] and comment[label]")
            factors = tuple(
                sorted(
                    name
                    for name in headers
                    if name.startswith("factor value[") and not name.endswith("_ontology_term_id]")
                )
            )
            if len(factors) != len(set(factors)):
                raise ValueError("SDRF factor names must be unique")
            for values in reader:
                if not values:
                    continue
                row = dict(zip(headers, (value.strip() for value in values), strict=True))
                metadata = _row_metadata(row, factors)
                key = _run_key(metadata["raw_file"])
                if key in self._rows:
                    raise ValueError(f"multiple SDRF rows match acquisition {key!r}")
                self._rows[key] = metadata
        if not self._rows:
            raise ValueError("SDRF contains no observations")

    def observations(self, runs: list[str]) -> pd.DataFrame:
        """Return canonical rows in the input order, one row per report acquisition."""
        keys = [_run_key(run) for run in runs]
        if len(keys) != len(set(keys)):
            raise ValueError("multiple APB observation rows match the same acquisition")
        missing = set(keys) - self._rows.keys()
        if missing:
            raise ValueError(f"SDRF has no rows for acquisitions {sorted(missing)}")
        obs = pd.DataFrame([self._rows[key] for key in keys])
        return obs.set_index("assay_id", drop=False).rename_axis(None)
