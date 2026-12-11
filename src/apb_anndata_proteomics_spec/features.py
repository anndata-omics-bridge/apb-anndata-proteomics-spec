"""AnnData-Proteomics-Spec feature fields, target filtering, and cross-modality links."""

from __future__ import annotations

import re
from typing import cast

import numpy as np
import pandas as pd
from anndata import AnnData
from apb2.api import ParsedLevel, QuantificationLevel
from apb_catalog.api import DataCatalog
from scipy.sparse import csr_matrix

FEATURE_KEYS: dict[QuantificationLevel, str] = {
    "protein": "protein_group",
    "peptide": "sequence",
    "peptidoform": "peptidoform",
    "peptidoform_ion": "peptidoform_ion",
}
_FIELDS = {
    "protein": ("protein_ids", "gene_name", "organism", "protein_description", "n_peptides_used"),
    "peptide": ("protein_group", "protein_ids", "is_unique", "n_psms"),
    "peptidoform": ("protein_group", "protein_ids", "sequence", "is_unique", "n_psms"),
    "peptidoform_ion": (
        "protein_group",
        "protein_ids",
        "peptidoform",
        "sequence",
        "charge",
        "is_unique",
        "n_psms",
    ),
}
_LINKS = {
    "peptide": (("protein", "protein_group"),),
    "peptidoform": (("peptide", "sequence"), ("protein", "protein_group")),
    "peptidoform_ion": (
        ("peptidoform", "peptidoform"),
        ("peptide", "sequence"),
        ("protein", "protein_group"),
    ),
}
# Keys a vendor and apb-fasta can both answer: the vendor's own field first, then apb-fasta's.
_SHARED = frozenset({"protein_ids", "is_unique"})
_APB_FASTA = "apb-fasta"
_DECOY = re.compile(r"^(?:rev(?:erse)?_|decoy_|xxx_)+", re.IGNORECASE)
_CONTAMINANT = re.compile(r"^(?:con__|cont_)+", re.IGNORECASE)


def _tokens(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


def _accessions(value: str) -> str:
    accessions: dict[str, None] = {}
    for token in _tokens(value):
        if _DECOY.match(token):
            continue
        member = _CONTAMINANT.sub("", token)
        if member.startswith(("sp|", "tr|", "ref|")):
            member = member.split("|")[1]
        if member and not any(character.isspace() or character == "|" for character in member):
            accessions[member] = None
        else:
            raise ValueError(f"invalid protein accession {token!r}")
    return ";".join(accessions)


def _decoys(level: ParsedLevel, var: pd.DataFrame) -> pd.Series:
    flag = level.var.frame.get_column("apb_Decoy", default=None)
    flags = pd.Series(False if flag is None else flag.fill_null(False).to_list(), index=var.index)
    group = cast(pd.Series, var.get("protein_group", pd.Series("", index=var.index)))
    tokens = group.fillna("").map(_tokens)
    return flags | tokens.map(lambda sequence: bool(sequence) and all(map(_DECOY.match, sequence)))


def _identity(var: pd.DataFrame, key: str) -> None:
    values = cast(pd.Series, var[key])
    if values.isna().any() or values.eq("").any() or not values.is_unique:
        raise ValueError(f"{key} must be populated and unique")
    var.index = pd.Index(values, name=None)
    # Pandas inherits the source series name when building an Index.
    var.index.name = None


def feature_table(
    name: QuantificationLevel, level: ParsedLevel, catalog: DataCatalog
) -> tuple[pd.DataFrame, np.ndarray[tuple[int], np.dtype[np.intp]]]:
    """Return the canonical feature table and retained APB feature positions."""
    key = FEATURE_KEYS[name]
    columns = _catalog_columns(catalog, name, (key, *_FIELDS[name], "q_value"))
    if key not in columns:
        raise ValueError(f"{name} requires the catalog field {key!r}")
    features = pd.DataFrame(columns)
    keep = np.flatnonzero(~_decoys(level, features).to_numpy(dtype=bool))
    if not len(keep):
        raise ValueError(f"{name} contains no target features")
    var = features.iloc[keep].copy()
    _identity(var, key)
    _annotate_accessions(var, name)
    _confidence(var)
    if name == "peptidoform" and (
        "sequence" not in var or cast(pd.Series, var["sequence"]).isna().any()
    ):
        raise ValueError("peptidoform requires the bare sequence of every feature")
    if name == "peptidoform_ion":
        _ion_identity(var)
    if name == "protein" and "apb_Contaminant" in level.var.frame.columns:
        var["is_contaminant"] = level.var.frame["apb_Contaminant"].to_numpy()[keep]
    return var, keep


def _catalog_columns(
    catalog: DataCatalog, name: QuantificationLevel, keys: tuple[str, ...]
) -> dict[str, list[object]]:
    """The values of each key the level answers. A key of ``_SHARED`` reads the vendor's own
    field, by its name, where the level holds one; else the key, which then names apb-fasta's
    field alone."""
    fields = catalog.levels[name].var
    vendor = _vendor_fields(catalog, name)
    columns: dict[str, list[object]] = {}
    for key in keys:
        values = fields.get(f"v:{vendor[key]}" if key in vendor else f"aps:{key}")
        if values is not None:
            columns[key] = values.to_list()
    return columns


def _vendor_fields(catalog: DataCatalog, name: QuantificationLevel) -> dict[str, str]:
    """The name of the vendor's own field for each ``_SHARED`` key the level holds: a present
    field of the catalog whose source is not apb-fasta."""
    return {
        row["key"]: row["name"]
        for row in catalog.fields().iter_rows(named=True)
        if row["level"] == name
        and row["present"]
        and row["key"] in _SHARED
        and row["source"] != _APB_FASTA
    }


def _annotate_accessions(var: pd.DataFrame, name: str) -> None:
    if "protein_ids" in var:
        values = var["protein_ids"].fillna("").map(_accessions)
        var["protein_ids"] = values.where(values.ne(""))
    if name == "protein" and (
        "protein_ids" not in var or cast(pd.Series, var["protein_ids"]).isna().any()
    ):
        raise ValueError("protein requires protein_ids for every protein group")


def _confidence(var: pd.DataFrame) -> None:
    if "q_value" in var:
        values = cast(pd.Series, var["q_value"]).astype(float)
        if not values.dropna().between(0.0, 1.0).all():
            raise ValueError("experiment-wide q_value is outside [0, 1]")
        var["q_value"] = values
    if "is_unique" in var:
        var["is_unique"] = pd.array([_flag(value) for value in var["is_unique"]], dtype="boolean")
    for name in ("n_psms", "n_peptides_used"):
        if name in var:
            var[name] = var[name].astype("Int64")


_FLAGS = {"yes": True, "no": False, "true": True, "false": False}


def _flag(value: object) -> bool | None:
    """A vendor's boolean: MaxQuant writes yes or no, Spectronaut True or False."""
    if value is None or value is pd.NA or (isinstance(value, float) and np.isnan(value)):
        return None
    if isinstance(value, bool | np.bool_):
        return bool(value)
    flag = _FLAGS.get(str(value).strip().lower())
    if flag is None:
        raise ValueError(f"is_unique value {value!r} is not yes/no or true/false")
    return flag


def _ion_identity(var: pd.DataFrame) -> None:
    ions = cast(pd.Series, var["peptidoform_ion"])
    parts = ions.str.extract(r"^(.+)/([1-9][0-9]*)$")
    suffix = parts[1].astype("Int64")
    if suffix.isna().any():
        raise ValueError("peptidoform_ion requires a positive /z suffix")
    # APB2 can drop a constant vendor charge, but the canonical ion always carries it.
    charges = cast(pd.Series, var.get("charge", suffix)).astype("Int64")
    if not charges.fillna(suffix).eq(suffix).all():
        raise ValueError("charge must match the positive /z suffix of peptidoform_ion")
    forms = cast(pd.Series, var.get("peptidoform", parts[0]))
    if not forms.fillna(parts[0]).eq(parts[0]).all():
        raise ValueError("peptidoform must match the ion sequence without its charge")
    var["charge"] = suffix
    var["peptidoform"] = parts[0]


def _parents(source: AnnData, target: AnnData, key: str) -> pd.Series:
    parent_ids = target.var_names.to_list()
    if key == "protein_group":
        groups = cast(
            pd.Series, source.var.get(key, pd.Series(None, index=source.var_names, dtype=object))
        )
        groups = groups.where(groups.isin(parent_ids))
        source.var[key] = groups.astype("category")
        # A group-specific flag read through the catalog, the vendor's or apb-fasta's, wins over
        # the computed one.
        if "protein_ids" in source.var and "is_unique" not in source.var:
            _annotate_uniqueness(source, target, groups)
        return groups
    if key not in source.var:
        raise ValueError(f"{source.uns['level']} requires {key!r} to link to {target.uns['level']}")
    values = cast(pd.Series, source.var[key])
    if not values.isin(parent_ids).all():
        raise ValueError(
            f"{source.uns['level']} has {key!r} values absent from {target.uns['level']}"
        )
    return values


def _annotate_uniqueness(source: AnnData, target: AnnData, groups: pd.Series) -> None:
    mapped = source.var["protein_ids"]
    members = groups.map(cast(pd.Series, target.var["protein_ids"]))
    values = [
        set(peptide.split(";")).issubset(protein.split(";"))
        if isinstance(peptide, str) and isinstance(protein, str)
        else pd.NA
        for peptide, protein in zip(mapped, members, strict=True)
    ]
    if any(value is not pd.NA for value in values):
        source.var["is_unique"] = pd.array(values, dtype="boolean")


def feature_mapping(modalities: dict[str, AnnData]) -> csr_matrix:
    """Build the symmetric boolean matrix over coarse-to-fine concatenated features."""
    offsets: dict[str, int] = {}
    size = 0
    for name, modality in modalities.items():
        offsets[name] = size
        size += modality.n_vars

    rows: list[np.ndarray[tuple[int], np.dtype[np.intp]]] = []
    columns: list[np.ndarray[tuple[int], np.dtype[np.intp]]] = []
    for name, source in modalities.items():
        n_links = 0
        for target_name, key in _LINKS.get(name, ()):
            if target_name not in modalities:
                continue
            target = modalities[target_name]
            parents = _parents(source, target, key)
            positions = np.flatnonzero(parents.notna().to_numpy())
            mapped = target.var_names.get_indexer(parents.iloc[positions])
            rows.append(positions + offsets[name])
            columns.append(mapped + offsets[target_name])
            n_links += len(positions)
        if name != "protein" and not n_links:
            raise ValueError(f"{name} has no links to a coarser modality")

    row = np.concatenate(rows)
    column = np.concatenate(columns)
    shape = (size, size)
    directed = csr_matrix((np.ones(row.size, dtype=bool), (row, column)), shape=shape)
    return directed.maximum(directed.T).tocsr()
