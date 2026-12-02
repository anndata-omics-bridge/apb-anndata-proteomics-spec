"""Installing the package registers the set with apb-catalog and the ``anndata-proteomics-spec`` command."""

from __future__ import annotations

import polars as pl
from apb_catalog.api import sets

from conftest import run


def test_apb_catalog_lists_the_set_with_its_requirements() -> None:
    """The set comes from this package's entry point, not from apb-catalog's own data."""
    listed = sets().filter(pl.col("set") == "anndata_spec_alpha")
    assert listed.height == 1
    assert listed.get_column("has_requirements").item()
    assert listed.get_column("entries").item() > 0


def test_the_exporter_command_takes_the_sdrf() -> None:
    shown = run("anndata-proteomics-spec", "--help")
    assert shown.returncode == 0, shown.stderr
    assert "--sdrf" in shown.stdout
