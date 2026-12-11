"""Per level and term of anndata_spec_alpha: how many tools supply it (any version), as a TSV and
a faceted horizontal bar chart. Run by `make coverage`:

    python scripts/plot_terms.py COVERAGE_TSV KEY_LOCATIONS_CSV OUT_DIR

COVERAGE_TSV is `apb-catalog check anndata_spec_alpha --format tsv`; KEY_LOCATIONS_CSV the set's
key_locations.csv.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl

coverage_tsv, key_locations_csv, out = (Path(arg) for arg in sys.argv[1:4])

LEVELS = ["protein", "peptide", "peptidoform", "peptidoform_ion"]
ORDER = {"required": 0, "recommended": 1, "optional": 2, "": 3}
COLORS = {"required": "#0f4a96", "recommended": "#338ced", "optional": "#84b9f3", "": "#c4c4c4"}
LABELS = {"": "no requirement set"}
INK, INK2 = "#191919", "#666666"
STARRED = {("peptidoform", "peptidoform")}

coverage = pl.read_csv(coverage_tsv, separator="\t", infer_schema=False)
terms = (
    pl.read_csv(key_locations_csv, infer_schema=False)
    .with_columns(
        pl.col("location").str.split("/").list.get(0).alias("level"),
        pl.col("requirement").fill_null(""),
    )
    .select("level", "key", "requirement")
    .unique()
)
tools = coverage.group_by("level").agg(pl.col("software").n_unique().alias("tools"))
# Per tool: the tool's own column if it has one, else a column APB2 computes, else apb-fasta's.
RANK = {"quant software": 0, "apb2": 1, "apb-fasta": 2}
per_tool = (
    coverage.filter(pl.col("present") == "true")
    .group_by("level", "key", "software")
    .agg(pl.col("supplied_by").replace_strict(RANK, return_dtype=pl.Int64).min().alias("by"))
)
supplied = per_tool.group_by("level", "key").agg(
    pl.len().alias("n_tools"),
    (pl.col("by") == 0).sum().alias("n_vendor"),
    (pl.col("by") == 1).sum().alias("n_apb2"),
    (pl.col("by") == 2).sum().alias("n_fasta"),
    pl.col("software").sort().str.join(", ").alias("which"),
)
table = (
    terms.join(supplied, on=["level", "key"], how="left")
    .join(tools, on="level", how="left")
    .with_columns(
        pl.col("n_tools").fill_null(0),
        pl.col("n_vendor").fill_null(0),
        pl.col("n_apb2").fill_null(0),
        pl.col("n_fasta").fill_null(0),
        pl.col("which").fill_null(""),
    )
    .with_columns(pl.col("requirement").replace_strict(ORDER).alias("rank"))
    .sort("level", "rank", "n_tools", descending=[False, False, True])
    .drop("rank")
)
table.select("level", "key", "requirement", "n_tools", "n_vendor", "n_apb2", "n_fasta", "tools", "which").write_csv(
    out / "terms_by_tools.tsv", separator="\t"
)

heights = [table.filter(pl.col("level") == level).height for level in LEVELS]
fig, axes = plt.subplots(
    len(LEVELS), 1, figsize=(8, 0.3 * sum(heights) + 2.2), sharex=True,
    gridspec_kw={"height_ratios": heights, "hspace": 0.45},
)
max_tools = table.get_column("tools").max()
for ax, level in zip(axes, LEVELS, strict=True):
    rows = table.filter(pl.col("level") == level)
    n = rows.get_column("tools")[0]
    labels = [f"{key}*" if (level, key) in STARRED else key for key in rows.get_column("key").to_list()][::-1]
    values = rows.get_column("n_tools").to_list()[::-1]
    vendor = rows.get_column("n_vendor").to_list()[::-1]
    apb2 = rows.get_column("n_apb2").to_list()[::-1]
    fasta = rows.get_column("n_fasta").to_list()[::-1]
    reqs = rows.get_column("requirement").to_list()[::-1]
    y = range(len(labels))
    colors = [COLORS[r] for r in reqs]
    ax.barh(y, vendor, height=0.62, color=colors, edgecolor="white", linewidth=2)
    hatched = [i for i, value in enumerate(apb2) if value]
    ax.barh(
        hatched, [apb2[i] for i in hatched], left=[vendor[i] for i in hatched], height=0.62,
        color="white", edgecolor=[colors[i] for i in hatched], hatch="////", linewidth=1.2,
    )
    dotted = [i for i, value in enumerate(fasta) if value]
    ax.barh(
        dotted, [fasta[i] for i in dotted], left=[vendor[i] + apb2[i] for i in dotted], height=0.62,
        color="white", edgecolor=[colors[i] for i in dotted], hatch="....", linewidth=1.2,
    )
    for yi, v in zip(y, values, strict=True):
        ax.text(v + 0.25, yi, str(v), va="center", fontsize=8.5, color=INK2)
    ax.set_yticks(list(y), labels, fontsize=9, color=INK)
    ax.set_title(f"{level}  ·  {n} {'tool has' if n == 1 else 'tools have'} this level", loc="left", fontsize=10, color=INK, pad=6)
    ax.axvline(n, color=INK2, linewidth=1, linestyle=(0, (2, 2)))
    ax.set_xlim(0, max_tools + 2)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#d0d0d0")
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", colors=INK2, labelsize=8.5)
    ax.grid(axis="x", color="#ececec", linewidth=0.8)
    ax.set_axisbelow(True)
axes[-1].set_xlabel("Tools supplying the term in at least one version; solid: the tool's own column, hatched: computed by APB2,\ndotted: written by apb-fasta after conversion (dashed line: tools with the level)",
                    fontsize=9, color=INK2)
handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[r]) for r in ORDER] + [
    plt.Rectangle((0, 0), 1, 1, facecolor="white", edgecolor=INK2, hatch="////"),
    plt.Rectangle((0, 0), 1, 1, facecolor="white", edgecolor=INK2, hatch="...."),
]
fig.subplots_adjust(top=1 - 1.25 / fig.get_figheight())
fig.text(0.02, 1 - 0.25 / fig.get_figheight(), "AnnData-Proteomics-Spec 0.5.0 terms supplied by APB2's packaged rules",
         ha="left", va="top", fontsize=11.5, color=INK)
fig.legend(handles, [LABELS.get(r, r) for r in ORDER] + ["computed by APB2, not a tool column", "apb-fasta, after conversion"], loc="upper left", ncol=3, frameon=False,
           fontsize=8.5, bbox_to_anchor=(0.01, 1 - 0.5 / fig.get_figheight()))
axes[-1].text(-0.2, -0.3, "* MaxQuant: ProForma_peptidoform_unlocalized, modifications at unknown positions "
              "([UNIMOD:35]?PEPTMIDEK);\n  the spec does not yet say whether its peptidoform admits that. "
              "apb-fasta's is_unique is null where the tool assigns no protein group.",
              transform=axes[-1].transAxes, ha="left", va="top", fontsize=8, color=INK2)
fig.savefig(out / "terms_by_tools.png", dpi=160, bbox_inches="tight", facecolor="white")
print(table.select("level", "key", "requirement", "n_tools", "n_vendor", "n_apb2", "n_fasta", "tools"))
