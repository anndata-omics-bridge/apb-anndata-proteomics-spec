# APB AnnData Proteomics Spec — agent rules

The closest `AGENTS.md` wins. Explicit user instructions override this file.

## Public repository

- This repository is public and implements the 0.5.0 draft, publicly circulated for implementation in [AnnData-Proteomics-Spec](https://github.com/HUPO-PSI/AnnData-Proteomics-Spec)
- Earlier drafts were internal to their working group: never put their content, field discussion or export here, in docs or in commit messages. The earlier history is in the private `apb-miape-archive`
- No PyPI release or Pages site yet
- Alpha, for testing and drafting: README, docs and `--help` say so, and that it is not affiliated with HUPO-PSI; keep it that way until the specification is released

## What the package is

- `src/apb_anndata_proteomics_spec/catalogue/` defines the `anndata_spec_alpha` set (prefix `aps:`) for the 0.5.0 exporter. `src/apb_anndata_proteomics_spec/exporter.py` implements the `anndata-proteomics-spec` command.
- [Catalog coverage](docs/catalogue.md) and [export usage](docs/export.md) document the 0.5.0 implementation.
- Every problem met while implementing the draft gets one short item in [draft comments](docs/draft_comments.md), for the comment to the working group.
- Tests use only the sibling packages' `api` modules and their command lines

## Verified commands

| Task | Command |
| --- | --- |
| Synchronize | `uv sync --group dev` |
| Format | `.venv/bin/ruff format src tests && .venv/bin/ruff check --fix src tests` |
| Lint | `.venv/bin/ruff check src tests` |
| Typecheck | `.venv/bin/pyright` |
| Dependencies | `.venv/bin/deptry .` |
| Tests | `.venv/bin/pytest --cov --cov-branch` |
| Build | `uv build && .venv/bin/twine check dist/*` |
| Full gate | `make check` |

## Code conventions

- Fully annotate every function and method in `src/` and `tests/`, including
  private functions, callbacks, generators, fixtures, and special methods.
- Standard Pyright strict and Ruff are mandatory. Do not create baselines,
  blanket exclusions, file-wide ignores, or unqualified `# type: ignore`.
- Ruff is the sole formatter and linter. Do not add Black, isort, Flake8, mypy,
  or another overlapping formatter/type checker.
- Keep `__init__.py` empty and import public objects from their defining modules.
- Use Google-style docstrings for public APIs and the configured 100-character
  line length.

## Dependency rules

### Required

- Declare every imported runtime dependency directly in `[project.dependencies]`.
- Put tests, linting, typing, building, and documentation tools in dependency
  groups; optional user-facing capabilities belong in extras.
- Update `pyproject.toml` and run `make check`; the repository commits no `uv.lock`.

### Recommended

- Prefer the standard library, then an existing direct dependency, then a small,
  maintained, typed dependency.
- Keep source independent of test, build, documentation, and CLI-only packages.

### Forbidden

- Depend on unpinned branches or undeclared transitive dependencies.
- Add parallel manifests, lockfiles, formatters, type checkers, or test runners.
- Silence a dependency or typing defect instead of fixing its source.

## Workflow

1. Preserve unrelated worktree changes.
2. Add or update focused tests with each behavioral change.
3. Run the smallest relevant check while iterating.
4. Run `make check` before handoff and report its actual result.

## Output style

Every reply must follow the output style that `outputStyle` selects in [settings.json](/Users/wolski/.claude/settings.json), currently [Answer-first](/Users/wolski/.claude/output-styles/answer-first.md). Read that file if your harness does not load it. No exceptions for long, investigative or follow-up replies.
