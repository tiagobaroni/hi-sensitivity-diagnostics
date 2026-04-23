# CLAUDE.md

Guide for AI assistants (Claude Code and similar) working in this repository.
Read this first before making changes.

## Project overview

**hi-sensitivity-diagnostics** is a scientific Python tool for 21cm neutral
hydrogen (HI) radio-astronomy observations. It is audit-oriented rather than
a general calibration pipeline: it decides whether adding integration time is
physically justified or whether an instrumental floor dominates.

Given a folder of reduced FITS spectra (SalsaSpectrum output), the tool
separates thermal noise from systematic effects using the decomposition

```
σ²_obs = A / τ + σ²_floor
```

and classifies the observation regime (thermal-noise-limited vs.
systematic-limited). It can also run Allan-deviation stability analysis and
compare against a cold-sky reference. Output is a PDF diagnostic report plus
a console summary.

- **Language / runtime**: Python >= 3.10
- **License**: GNU GPL v3.0
- **Status**: Beta, version 0.1.0
- **Author**: Tiago Henrique França Baroni
- **Homepage**: https://github.com/tiagobaroni/hi-sensitivity-diagnostics

## Repository layout

The repository name and the importable package directory share a name, so
the source lives one level deep. **Do not flatten this nesting** — the
inner directory is the package root.

```
hi-sensitivity-diagnostics/              # repo root
├── CITATION.cff                         # CFF v1.2.0 citation metadata
├── LICENSE                              # GPL-3.0
├── README.md                            # user-facing docs
├── pyproject.toml                       # PEP 517 build + pytest config
├── requirements.txt                     # frozen pins (see UTF-16 note below)
├── .gitignore
├── docs/
│   └── Sensitivity_Plan_example.pdf     # example output
└── hi-sensitivity-diagnostics/          # importable package / CLI root
    ├── hi-sensitivity-diagnostics.py    # CLI + main pipeline (~545 L)
    ├── options.py                       # ProcessOptions dataclass
    ├── gh_processing_utils.py           # robust stats + Allan deviation
    └── fonts/                           # DejaVuSans TTFs for PDF Unicode
```

## Source modules

All paths below are relative to the repo root.

### `hi-sensitivity-diagnostics/hi-sensitivity-diagnostics.py`

The CLI entry point and the full analysis pipeline. Key symbols:

- `main()` — argparse CLI driver (line ~496)
- `analyze_prospecting_sample(folder_path, tau_s_fixed, options, n_steps)` —
  stacks subsets, fits the `A/τ + σ²_floor` model, returns a results dict
  (line ~159)
- `analyze_cold_sky_reference(...)` — diagnostic comparison against a
  reference pointing (line ~258)
- `generate_report(...)` — writes the PDF (line ~309)
- Helpers (private, leading underscore): `_configure_pdf_fonts`,
  `_pdf_safe`, `_collect_fits_files`, `_plot_efficiency_curve`,
  `_plot_allan`

Uses `tkinter.filedialog` to prompt the user to pick a FITS folder, so the
tool needs a display (or Xvfb) to run interactively.

### `hi-sensitivity-diagnostics/options.py`

- `ProcessOptions` — a `@dataclass(frozen=True, slots=True)` holding
  `t_sys_est`, `integ_time_est`, `n_pol`, `enbw_factor` with a `validate()`
  method.
- `with_overrides(base, **kwargs)` — controlled immutable override helper
  (uses `dataclasses.replace` and re-validates).
- `DEFAULT_PROCESS_OPTIONS` — module-level default instance.

### `hi-sensitivity-diagnostics/gh_processing_utils.py`

Side-effect-free statistical utilities:

- `compute_mad_sigma(data)` — robust σ via 1.4826 × MAD
- `compute_robust_location_scale(data)` — returns `(median, mad_sigma)`
- `compute_allan_deviation(series, tau0, max_m, n_points)` — returns a dict
  with `taus`, `adev`, and the optimal τ

## Install, build, run

### Install

```bash
pip install .                                # editable-style, from repo root
pip install git+https://github.com/tiagobaroni/hi-sensitivity-diagnostics.git
```

The build backend is `setuptools.build_meta` (see `pyproject.toml`).

### Run the CLI

The main script uses a hyphenated filename, so it can only be executed as a
script — it is not importable as a Python module. Run it from the inner
package directory so the sibling `import options` / `import
gh_processing_utils` statements resolve:

```bash
cd hi-sensitivity-diagnostics
python hi-sensitivity-diagnostics.py <tau_s> <sigma_target> <n_planned> [flags]
```

Positional arguments:

| arg            | type  | meaning                                    |
| -------------- | ----- | ------------------------------------------ |
| `tau_s`        | float | integration time per file [s]              |
| `sigma_target` | float | target RMS [K]                             |
| `n_planned`    | int   | initial planned sample count               |

Optional flags:

| flag          | default | meaning                                             |
| ------------- | ------- | --------------------------------------------------- |
| `--n_max`     | 100     | maximum allowed sample count                        |
| `--steps`     | 10      | efficiency audit resolution                         |
| `--allan`     | off     | compute Allan deviation (total-power time series)   |
| `--cold_sky`  | None    | path to cold-sky reference FITS directory           |

On launch a tkinter dialog asks for the FITS folder. The tool writes
`Sensitivity_Plan_<folder>.pdf` to the current directory (PNG intermediates
are cleaned up after embedding).

## Dependencies

Source of truth is `pyproject.toml`:

- `numpy >= 2.4.2`
- `scipy >= 1.17.0`
- `astropy >= 7.2.0`
- `matplotlib >= 3.10.8`
- `fpdf2 >= 2.8.5`
- `PyYAML >= 6.0.3`
- `requests >= 2.32.5`
- `SalsaSpectrum` — pinned to a specific GitHub commit
  (`git+https://github.com/tiagobaroni/SalsaSpectrum.git@67a86b3...`); not on
  PyPI.

`requirements.txt` is a frozen pin list but is **UTF-16 encoded** (BOM +
null-padded bytes). Tools that expect UTF-8 will see garbled content;
prefer `pyproject.toml` for dependency information. If you need a clean
copy: `iconv -f UTF-16 -t UTF-8 requirements.txt`.

## Testing & tooling

- `pytest` is declared in `pyproject.toml`
  (`[tool.pytest.ini_options]`, `testpaths = ["tests"]`), but the `tests/`
  directory does not exist yet. **There is no runnable test suite.** Do not
  report "tests pass" unless you have actually added tests.
- No linters, formatters, type checkers, or pre-commit hooks are
  configured (no `ruff`, `black`, `mypy`, `.pre-commit-config.yaml`).
- No CI: no `.github/workflows/`, `Makefile`, `tox.ini`, or `noxfile.py`.

If you add tests, place them in `tests/` at the repo root so pytest's
`testpaths` resolves them.

## Code conventions

Follow the patterns already established in the source files:

- `from __future__ import annotations` at the top of every module (PEP 563).
- Absolute imports by plain module name (`from options import ProcessOptions`,
  `import gh_processing_utils as utils`). These resolve because the script
  is run from inside the package directory; preserve that working
  assumption.
- Google-style docstrings with `Args:`, `Returns:`, and `Notes:` blocks.
- Full PEP 484 type hints on public functions, including return types.
- Naming: `snake_case` for functions and variables, `PascalCase` for
  classes, leading underscore for private helpers.
- Config objects use `@dataclass(frozen=True, slots=True)` and expose a
  `validate()` method; mutate via `dataclasses.replace` helpers, not
  in-place assignment.
- Every source file starts with a GPLv3 header and a `# Changelog:` comment
  block. When editing a file, append to the changelog rather than deleting
  history, and preserve the header.
- Greek letters (σ, τ, Δ) may appear in comments and variable names. In PDF
  output they are routed through `_pdf_safe()` to transliterate when the
  DejaVu fonts are not available.
- The project distinguishes `spectral_linefree_rms` (used for decisions)
  from `total_power_metric` (diagnostic only). Do not conflate them or use
  total-power values for integration-time scaling.

## Known gotchas

- **Double-nested directory** (`hi-sensitivity-diagnostics/hi-sensitivity-diagnostics/`)
  is intentional — the outer is the repo, the inner is the package.
- **Hyphenated main filename** — `hi-sensitivity-diagnostics.py` cannot be
  `import`ed; it is executable only.
- **tkinter dependency** — the CLI always opens a folder-picker dialog.
  Headless runs need `xvfb-run` or equivalent.
- **UTF-16 `requirements.txt`** — see dependencies note above.
- **PDF fonts** — the four DejaVuSans TTFs must sit in
  `hi-sensitivity-diagnostics/fonts/` (or next to the script). Missing
  fonts fall back to Helvetica and lose Unicode support.
- **SalsaSpectrum pin** — installs from a specific git commit; network
  access is required at install time.
- **Output artifacts** — PNG and PDF files land in the current working
  directory, and `.gitignore` excludes `*.png`, `*.fits`, `reports/`,
  `output/`, and `results/` so they will not accidentally be committed.

## Git workflow

- Default branch: `main`.
- Active feature branch for AI-assisted changes:
  `claude/add-claude-documentation-qRDYl`. Commit and push there unless the
  user explicitly directs otherwise.
- Push with `git push -u origin <branch>`; retry up to four times with
  exponential backoff (2s, 4s, 8s, 16s) on network failure only.
- Never force-push `main`. Never skip hooks (`--no-verify`). Never amend
  commits after pre-commit failures — fix, re-stage, and create a new
  commit.
- Do not open pull requests unless the user explicitly asks for one.
