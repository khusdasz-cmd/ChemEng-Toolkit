# Contributing to ChemEng-Toolkit

First off, thank you for considering contributing to ChemEng-Toolkit! This is an open-source chemical engineering toolkit for undergraduate research and education, and every contribution — whether a bug report, a feature suggestion, or a pull request — helps make it better.

---

## Table of Contents

- [How to Report a Bug](#how-to-report-a-bug)
- [How to Suggest a Feature](#how-to-suggest-a-feature)
- [How to Submit a Pull Request](#how-to-submit-a-pull-request)
- [Code Style](#code-style)
- [Development Setup](#development-setup)
- [Questions?](#questions)

---

## How to Report a Bug

If you find something that doesn't work as expected:

1. **Search existing [issues](https://github.com/khusdasz-cmd/ChemEng-Toolkit/issues)** first — someone may have already reported it.
2. If no existing issue matches, [open a new one](https://github.com/khusdasz-cmd/ChemEng-Toolkit/issues/new).
3. Use a clear, descriptive title and include:
   - A minimal example or steps to reproduce the bug.
   - What you expected to happen and what actually happened.
   - Python version, operating system, and relevant package versions (`pip list`).
   - Full traceback logs, if any.
   - Sample data (or a link to it) if the bug is data-dependent.

---

## How to Suggest a Feature

We welcome ideas for new modules, analysis methods, or improvements:

1. Search existing [issues](https://github.com/khusdasz-cmd/ChemEng-Toolkit/issues) and [discussions](https://github.com/khusdasz-cmd/ChemEng-Toolkit/discussions) to see if your idea has already been proposed.
2. If not, [open a feature request](https://github.com/khusdasz-cmd/ChemEng-Toolkit/issues/new?labels=enhancement).
3. Describe:
   - **What** you'd like the feature to do.
   - **Why** it would be useful — include a real-world use case or reference (e.g., a textbook method, a common lab procedure).
   - **How** you envision the API (optional, but helpful).
   - Whether you'd be willing to help implement it.

---

## How to Submit a Pull Request

We follow a standard fork-and-PR workflow:

### 1. Fork and clone

```bash
git clone https://github.com/YOUR-USERNAME/ChemEng-Toolkit.git
cd ChemEng-Toolkit
git remote add upstream https://github.com/khusdasz-cmd/ChemEng-Toolkit.git
```

### 2. Create a branch

Create a feature branch off `master` with a short descriptive name:

```bash
git checkout -b add-lg-fire-retardant-model
# or
git checkout -b fix-tga-encoding-bug
```

**Branch naming convention**: use lowercase kebab-case prefixed by the type of change — `add-*`, `fix-*`, `refactor-*`, `docs-*`.

### 3. Make your changes

- Follow the [Code Style](#code-style) guidelines.
- Keep changes minimal and focused on the single purpose of the branch (see [minimal changes rule](./CLAUDE.md#coding-conventions)).
- Add or update tests as appropriate.

### 4. Test locally

```bash
pip install -e ".[dev]"
pytest -v
```

Make sure all existing tests still pass and that new code has adequate coverage.

### 5. Commit and push

Write concise commit messages in present tense:

```text
Add Coats-Redfern model for nth-order reactions
Fix DTG peak alignment when temperature steps vary
```

Then push:

```bash
git push origin YOUR-BRANCH-NAME
```

### 6. Open a Pull Request

- Go to [ChemEng-Toolkit pull requests](https://github.com/khusdasz-cmd/ChemEng-Toolkit/pulls) and click **New Pull Request**.
- Set the base repository to `khusdasz-cmd/ChemEng-Toolkit master` and the head to your branch.
- Fill in the template with:
  - **What** this PR does.
  - **Why** it's needed (link any related issues).
  - **How** you tested it.
- Keep PRs scoped to a single concern.

### 7. Review and merge

A maintainer will review your PR. They may request changes or discuss implementation details. Once approved, the PR will be squashed-merged into `master`.

---

## Code Style

This project follows these conventions (also documented in [`CLAUDE.md`](./CLAUDE.md)):

### Python (PEP 8)

- Indent with 4 spaces (no tabs).
- Maximum line length: 88 characters (we follow Black's default).
- Use `snake_case` for functions and variables, `PascalCase` for classes, `UPPER_CASE` for constants.
- Write Google-style docstrings with `Args` and `Returns` sections.

### Type hints

All public function signatures **must** include type hints. Use the standard library `typing` module or Python 3.10+ union syntax (`X | Y`) where applicable.

```python
def coats_redfern(
    temp: np.ndarray,
    weight: np.ndarray,
    t_range: tuple[float, float],
    alpha_range: tuple[float, float],
    heating_rate: float,
) -> list[dict]:
    """Fit TGA data to a Coats-Redfern kinetic model.

    Args:
        temp: Temperature array (K or °C).
        weight: Weight percentage array.
        t_range: (t_start, t_end) temperature range for fitting.
        alpha_range: (alpha_min, alpha_max) conversion range.
        heating_rate: Heating rate in K/min.

    Returns:
        List of fit results sorted by descending R².
    """
    ...
```

### Testing

- Write tests using **pytest** (not `unittest.TestCase`).
- Place tests in the `tests/` directory, mirroring the package structure.
- Name test files `test_<module>.py` and test functions `test_<behaviour>`.
- Use fixtures for sample data files.
- Prefer `pytest.approx` for floating-point comparisons.
- Run all tests before submitting:

```bash
pytest -v --tb=short
```

### Import order

Group imports in this order, separated by a blank line:

1. Standard library (`os`, `typing`, ...)
2. Third-party (`numpy`, `matplotlib`, ...)
3. Local (`chemeng_toolkit.thermal_analysis`, ...)

### Plotting rules

- Always use `plt.ioff()` + `plt.close()` in library code — never leave open figures.
- Use the shared `setup_plot_style()` from `plot_helpers` for consistent aesthetics.
- English-only for all labels, titles, and annotations.

---

## Development Setup

### Prerequisites

- **Python** >= 3.9
- **pip** (or conda as an alternative)
- **git**

### 1. Clone the repository

```bash
git clone https://github.com/khusdasz-cmd/ChemEng-Toolkit.git
cd ChemEng-Toolkit
```

### 2. Create and activate a virtual environment

**Using venv (recommended):**

```bash
python -m venv venv
# Windows
venv\Scripts\activate
# macOS / Linux
source venv/bin/activate
```

**Using conda:**

```bash
conda create -n chemeng-toolkit python=3.10
conda activate chemeng-toolkit
```

### 3. Install the package with development dependencies

```bash
pip install -e ".[dev]" --no-build-isolation
```

The `[dev]` extra installs testing and linting tools (pytest, pytest-cov, black, ruff, mypy). See [`pyproject.toml`](./pyproject.toml) for the full list.

### 4. Verify the installation

```bash
python -c "from chemeng_toolkit.thermal_analysis import TGAProcessor, FTIRProcessor; print('OK')"
```

### 5. Run the tests

```bash
pytest -v
```

### 6. Run example notebooks (optional)

```bash
pip install jupyter
jupyter nbconvert --execute examples/tga_example.ipynb --to notebook --output tga_example_output.ipynb
```

---

## Questions?

If you're unsure about anything — whether it's a bug, a feature idea, or the best way to structure a contribution — feel free to [start a discussion](https://github.com/khusdasz-cmd/ChemEng-Toolkit/discussions) or open an issue. No question is too small.

Thank you for helping improve ChemEng-Toolkit! 🧪⚗️
