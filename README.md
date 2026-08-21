# Physics-Informed Symbolic Regression for Alkali-Borate Glasses

Code and data associated with:

L. S. Vitoria, M. L. F. Nascimento, S. S. Lalic, and D. R. Cassar,
*Physics-Informed Symbolic Regression for Predicting the Glass Transition
Temperature of Alkali Borate Glasses*,
[arXiv:2608.14853](https://arxiv.org/abs/2608.14853) (2026).

## Contents

- `provenance/symbolic_regression_run.ipynb`: PySR notebook with saved outputs.
- `provenance/hall_of_fame.csv`: hall-of-fame table from the reported run.
- `data/`: input data.
- `src/estruturas_modificada.py`: surviving historical calculation file.
- `scripts/monte_carlo_uncertainty.py`: Monte Carlo uncertainty calculation.

## Installation

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Usage

```bash
python scripts/monte_carlo_uncertainty.py
```

Generated figures are written to `outputs/`.

The notebook is kept with its original outputs because the reported PySR search
was not fully deterministic.

The exact copy of `estruturas_modificada.py` imported during the PySR run was
not retained. The file under `src/` is the later surviving historical version
and is included unchanged.

File integrity can be checked with:

```bash
shasum -a 256 -c SHA256SUMS
```
