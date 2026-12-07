# Gauss-hypergeometric relaxation: code and data

This repository contains the Python script and numerical data accompanying the paper:

> I. Colombaro and M. Tudela-Pi, “A passive Gauss hypergeometric bridge between Havriliak–Negami and Tricomi relaxation.”

## Contents

- `gauss-data.py` generates the numerical data files using Python 3 and the standard library only.
- `gauss-transition.dat` contains the data for the transition curves.
- `gauss-density.dat` contains the data for the spectral-density curves.

## Reproducing the data

Run the script from this directory:

```bash
python3 gauss-data.py
```

The script writes (or replaces) `gauss-transition.dat` and `gauss-density.dat` in the current directory. The parameter values and numerical quadrature settings are specified at the beginning of the script.

## Citation

If you use this code or data, please cite the accompanying paper and this repository:

```bibtex
@misc{colombaro2026GitHubKU,
  author       = {Colombaro, I. and Tudela-Pi, M.},
  title        = {Gauss-hypergeometric relaxation: code and data},
  year         = {2026},
  journal      = {GitHub},
  howpublished = {\url{https://github.com/ivanocolombaro/Gauss-hypergeometric-relaxation}}
}
```
