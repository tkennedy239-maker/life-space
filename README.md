# The Life Space: calculations

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25468273.svg)](https://doi.org/10.5281/zenodo.25468273)

Code for **"The Life Space and the conditions for biological persistence"**
(T. Kennedy; submitted to *Journal of the Royal Society Interface*).

`life_space_calculations.py` reproduces every numerical value in the main text
and in tables S3–S8 of the electronic supplementary material (ESM). It needs only
Python 3.8 or later; there are no other dependencies.

```
python life_space_calculations.py
```

The output should match `expected_output.txt`.

## What it computes

| Section | Main text | ESM | Values |
| --- | --- | --- | --- |
| 1. Proton-leak cell | §5.3, figure 3 | §S5, tables S5–S7 | Leak, pumping power, growth rates, acid-side pH limits at 30–50 °C and 20 or 40 fW, the 31.6 fW energy–transport crossover, sensitivity to permeability |
| 2. Diatoms | §5.4, figure 1c | §S4, tables S3–S4 | Replacement concentrations S* and net growth rates in the three waters and their midpoint |
| 3. Ice line | §6.2, figure 4 | §S6.4, table S8 | Water activity of liquid in equilibrium with ice (Murphy & Koop 2005) |
| 4. Scaled boundaries | figures 1a,b and 2 | §S3 | Shared-budget and joint-cost boundaries; growth–power curve |

All biological parameters of the proton-leak cell are illustrative assumptions,
not measurements from one organism (ESM table S5). The diatom parameters are
from Tilman (1977) and Tilman & Kilham (1976).

## Figures

Scripts for main-text figures 1–4 are in `figures/`.

## Licence and citation

MIT licence (see `LICENSE`). Version 1.0.0 is archived on Zenodo (doi:10.5281/zenodo.25468273). If you use this code, please cite the article;
citation metadata are in `CITATION.cff`.
