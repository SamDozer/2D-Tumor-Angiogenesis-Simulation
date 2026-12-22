# Tumour spheroid measurements

Two files copied unchanged from Browning et al. (2021), used in [notebook 18](../../notebooks/18-spheroid-data-fit.ipynb).

- **Paper:** Browning AP, Sharp JA, Murphy RJ, Gunasingh G, Lawson B, Burrage K, Haass NK, Simpson MJ (2021). Quantitative analysis of tumour spheroid structure. *eLife* 10:e73020. [doi:10.7554/eLife.73020](https://doi.org/10.7554/eLife.73020)
- **Source:** [github.com/ap-browning/Spheroids](https://github.com/ap-browning/Spheroids/tree/9d23a94ef4f31d34dc3d110a033680867bad3b99/Data), commit `9d23a94`.
- **Licence:** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The MIT licence of this repository does not cover these two files.

| File | Rows | Content | SHA-256 |
|---|---|---|---|
| `IncucyteData.csv` | 14,416 | outer radius `R` (µm) every 6 hours | `f0665a7f…dc91e1` |
| `AllConfocalData.csv` | 994 | `R`, inhibited fraction `ϕ` and dead-core fraction `η` of the radius, from confocal images of fixed spheroids at their widest cross-section | `ed33ada3…4a6682` |

`CellLine` is `983b` (WM983b) or `793b` (WM793b), both melanoma. `InitialCondition` is the number of cells seeded.
