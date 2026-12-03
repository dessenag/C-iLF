# A tutorial for the complex-valued partitioning version of the improved Loewner Framework for modal analysis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24756623.svg)](https://doi.org/10.5281/zenodo.24756623)

**Author:** Gabriele Dessena <a href="https://orcid.org/0000-0001-7394-9303"><img src="https://upload.wikimedia.org/wikipedia/commons/0/06/ORCID_iD.svg" alt="ORCID iD" width="16" height="16"></a> [0000-0001-7394-9303](https://orcid.org/0000-0001-7394-9303)

Department of Aerospace Engineering, [Universidad Carlos III de Madrid](https://ror.org/03ths8210), Spain

This repo contains the code for the preprint:

G. Dessena, M. Civera, and A. Marcos, "Complex-valued data partitioning for experimental modal analysis with the Loewner Framework," [arXiv:2612.02349](https://arxiv.org/abs/2612.02349), 2026. Preprint.

When using this code for your work or research please cite the following:

1. G. Dessena, M. Civera, and A. Marcos, "Complex-valued data partitioning for experimental modal analysis with the Loewner Framework," [arXiv:2612.02349](https://arxiv.org/abs/2612.02349), 2026. Preprint.
2. G. Dessena and M. Civera, "Improved Tangential Interpolation-based Multi-input Multi-output Modal Analysis of a Full Aircraft," European Journal of Mechanics - A/Solids, vol. 110, p. 105495, 2025, doi: [10.1016/j.euromechsol.2024.105495](https://doi.org/10.1016/j.euromechsol.2024.105495).
3. G. Dessena, M. Civera, L. Zanotti Fragonara, D. I. Ignatyev, and J. F. Whidborne, "A Loewner-based System Identification and Structural Health Monitoring Approach for Mechanical Systems," Structural Control and Health Monitoring, vol. 2023, 2023, doi: [10.1155/2023/1891062](https://doi.org/10.1155/2023/1891062).

The improved Loewner Framework (iLF) identifies modal parameters by tangential interpolation of measured frequency response functions (FRFs). In its standard form, every frequency sample is paired with its complex conjugate and the Loewner pencil is mapped to real entries, which doubles its size. The complex-valued iLF (C-iLF) interpolates the measured samples as they are, so the Loewner matrix is half the size in each dimension.

The tutorial applies the complete C-iLF procedure to the noise-free six-degree-of-freedom numerical system of Section 3 of [1]. It identifies the system over a sweep of model orders, builds the stabilisation diagram, on which the poles are selected by hand, and compares the selected modes with the analytical ones. The last section compares the size of the Loewner matrix and the run time with those of the standard iLF. The other excitations, the noise study and the experimental case of [1] are not reproduced here; they are covered in [1] and in its data repository.

## Repository structure

| Path | Description |
|---|---|
| [`iLF.m`](/iLF.m) | Improved Loewner Framework for SISO, SIMO and MIMO FRFs, called as `iLF(FRF, freq, options)`; the options select the complex-valued (default) or the standard real-valued formulation, the model orders, the seed of the tangential directions and the optional outputs |
| [`tutorial.mlx`](/tutorial.mlx) | MATLAB Live Script that runs the noise-free 6-DoF case from start to finish |
| [`tutorial.pdf`](/tutorial.pdf) | The live script exported to PDF |
| [`tutorial_plain.m`](/tutorial_plain.m) | The same tutorial as a plain, commented `.m` script, for version control, terminal use and MATLAB releases without the Live Editor |
| [`Utilities/stabilisation_diagram.m`](/Utilities/stabilisation_diagram.m) | Stabilisation-diagram construction, order-by-order stability screening and pole selection: manual (click on the diagram), preset (a list of `[order, frequency]` pairs) or none |
| [`Utilities/build_6dof_system.m`](/Utilities/build_6dof_system.m) | Mass, stiffness and damping matrices and analytical modal parameters of the 6-DoF system of [1] |
| [`Utilities/plot_6dof_system.m`](/Utilities/plot_6dof_system.m) | Schematic of the 6-DoF system, as in Figure 2 of [1] |
| [`Utilities/compute_mac.m`](/Utilities/compute_mac.m) | Modal Assurance Criterion (MAC) between two sets of real or complex mode shapes |

## The `iLF` function

```matlab
opts = struct('order', 12:2:80, 'partition', 'complex', 'seed', 42);
[id, model, fit] = iLF(FRF, freq, opts);
```

| Option | Values | Effect |
|---|---|---|
| `order` | scalar or vector (required) | model order(s); one element of `id` per order |
| `partition` | `'complex'` (default), `'real'` | complex-valued iLF (C-iLF) or standard iLF |
| `seed` | `[]` (default), integer | seeds the random tangential directions for this call only |
| `complexShapes` | `false` (default), `true` | adds `id.phi_complex` and `id.phi_raw` |
| `poles` | `false` (default), `true` | adds `id.poles` |
| `participation` | `false` (default), `true` | adds `id.L` |

`id(i).ident` holds the natural frequencies (row 1), damping ratios (row 2) and real-valued mode shapes (remaining rows). The second output is the descriptor state-space model; the third, the fitted FRF, is computed only when requested.

## Requirements

The code needs MATLAB only, with no toolbox. It was developed on MATLAB R2025b; R2021b or later is recommended.

## Quick start

Open `tutorial.mlx` in MATLAB for the formatted live document, or `tutorial_plain.m` for a plain script that runs identically, and run it from the repository folder. Section 4 opens the stabilisation diagram and the *Mode Selection Panel* in separate windows: click one stable pole per mode, preferably at the highest stable order, then press *Done*. Set `pickManually = false` at the top of the tutorial to skip the clicking and reproduce the listed selection instead. The tutorial does the same when MATLAB runs without a display, for example when the PDF is exported in batch mode.

## Licence

The code in this repository is released under the GNU General Public License v3.0; see [LICENSE](/LICENSE).

## Repository citation

G. Dessena, A tutorial for the complex-valued partitioning version of the improved Loewner Framework for modal analysis. (2026). Department of Aerospace Engineering, Universidad Carlos III de Madrid. doi: [10.5281/zenodo.24756623](https://doi.org/10.5281/zenodo.24756623).

## Acknowledgements

The Department of Aerospace Engineering at Universidad Carlos III de Madrid has been accredited as a Unit of Excellence "María de Maeztu", a distinction awarded by the Spanish State Research Agency for the period 01/01/2026-31/12/2031.
