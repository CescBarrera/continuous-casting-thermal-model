# Thermal Model of the Continuous Casting of Copper Rods

📄 **[Read the full document (PDF)](continuous-casting-thermal-model.pdf)**

**Axisymmetric, steady-state phase-change model (enthalpy method) of the continuous casting of copper rods, with an implicit finite-volume solver implemented and verified in MATLAB.**

## The model

The model couples three phenomena:

1. **Heat conduction** with advection and latent heat release in the mushy zone (enthalpy formulation).
2. **Volumetric shrinkage** of the rod during solidification, which sets the radius $R(z)$ and the formation of an **air gap** inside the mould.
3. **Nonlinear boundary conditions**: conduction and radiation across the air gap, water sprays in the Leidenfrost regime, and radiation to the surroundings.

All equations are derived step by step from basic principles (mass and energy conservation, Fourier's law, Stefan–Boltzmann law).

## Numerical method

- Dimensionless radial coordinate that follows the shrinking rod.
- Finite volumes in the radial direction and implicit Euler marching in $z$.
- Newton's method with a tridiagonal Jacobian (Thomas algorithm), line search, and a fixed-point iteration for $R(z)$ and the mould temperature.
- The document explains why the initial explicit scheme is not reliable and replaces it with a conservative, robust implicit one.

## Verification and main result

- The solver is checked against analytical reference solutions, derived in the appendix.
- A separate 2D solver of the full equation (`axial/`) shows that neglecting axial conduction is acceptable.
- **Main result:** the shell thickness at the mould exit depends mostly on the contact and air-gap model, so the model gives an interval rather than a single value. The heat extracted in the mould is the observable that allows this to be calibrated.

> The parameters are representative values taken from the literature, not data from a real plant.

## Repository structure

| Path | Content |
|---|---|
| `continuous-casting-thermal-model.pdf` | Full document (in Catalan) |
| `main.tex` | LaTeX source |
| `matlab/casting_params.m` | Default physical, boundary and mesh parameters |
| `matlab/casting_solver.m` | Marching solver in $z$ |
| `matlab/casting_post.m` | Engineering indicators (shell thickness, air gap, mould heat, liquid pool, energy balance) |
| `matlab/run_verificacio.m` | Verification against analytical solutions |
| `matlab/run_referencia.m` | Reference case and figures |
| `matlab/run_sensibilitat.m` | Sensitivity analysis |
| `matlab/fig_*.png` | Figures produced by `run_referencia` and `run_sensibilitat` (used in the document) |
| `axial/` | Independent 2D check of the axial-conduction approximation |
| `python/casting_py.py` | Independent Python translation of the solver and post-processing (reproduces the reference case) |
| `python/run_balanc.py` | Test of the origin of the energy-balance error (verification V3) |

## Running the code

In MATLAB, from `matlab/`:

```matlab
run_verificacio
run_referencia
run_sensibilitat
```

To change a case, modify the corresponding field of `P` before calling the solver:

```matlab
P = casting_params();
P.hc = 500;            % for example
out = casting_solver(P);
r = casting_post(out);
```

The 2D axial check runs from `axial/` with `run_axial` (about 45 minutes).

The Python version needs `numpy` and `scipy`. From `python/`:

```bash
python run_balanc.py
```

## Building the PDF

```bash
pdflatex main.tex
pdflatex main.tex
```

## Author

Cesc Barrera Serra, Engineering Physics student at UPC (Barcelona). The document includes a statement on authorship and the use of AI tools.
