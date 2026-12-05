# Compression Texture of Pure Aluminium

![solver](https://img.shields.io/badge/solver-DAMASK%202.0.3%20spectral-blue)
![model](https://img.shields.io/badge/model-crystal%20plasticity-informational)
![texture](https://img.shields.io/badge/texture-%3C110%3E%20fibre-success)
![python](https://img.shields.io/badge/analysis-Python-orange)

A 20-grain aluminium polycrystal is compressed by **37 %** (true strain 0.46) in a full-field
crystal-plasticity simulation. As it deforms, the stress concentrates along grain boundaries
and the grains rotate. The crystals line up with a **<110> direction along the compression
axis**: the classic compression texture of face-centred cubic metals.

<p align="center">
  <img src="figures/stress_3d.gif" width="49%">
  <img src="figures/grain_3d.gif" width="49%">
</p>
<p align="center"><em>Von Mises stress (left) and grains (right) during compression along the vertical axis. The black frame is the original cube.</em></p>

## Model

| | |
|---|---|
| solver | DAMASK 2.0.3, spectral (FFT) solver, finite strain |
| microstructure | 20 grains, Voronoi tessellation, random orientations, 64 × 64 × 64 grid, periodic |
| crystal | FCC, 12 {111}<110> slip systems, phenomenological power law |
| elasticity | C₁₁ = 106.75 GPa, C₁₂ = 60.41 GPa, C₄₄ = 28.34 GPa (Zener anisotropy 1.22) |
| plasticity | τ₀ = 12.5 MPa, τ_sat = 75 MPa, h₀ = 60 MPa, a = 2.25, n = 50, γ̇₀ = 10⁻³ s⁻¹ |
| loading | uniaxial compression along x at Ḟ = −10⁻³ s⁻¹, lateral faces stress-free |
| tolerance | relative divergence error 10⁻² |

The load case asks for 50 % compression in 500 steps. The run stopped at step 373 (**37 %**)
when the solver could no longer converge the step. Every one of the 372 completed steps
converged, as `results/convergence_log.sta` shows.

## Stress–strain response

<p align="center"><img src="figures/stress_strain.png" width="58%"></p>

| quantity | value |
|---|---|
| yield stress | ≈ 36 MPa |
| Taylor estimate, 3.06 × τ₀ | 38 MPa |
| stress at true strain 0.46 | 117 MPa |
| largest lateral stress | 0.35 MPa: the test is truly uniaxial |

The yield stress agrees with the Taylor estimate for a random FCC polycrystal within 5 %.

## Deformation

| direction | stretch | change |
|---|---|---|
| x (compression) | 0.630 | −37 % |
| y | 1.132 | +13 % |
| z | 1.401 | +40 % |
| volume | 0.9994 | constant |

- The sample spreads three times more in z than in y. An isotropic material would expand
  by 26 % in both directions; this anisotropy comes from the orientations of the grains.
- Locally, the equivalent strain ranges from 0.14 to 1.42 around a mean of 0.53. Bands near
  grain boundaries deform up to three times more than the average.

## Texture

<p align="center"><img src="figures/texture_distribution.png" width="100%"></p>

The pole figures form rings around the compression axis, which means a fibre texture. The
{110} pole figure peaks at the centre: <110> lies along the compression axis. The inverse
pole figure shows how this happens: the 20 starting orientations (left) move step by step
into a single peak at <101> (right).

| volume with the compression axis within 15° of | random | strain 0 | 0.11 | 0.22 | **0.46** |
|---|---|---|---|---|---|
| <110> | 20 % | 25 % | 36 % | 46 % | **61 %** |
| <111> | 14 % | 9 % | 7 % | 5 % | **2 %** |
| <100> | 10 % | 0 % | 0 % | 0 % | **0 %** |

### Cube, Goss or fibre?

- **No cube.** Cube {001}<100> (0 % of the volume) is a recrystallisation texture and is not
  produced by deformation alone.
- **No separate Goss.** Without a rolling direction, Goss {110}<001> is only one part of the
  <110> fibre: swapping the reference direction from y to z changes it from 11 % to 2 %.
- **The texture is a <110> compression fibre,** the stable end orientation for slip on the
  {111}<110> systems in FCC metals.

With only 20 grains the fibre is patchy; the type of texture is reliable, but accurate
intensities would need several hundred grains.

## Run

```bash
export DAMASK_ROOT=/path/to/damask-2.0.3
export PETSC_DIR=/path/to/petsc-3.10.2
export PETSC_ARCH=<arch DAMASK was built with>
scripts/run_simulation.sh

pip install -r requirements.txt
scripts/make_all.sh
```

The simulation writes a 6.7 GB output file to `simulation/`, which is not stored in the
repository. The analysis scripts read this binary output directly, with no DAMASK
post-processing tools needed, and write every figure to `figures/` and every table to
`results/`.

## Files

| path | contents |
|---|---|
| `inputs/` | geometry, material, numerics and load files |
| `scripts/run_simulation.sh` | runs DAMASK |
| `scripts/spectral_output.py` | reader for the DAMASK spectral output file |
| `scripts/stress_strain.py` | volume-averaged stress–strain curve |
| `scripts/deformation_movies.py` | 3D stress and grain movies |
| `scripts/texture_distribution.py` | pole figures and inverse pole figures |
| `scripts/texture_components.py` | volume fractions of ideal texture components |
| `results/stress_strain.csv` | strain, stresses and stretches every 10 steps |
| `results/compression_axis_fractions.csv` | fibre fractions against strain |
| `results/texture_components.csv` | component fractions |
| `results/convergence_log.sta` | solver convergence for every step |

## Author

Tariq Ali, Computational Materials Science Lab, School of Materials Science and Engineering,
Kookmin University, Seoul.
