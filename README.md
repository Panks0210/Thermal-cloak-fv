# tcloak — modelling an anisotropic thermal cloak, from transformation to a buildable laminate

A small, self-contained 2D finite-volume solver (C++17, no dependencies) for steady and transient heat
conduction with a **full, spatially varying conductivity tensor**, plus the design tools needed to go
from the transformation-thermotics formula to something you could machine.

The test problem: **hide a copper insert (R₁ = 1) inside a carbon-steel plate** by surrounding it with a
cloak shell (R₁ < r < R₂ = 2). The plate has a hot left edge (T = 1), a cold right edge (T = 0), and
adiabatic top and bottom edges, which is the usual lab-plate set-up.

![ladder](docs/fig1_modelling_ladder.png)

## The modelling ladder

| Level | Model | What the material is | Exterior disturbance* |
|---|---|---|---|
| 0 | `bare` | Copper insert in steel, no cloak | 3.7 % |
| 1 | `ideal` | κ′ = J κ₀ Jᵀ / det J from the Pendry map r′ = R₁ + r(R₂−R₁)/R₂; graded, singular at R₁ (capped at 100×) | 0.001 % |
| 2 | `shell` | Homogeneous anisotropic shell, constant (κ_r, κ_θ), from an exact no-scattering condition | 0.004 % |
| 3 | `laminate` | 10 pairs of **copper / Ti-6Al-4V** rings, both isotropic metals, symmetric half-ring ends | 0.34 % at n = 800, 0.24 % at n = 1200 (still falling, grid-limited) |

\*max |T − T_ref| at r > R₂ + 0.1, as a percentage of the plate temperature span, from the n = 800 runs.

**Level 1, transformation.** The tensor is not typed in by hand. `transformTensor()` takes any coordinate
map, finds its Jacobian by finite differences and applies κ′ = JκJᵀ/det J. Other devices such as a
concentrator, rotator or illusion map need only a new map. The radial map gives the familiar
κ_r = κ₀(r−R₁)/r → 0 and κ_θ = κ₀ r/(r−R₁) → ∞ at R₁. Note that κ_r κ_θ = κ₀² everywhere.

**Level 2, the reduced cloak.** For a shell with constant anisotropy m = √(κ_θ/κ_r) around a core κ_c,
the exterior dipole vanishes exactly when

  k (1 − γ ρ^{2m}) / (1 + γ ρ^{2m}) = κ₀,  k = √(κ_r κ_θ), γ = (k − κ_c)/(k + κ_c), ρ = R₁/R₂.

No singularity is needed. The term ρ^{2m} measures how strongly the cloak still "feels" the object.

**Level 3, the material you can build.** Equal-thickness rings of A and B give effective conductivities
κ_θ = (κ_A+κ_B)/2 and κ_r = 2κ_Aκ_B/(κ_A+κ_B). So √(κ_r κ_θ) = √(κ_A κ_B) and m = (1+c)/(2√c), with
contrast c = κ_A/κ_B. Copper (398 W/m·K) and Ti-6Al-4V (6.7 W/m·K) give c ≈ 59 and
√(κ_Cu κ_Ti) ≈ 51.6 W/m·K, which is carbon steel. So in this design the plate material is set by the
choice of ring metals.

![materials](docs/fig2_material_models.png)

## Numerics: what actually mattered

1. **A naive full-tensor stencil is not safe.** The textbook cell-centred 9-point scheme (two-point
   normal flux plus averaged cross-diffusion gradient) is not coercive under strong anisotropy:
   * Homogenised Cu/PDMS laminate: the symmetric part of the matrix is indefinite, and an *exact* direct
     solve gives T ∈ [−28.5, 29.5] on a plate held between 0 and 1 (Fig. 3b).
   * Shell with m = 25: the solver stalls at about 2 % error and does not converge with refinement
     (perpendicular pollution: κ_θ leaks into the radial direction).
2. **Fix: a coercive split.** Write K = λ_min I + R, with R ⪰ 0 (rank 1). The λ_min part uses a two-point
   flux with harmonic face averages (an M-matrix). The remainder R uses Günter et al.'s symmetric vertex
   scheme (JCP 2005), whose contribution `A_cd += ¼ s_c·R_v s_d` is symmetric positive semi-definite by
   construction. The sum is SPD for any anisotropy ratio, so the solver is PCG with shifted ILU(0).
   * Ideal cloak: about 8× lower exterior error than the 9-point scheme at the same grid (9.5e-6 vs 7.2e-5).
   * m = 5 shell: about 8× lower L₂ error.
3. **Cell homogenisation.** Every cell is sampled 8 × 8. Because all interfaces are concentric, the
   samples are combined as a laminate normal to r̂, using
   K_nn = ⟨1/k_nn⟩⁻¹, K_nt = K_nn⟨k_nt/k_nn⟩, K_tt = ⟨k_tt − k_nt²/k_nn⟩ + K_nt²/K_nn.
   A cell cut by a Cu/Ti interface becomes a small anisotropic cell, instead of an arithmetic blend that
   would short-circuit the titanium.
4. **Plain ILU(0) breaks** on these SPD but non-M-matrix systems. A 5 % Manteuffel diagonal shift fixes
   it (541 iterations against no convergence).

## Verification

The `design/transfer_matrix.py` script (and its C++ twin `ExactLayered`) gives the **exact** solution for
a core plus any stack of polar-anisotropic rings in a uniform field. `--bc exact` imposes it on all four
sides, and the solver is measured against it:

![verification](docs/fig3_verification.png)

* Anisotropic shell, m = 5: order ≈ 1.2–1.5 (symmetric scheme), against order 1 and about 8× more
  error on the finest grid for the 9-point scheme.
* Anisotropic shell, m = 25: the symmetric scheme converges; the 9-point scheme does not (red ×).
* Fully resolved Cu-type laminate (c = 100, N = 5): first order, 3.9e-3 → 5.9e-4 from n = 200 to 1200.
  First order is the expected rate for staircased circular interfaces.

## Design rules (grid-free, from the exact solution)

![design](docs/fig4_design_map.png)

* **Terminate the stack symmetrically.** A plain B A B A … A stack shifts the effective shell by half a
  ring, so scattering falls only as 1/N. Putting half-thickness rings at both ends (B/2 A B … A B/2, same
  material volume) gives 1/N². At c = 100 and N = 10 that is 18× less scattering, with nothing added.
* **More contrast is not better.** The discreteness error grows roughly as (m/N)², while the dependence
  on the object shrinks as ρ^{2m}. For N = 10 the best compromise is c ≈ 80. Cu/Ti (c ≈ 59) sits near it;
  Cu/PDMS (c ≈ 2500), a common choice in experiments, scatters about 30–40× more at the same ring count.

**The FV runs confirm the trend.** Refining from n = 800 to n = 1200 moves the two laminates apart:
the symmetric stack falls from 0.34 % to 0.24 %, converging toward its much smaller exact scattering,
while the plain stack rises from 0.55 % to 0.65 %, toward its larger exact value.

## Transient: a steady-state cloak is not a transient cloak

![transient](docs/transient_t1.png)

`docs/transient_cloak.mp4` / `.gif` show a heat front switched on at the left edge, with the exterior
disturbance tracked live. Until t ≈ 3 (diffusion units), the cloaked insert is **more** visible than the
bare one, with about 7 % peak exterior disturbance against 4 % at most for the bare insert. Two reasons:

* The cloak is a larger obstacle (R₂ = 2 against R₁ = 1), so the front reaches it first.
* Heat races around it through the copper rings, which have high diffusivity in the azimuthal direction.

The cloak only wins once the field settles. An exact transient cloak also needs ρc′ = ρc / det J, which
→ 0 at R₁; the Cu/Ti rings are designed for κ only. Designing for both κ and ρc is the natural next step.

## Build & run

```bash
cmake -S . -B build && cmake --build build          # needs only a C++17 compiler
./run_showcase.sh        # Fig. 1-2 cases  (n = 800, ~5 min on 1 core)
./run_verification.sh    # Fig. 3 convergence study (~20 min; the non-converging 9-point runs dominate)
./run_transient.sh       # animation frames (~6 min)
cd post && python3 fig_ladder.py && python3 fig_material.py && python3 fig_verification.py \
        && python3 fig_design.py && python3 anim_transient.py
```

Single runs:

```bash
./build/tcloak --model ideal    --kmax 100 --n 600 --out results/ideal --vtk      # VTK opens in ParaView
./build/tcloak --model shell    --m 4 --n 600 --out results/shell
./build/tcloak --model laminate --contrast 59.4 --N 10 --term half --n 800 --out results/lam
./build/tcloak --model shell    --m 25 --bc exact --scheme asym9 --n 200 --out results/x   # see it fail
./build/tcloak --model laminate --contrast 59.4 --N 10 --steps 400 --dt 0.04 --rc 1,0.955,0.955,0.65 --out results/tr
```

| Option | Meaning |
|---|---|
| `--model` | `reference`, `bare`, `ideal`, `shell`, `laminate` |
| `--scheme` | `sym` (default, coercive) or `asym9` (classic 9-point, for comparison) |
| `--bc` | `plate` (hot/cold/adiabatic) or `exact` (Dirichlet from the layered solution) |
| `--m` | Shell anisotropy; κ_r, κ_θ then come from the exact design condition |
| `--contrast`, `--N`, `--term` | Laminate design (κ_A, κ_B solved from the same condition) |
| `--n`, `--L`, `--ns` | Cells per side, half-width of the plate, sub-samples per cell side |
| `--steps`, `--dt`, `--every`, `--rc` | Implicit-Euler transient; ρc of background, core, A, B |

Each run writes `meta.json` (parameters and metrics), raw `float64` fields (`T`, `qx`, `qy`, `Kxx`, `Kxy`,
`Kyy`) and, with `--vtk`, a ParaView file.

## Code map

```
src/materials.hpp   modelling ladder: Jacobian-based transformation tensor, ring stacks, design equation
src/fv.hpp          FV assembly (sym / asym9), cell homogenisation, conservative fluxes, exact solution
src/sparse.hpp      CSR, shifted ILU(0), PCG, BiCGSTAB
src/main.cpp        CLI, boundary conditions, transient loop, metrics, output
design/transfer_matrix.py   exact layered solution + design helpers
post/*.py           figures and animation
```

## Limitations and next steps

* Cartesian staircasing limits the laminate to first order. At n = 800 a half-ring is only 3.3 cells
  thick, so the laminate's exterior error is still dominated by discretisation. The exact solution puts
  the physical residual for this design about an order of magnitude lower, and refinement is heading
  there (0.34 % → 0.24 %). A body-fitted polar grid would
  remove both the staircasing and the cross terms (the tensor becomes diagonal), but it would no longer
  test the general full-tensor machinery.
* Conduction only. Radiation (T⁴) and convection break the form invariance; temperature-dependent κ makes
  the problem nonlinear.
* A transient cloak also needs ρc′ = ρc/det J (implemented for `ideal`). The laminate uses the real ρc of
  Cu and Ti, so it is only approximately cloaking during the transient.
