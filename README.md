# cppr-core

Shared Rust core library for concentric push-pull robots (CPPR), implementing both the **Piecewise-Constant Curvature (PCC)** kinematic model and the **3D Cosserat rod** statics solver behind a common design and solver interface.

## Module Organization

| Module | Purpose |
| --- | --- |
| `design` | Robot and section geometry (`Config`), 6-DOF `BasePose`, `Material`, `CutType`, and `RobotDesign` / `SectionDesign` / `RollDesign`. |
| `solver` | Solver-neutral interface (`ModelKind`, `ModelSolver`, `solver_for`) and outputs (`ControlDescriptor`, `ControlState`, `DeformedState`, `FrameField`, `SolveDiagnostics`). |
| `models::pcc` | **Piecewise-Constant Curvature (PCC)** kinematic model (`PccSolver`, `section`, `bending`, `BendModel`). Models each notched segment as a circular arc of constant curvature $\theta = q / (y_1 + y_2)$ joined by rigid uncut links. |
| `models::cosserat` | **3D Cosserat rod** statics model (`CosseratSolver`, `se3`, `cross_section`, `section`, `chain`). Solves the coupled geometrically exact equilibrium of leader (outer) and follower (inner) tubes with spline-interpolated notch depths, torsion, gravity, and external tip wrenches. |

## Features

- `rayon` (enabled by default): Parallel finite-difference Jacobian evaluation in `ChainSolver`. Disable with `--no-default-features` for single-threaded or `wasm32-unknown-unknown` builds (uses `web-time` automatically on `wasm32`).
- `python` (optional): Builds the reusable PyO3 Python extension module `cppr_core` (`solve_pcc`, `solve_cosserat`, `CosseratSession`, `pcc_neutral_axes`) via `maturin`.

## Research Credits & Citations

- **Piecewise-Constant Curvature (PCC) Kinematic Model (`models::pcc`)**
  K. Oliver-Butler, Z. H. Epps, and D. C. Rucker, *"Concentric agonist-antagonist robots for minimally invasive surgeries,"* *Proc. SPIE 10135, Medical Imaging 2017: Image-Guided Procedures, Robotic Interventions, and Modeling*, 1013511, 2017.
  DOI: [10.1117/12.2255549](https://doi.org/10.1117/12.2255549)

- **Planar Variable-Curvature & Notch Geometry Conventions (`models::cosserat::cross_section`)**
  K. Oliver-Butler, J. A. Childs, A. Daniel, and D. C. Rucker, *"Concentric Push–Pull Robots: Planar Modeling and Design,"* *IEEE Transactions on Robotics*, vol. 38, no. 2, pp. 1186–1200, 2022.
  DOI: [10.1109/TRO.2021.3104249](https://doi.org/10.1109/TRO.2021.3104249)

- **3D Cosserat Rod Model (`models::cosserat`)**
  M. Tummers, F. Boyer, V. Lebastard, A. Offermann, J. Troccaz, B. Rosa, and M. T. Chikhaoui, *"Continuum concentric push-pull robots: A Cosserat rod model,"* *The International Journal of Robotics Research*, vol. 44, no. 2, pp. 216–246, 2025.
  DOI: [10.1177/02783649241263366](https://doi.org/10.1177/02783649241263366)

## Testing

```bash
cargo test
cargo test --no-default-features
cargo check --target wasm32-unknown-unknown --no-default-features
cargo check --features python
cargo doc --no-deps
```
