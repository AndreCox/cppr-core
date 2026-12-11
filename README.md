# cppr-core

Shared Rust core library for concentric push-pull robots (CPPR):

- `config`: Tube and notch geometry configuration (`Config`).
- `robot`: Base pose (`BasePose`) and shared actuation/roll limits.
- `kinematics`: Piecewise-constant curvature kinematics (`section`, `bending`, `BendModel`).
- `backend`: Solver-neutral `KinematicsBackend` trait, `KinematicBackend`, and the 3D Cosserat rod solver (`backend::cosserat`).

## Features

- `rayon` (enabled by default): Parallel finite-difference Jacobian evaluation in `ChainSolver`. Disable with `--no-default-features` for single-threaded / `wasm32-unknown-unknown` builds (uses `web-time` automatically on `wasm32`).

## Testing

```bash
cargo test
cargo test --no-default-features
cargo check --target wasm32-unknown-unknown --no-default-features
```
