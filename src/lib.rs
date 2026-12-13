//! Core kinematics and 3D Cosserat rod solver for concentric push-pull robots (CPPR).
//!
//! ## Architecture
//!
//! - [`design`] — Solver-neutral robot, section, material, cut-profile, and base
//!   descriptions (`Config`, `BasePose`, `Material`, `CutType`, `RobotDesign`).
//! - [`solver`] — Common solver interface and output state (`ModelKind`,
//!   `ModelSolver`, `ControlDescriptor`, `ControlState`, `DeformedState`,
//!   `solver_for`).
//! - [`models::pcc`] — **Piecewise-Constant Curvature (PCC)** kinematic model,
//!   which treats each notched segment as a constant-curvature circular arc
//!   (`theta = q / (y1 + y2)`) joined by rigid uncut teeth.
//! - [`models::cosserat`] — **3D Cosserat rod** statics solver, which solves the
//!   coupled nonlinear static equilibrium of leader (outer) and follower (inner)
//!   tubes with variable notch depths, torsion, gravity, and tip wrenches.
//!
//! ## Research Citations
//!
//! - **Piecewise-Constant Curvature (PCC) kinematic model (`models::pcc`)**:
//!   K. Oliver-Butler, Z. H. Epps, and D. C. Rucker, *"Concentric
//!   agonist-antagonist robots for minimally invasive surgeries,"*
//!   *Proc. SPIE 10135, Medical Imaging 2017: Image-Guided Procedures, Robotic
//!   Interventions, and Modeling*, 1013511, 2017.
//!   <https://doi.org/10.1117/12.2255549>
//!
//! - **Planar variable-curvature & notch geometry conventions
//!   (`models::cosserat::cross_section`)**:
//!   K. Oliver-Butler, J. A. Childs, A. Daniel, and D. C. Rucker, *"Concentric
//!   Push–Pull Robots: Planar Modeling and Design,"* *IEEE Transactions on
//!   Robotics*, vol. 38, no. 2, pp. 1186–1200, 2022.
//!   <https://doi.org/10.1109/TRO.2021.3104249>
//!
//! - **3D Cosserat rod model (`models::cosserat`)**:
//!   M. Tummers, F. Boyer, V. Lebastard, A. Offermann, J. Troccaz, B. Rosa, and
//!   M. T. Chikhaoui, *"Continuum concentric push-pull robots: A Cosserat rod
//!   model,"* *The International Journal of Robotics Research*, vol. 44, no. 2,
//!   pp. 216–246, 2025.
//!   <https://doi.org/10.1177/02783649241263366>

pub mod design;
pub mod models;
#[cfg(feature = "python")]
mod python;
pub mod solver;
pub mod strain;

pub use design::{
    BasePose, Config, CutType, MAX_ANGLE, MAX_BASE_ROTATION, MAX_BASE_TRANSLATION, MAX_LENGTH,
    MAX_OUTER_RADIUS, MAX_Q, MAX_SEGMENTS, MIN_ANGLE, MIN_BASE_ROTATION, MIN_BASE_TRANSLATION,
    MIN_END_EFFECTOR_LENGTH, MIN_INNER_RADIUS, MIN_LENGTH, MIN_OUTER_RADIUS, MIN_Q, MIN_RADIUS_GAP,
    MIN_SEGMENTS, MIN_WALL_THICKNESS, Material, ModuleDesign, RobotDesign, RollDesign,
    SectionDesign,
};
pub use models::cosserat::CosseratSolver;
pub use models::pcc::PccSolver;
pub use models::pcc::bending::{
    BendModel, Matrix4, arc_transform, identity, multiply, notch_transform, rotation_x,
    rotation_y, rotation_z, transform_point, translation, translation_xyz,
};
pub use solver::{
    ControlDescriptor, ControlState, DeformedState, FrameField, FrameSample, ModelKind,
    ModelSolver, SOLVER_VERSION, SectionShape, SolveDiagnostics, SolveError, matrix4_to_array,
    solver_for,
};
pub use strain::{NotchStrain, SectionStrain};
