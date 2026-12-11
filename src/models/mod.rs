//! Governing-equation models for concentric push-pull robots (CPPR).
//!
//! - [`pcc`] — **Piecewise-Constant Curvature (PCC)** kinematic model: each
//!   notched segment is treated as a circular arc of constant curvature driven
//!   by push/pull actuation `q`, joined by rigid uncut links
//!   (Oliver-Butler, Epps, & Rucker, SPIE 2017).
//! - [`cosserat`] — **3D Cosserat rod** statics model: geometrically exact
//!   two-tube coupled equilibrium with Ritz curvature/torsion modes,
//!   variable-depth splines, gravity, and external tip loads
//!   (Tummers et al., IJRR 2025; notch-depth layout conventions following
//!   Oliver-Butler et al., IEEE T-RO 2022).

pub mod cosserat;
pub mod pcc;
