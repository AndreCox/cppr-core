//! Centralized kinematic model.
//!
//! [`section`] holds the paper's section formulas and [`bending`] holds the
//! transform chain driven by actuation `q`. The visualization modules only
//! build meshes and call into this model.

pub mod bending;
pub mod section;
