//! Solver-neutral interface and solved state types.
//!
//! Each governing-equation model in [`crate::models`] implements
//! [`ModelSolver`], turning a [`RobotDesign`] and [`ControlState`] into a
//! [`DeformedState`] in millimetres and degrees.

use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

use nalgebra::{Isometry3, Matrix3, Rotation3, Translation3, UnitQuaternion};

use crate::design::{ModuleDesign, RobotDesign, hash_config};
use crate::strain::SectionStrain;

/// Bumped whenever a solver's numerical output changes.
pub const SOLVER_VERSION: u64 = 1;

/// Which governing-equation model produced a [`DeformedState`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum ModelKind {
    /// Piecewise-Constant Curvature (PCC) kinematic model (Oliver-Butler et al., 2017).
    #[default]
    Pcc,
    /// 3D Cosserat rod statics model (Tummers et al., 2025).
    Cosserat,
}

impl ModelKind {
    /// Canonical model name (`"pcc"` or `"cosserat"`).
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Pcc => "pcc",
            Self::Cosserat => "cosserat",
        }
    }

    /// Legacy name (`"kinematic"` or `"cosserat"`) kept for wire/Python compatibility.
    pub fn legacy_name(self) -> &'static str {
        match self {
            Self::Pcc => "kinematic",
            Self::Cosserat => "cosserat",
        }
    }

    /// Human-readable label for UI selectors.
    pub fn label(self) -> &'static str {
        match self {
            Self::Pcc => "PCC (Kinematic)",
            Self::Cosserat => "Cosserat (3D Rod)",
        }
    }

    /// Parses `"pcc"` / `"kinematic"` (and aliases) or `"cosserat"`.
    pub fn parse(value: &str) -> Option<Self> {
        match value.trim().to_ascii_lowercase().as_str() {
            "pcc" | "kinematic" | "kinematics" | "bend" => Some(Self::Pcc),
            "cosserat" | "rod" => Some(Self::Cosserat),
            _ => None,
        }
    }
}

/// One editable degree of freedom exposed by a [`ModelSolver`].
#[derive(Debug, Clone, PartialEq)]
pub struct ControlDescriptor {
    pub key: String,
    pub label: String,
    pub value: f64,
    pub min: f64,
    pub max: f64,
    pub step: f64,
    pub integer: bool,
}

impl ControlDescriptor {
    pub fn new(
        key: impl Into<String>,
        label: impl Into<String>,
        value: f64,
        min: f64,
        max: f64,
        step: f64,
    ) -> Self {
        Self {
            key: key.into(),
            label: label.into(),
            value,
            min,
            max,
            step,
            integer: false,
        }
    }
}

/// Values for every [`ControlDescriptor`], in the same order.
#[derive(Debug, Clone, PartialEq)]
pub struct ControlState {
    pub values: Vec<f64>,
    pub gravity_enabled: bool,
    /// World-frame wrench `[mx, my, mz, fx, fy, fz]` applied at the distal tip.
    /// Moments are N·m, forces are N.
    pub tip_load_world: [f64; 6],
}

impl ControlState {
    pub fn new(values: Vec<f64>) -> Self {
        Self {
            values,
            gravity_enabled: true,
            tip_load_world: [0.0; 6],
        }
    }

    pub fn from_descriptors(descriptors: &[ControlDescriptor]) -> Self {
        Self::new(descriptors.iter().map(|d| d.value).collect())
    }

    pub fn value(&self, descriptors: &[ControlDescriptor], key: &str) -> Option<f64> {
        descriptors
            .iter()
            .position(|descriptor| descriptor.key == key)
            .and_then(|index| self.values.get(index).copied())
    }

    pub fn set(
        &mut self,
        descriptors: &[ControlDescriptor],
        key: &str,
        value: f64,
    ) -> Result<(), SolveError> {
        let Some(index) = descriptors
            .iter()
            .position(|descriptor| descriptor.key == key)
        else {
            return Err(SolveError::UnknownControl(key.to_owned()));
        };
        let descriptor = &descriptors[index];
        let value = if descriptor.integer {
            value.round()
        } else {
            value
        };
        self.values[index] = value.clamp(descriptor.min, descriptor.max);
        Ok(())
    }

    pub fn clone_with_values(&self, values: Vec<f64>) -> Self {
        Self {
            values,
            gravity_enabled: self.gravity_enabled,
            tip_load_world: self.tip_load_world,
        }
    }
}

/// A pose sample along a tube's centroid line.
///
/// `s_mm` is the arc length from the section's proximal end. `pose` is the
/// world-frame transform of the cross-section frame, whose origin is the
/// centroid `G_i`, not the shared CPPR centerline.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrameSample {
    pub s_mm: f64,
    pub pose: [[f64; 4]; 4],
    /// Signed distance from the CPPR centerline `C` to this centroid along the
    /// local `+x` axis, millimetres. `C = G - d * R * e_x`.
    pub centroid_offset_mm: f64,
}

impl FrameSample {
    /// Centerline frame `g_C = g_G * Tx(-D)` for a mesh authored around `C`.
    pub fn centerline_pose(&self) -> [[f64; 4]; 4] {
        let mut pose = self.pose;
        for axis in 0..3 {
            pose[axis][3] -= pose[axis][0] * self.centroid_offset_mm;
        }
        pose
    }
}

/// The solved cross-section frame field of one tube.
#[derive(Debug, Clone, PartialEq)]
pub struct FrameField {
    pub samples: Vec<FrameSample>,
}

impl FrameField {
    /// Interpolates the solved centroid field at `s_mm`. Beyond either end it
    /// extrapolates rigidly along the local `+z` tangent.
    pub fn sample_at(&self, s_mm: f64) -> Option<FrameSample> {
        let first = self.samples.first()?;
        let last = self.samples.last()?;

        if s_mm < first.s_mm {
            return Some(extrapolate(first, s_mm - first.s_mm));
        }
        if s_mm > last.s_mm {
            return Some(extrapolate(last, s_mm - last.s_mm));
        }
        if self.samples.len() == 1 {
            return Some(*first);
        }

        let upper = self
            .samples
            .partition_point(|sample| sample.s_mm <= s_mm)
            .min(self.samples.len() - 1)
            .max(1);
        let a = &self.samples[upper - 1];
        let b = &self.samples[upper];
        let span = b.s_mm - a.s_mm;
        let t = if span.abs() < f64::EPSILON {
            0.0
        } else {
            ((s_mm - a.s_mm) / span).clamp(0.0, 1.0)
        };

        let start = isometry_from_pose(&a.pose);
        let end = isometry_from_pose(&b.pose);
        let translation = start.translation.vector.lerp(&end.translation.vector, t);
        let rotation = start.rotation.slerp(&end.rotation, t);
        let pose = Isometry3::from_parts(Translation3::from(translation), rotation);

        Some(FrameSample {
            s_mm,
            pose: pose_to_array(&pose),
            centroid_offset_mm: a.centroid_offset_mm
                + (b.centroid_offset_mm - a.centroid_offset_mm) * t,
        })
    }
}

fn extrapolate(sample: &FrameSample, delta_mm: f64) -> FrameSample {
    let mut pose = sample.pose;
    for axis in 0..3 {
        pose[axis][3] += pose[axis][2] * delta_mm;
    }
    FrameSample {
        s_mm: sample.s_mm + delta_mm,
        pose,
        centroid_offset_mm: sample.centroid_offset_mm,
    }
}

fn isometry_from_pose(pose: &[[f64; 4]; 4]) -> Isometry3<f64> {
    let rotation = Matrix3::new(
        pose[0][0], pose[0][1], pose[0][2], //
        pose[1][0], pose[1][1], pose[1][2], //
        pose[2][0], pose[2][1], pose[2][2],
    );
    Isometry3::from_parts(
        Translation3::new(pose[0][3], pose[1][3], pose[2][3]),
        UnitQuaternion::from_rotation_matrix(&Rotation3::from_matrix_unchecked(rotation)),
    )
}

fn pose_to_array(pose: &Isometry3<f64>) -> [[f64; 4]; 4] {
    let rotation = pose.rotation.to_rotation_matrix();
    let translation = pose.translation.vector;
    let mut out = [[0.0; 4]; 4];
    for row in 0..3 {
        for column in 0..3 {
            out[row][column] = rotation[(row, column)];
        }
        out[row][3] = translation[row];
    }
    out[3][3] = 1.0;
    out
}

/// The deformed shape of one section.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionShape {
    pub section_index: usize,
    /// Outer tube / leader, origin at its centroid line.
    pub leader: FrameField,
    /// Inner tube / follower, origin at its centroid line.
    pub follower: FrameField,
    /// Shared CPPR centerline `C` in world coordinates, millimetres.
    pub centerline: Vec<[f64; 3]>,
    /// Per-notch bending strain summary for this section.
    pub strain: SectionStrain,
}

/// Solver status, surfaced in the UI and the Python bindings.
#[derive(Debug, Clone, PartialEq)]
pub struct SolveDiagnostics {
    pub converged: bool,
    pub iterations: usize,
    pub residual: f64,
    pub solve_time_ms: f64,
    pub message: Option<String>,
}

impl Default for SolveDiagnostics {
    fn default() -> Self {
        Self {
            converged: true,
            iterations: 0,
            residual: 0.0,
            solve_time_ms: 0.0,
            message: None,
        }
    }
}

/// A complete solved configuration of the chain.
#[derive(Debug, Clone, PartialEq)]
pub struct DeformedState {
    pub model: ModelKind,
    pub solution_key: u64,
    pub sections: Vec<SectionShape>,
    /// Shared centerline of the whole chain in world coordinates, millimetres.
    pub centerline: Vec<[f64; 3]>,
    pub tip: [f64; 3],
    /// Rigid module start frames, for debugging and the PCC renderer.
    pub module_poses: Vec<[[f64; 4]; 4]>,
    pub diagnostics: SolveDiagnostics,
}

impl DeformedState {
    /// Largest bending strain across every notch of every section.
    pub fn max_strain(&self) -> f64 {
        self.sections
            .iter()
            .map(|s| s.strain.max_strain)
            .fold(0.0_f64, f64::max)
    }

    /// Largest strain utilization (`strain / material.strain_limit`) across the robot.
    pub fn max_strain_utilization(&self) -> f64 {
        self.sections
            .iter()
            .map(|s| s.strain.max_utilization)
            .fold(0.0_f64, f64::max)
    }

    /// True if any notch exceeds `material.strain_limit / safety_factor`.
    pub fn exceeds_strain_limit(&self, safety_factor: f64) -> bool {
        let sf = safety_factor.max(1e-9);
        self.max_strain_utilization() * sf > 1.001
    }

    /// Stable hash of the model, design, controls, and solver version.
    pub fn make_solution_key(
        model: ModelKind,
        design: &RobotDesign,
        controls: &ControlState,
        solver_version: u64,
    ) -> u64 {
        let mut hasher = DefaultHasher::new();
        model.hash(&mut hasher);
        solver_version.hash(&mut hasher);
        design.base.x.to_bits().hash(&mut hasher);
        design.base.y.to_bits().hash(&mut hasher);
        design.base.z.to_bits().hash(&mut hasher);
        design.base.roll_degrees.to_bits().hash(&mut hasher);
        design.base.pitch_degrees.to_bits().hash(&mut hasher);
        design.base.yaw_degrees.to_bits().hash(&mut hasher);
        for value in design.gravity_world_m_s2 {
            value.to_bits().hash(&mut hasher);
        }
        for module in &design.modules {
            match module {
                ModuleDesign::Section(section) => {
                    0_u8.hash(&mut hasher);
                    hash_config(&section.config, &mut hasher);
                    section
                        .material
                        .youngs_modulus_pa
                        .to_bits()
                        .hash(&mut hasher);
                    section.material.poisson_ratio.to_bits().hash(&mut hasher);
                    section.material.density_kg_m3.to_bits().hash(&mut hasher);
                    section.material.strain_limit.to_bits().hash(&mut hasher);
                    let inner_mat = section.inner_material.unwrap_or(section.material);
                    inner_mat.youngs_modulus_pa.to_bits().hash(&mut hasher);
                    inner_mat.poisson_ratio.to_bits().hash(&mut hasher);
                    inner_mat.density_kg_m3.to_bits().hash(&mut hasher);
                    inner_mat.strain_limit.to_bits().hash(&mut hasher);
                    section.cut_type.hash(&mut hasher);
                    section.q.to_bits().hash(&mut hasher);
                    if let Some(depths) = &section.notch_depths_outer_mm {
                        depths.len().hash(&mut hasher);
                        for value in depths {
                            value.to_bits().hash(&mut hasher);
                        }
                    }
                    if let Some(depths) = &section.notch_depths_inner_mm {
                        depths.len().hash(&mut hasher);
                        for value in depths {
                            value.to_bits().hash(&mut hasher);
                        }
                    }
                }
                ModuleDesign::Roll(roll) => {
                    1_u8.hash(&mut hasher);
                    roll.angle_deg.to_bits().hash(&mut hasher);
                }
            }
        }
        for value in &controls.values {
            value.to_bits().hash(&mut hasher);
        }
        controls.gravity_enabled.hash(&mut hasher);
        for value in controls.tip_load_world {
            value.to_bits().hash(&mut hasher);
        }
        hasher.finish()
    }
}

/// Errors a solver can return. A failed solve never replaces the last good
/// state in the caller.
#[derive(Debug, Clone, PartialEq)]
pub enum SolveError {
    InvalidDesign(String),
    UnknownControl(String),
    NotConverged { residual: f64, iterations: usize },
    Singular(String),
}

impl std::fmt::Display for SolveError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidDesign(message) => write!(formatter, "invalid design: {message}"),
            Self::UnknownControl(key) => write!(formatter, "unknown control: {key}"),
            Self::NotConverged {
                residual,
                iterations,
            } => write!(
                formatter,
                "solver did not converge after {iterations} iterations (residual {residual:.3e})"
            ),
            Self::Singular(message) => write!(formatter, "singular system: {message}"),
        }
    }
}

impl std::error::Error for SolveError {}

/// Common interface implemented by every CPPR governing-equation solver.
pub trait ModelSolver: Send + Sync {
    fn kind(&self) -> ModelKind;

    /// Controls this model exposes for `design`, in a stable order.
    fn controls(&self, design: &RobotDesign) -> Vec<ControlDescriptor>;

    /// Neutral control values for `design`.
    fn default_controls(&self, design: &RobotDesign) -> ControlState;

    /// Solves one configuration. Implementations may cache or warm-start
    /// internally; callers treat this as a pure function of design + controls.
    fn solve(
        &mut self,
        design: &RobotDesign,
        controls: &ControlState,
    ) -> Result<DeformedState, SolveError>;
}

/// Builds the default [`ModelSolver`] for `kind`.
pub fn solver_for(kind: ModelKind) -> Box<dyn ModelSolver> {
    match kind {
        ModelKind::Pcc => Box::new(crate::models::pcc::PccSolver),
        ModelKind::Cosserat => Box::new(crate::models::cosserat::CosseratSolver::default()),
    }
}

/// Converts a 4×4 transform into the flat array used by [`FrameSample`].
pub fn matrix4_to_array(matrix: &nalgebra::Matrix4<f64>) -> [[f64; 4]; 4] {
    let mut out = [[0.0; 4]; 4];
    for row in 0..4 {
        for column in 0..4 {
            out[row][column] = matrix[(row, column)];
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::design::{BasePose, Config, Material, RollDesign, SectionDesign};

    fn identity4() -> [[f64; 4]; 4] {
        let mut matrix = [[0.0; 4]; 4];
        for index in 0..4 {
            matrix[index][index] = 1.0;
        }
        matrix
    }

    fn translate_z4(z: f64) -> [[f64; 4]; 4] {
        let mut matrix = identity4();
        matrix[2][3] = z;
        matrix
    }

    fn straight_field(length_mm: f64) -> FrameField {
        FrameField {
            samples: vec![
                FrameSample {
                    s_mm: 0.0,
                    pose: identity4(),
                    centroid_offset_mm: 0.0,
                },
                FrameSample {
                    s_mm: length_mm,
                    pose: translate_z4(length_mm),
                    centroid_offset_mm: 0.0,
                },
            ],
        }
    }

    #[test]
    fn frame_field_interpolates_and_extrapolates() {
        let field = straight_field(10.0);
        let mid = field.sample_at(5.0).unwrap();
        assert!((mid.pose[2][3] - 5.0).abs() < 1e-9);
        let beyond = field.sample_at(14.0).unwrap();
        assert!((beyond.pose[2][3] - 14.0).abs() < 1e-9);
        let before = field.sample_at(-3.0).unwrap();
        assert!((before.pose[2][3] + 3.0).abs() < 1e-9);
    }

    #[test]
    fn centroid_offset_moves_the_centerline_frame() {
        let sample = FrameSample {
            s_mm: 0.0,
            pose: identity4(),
            centroid_offset_mm: 2.5,
        };
        let centerline = sample.centerline_pose();
        assert!((centerline[0][3] + 2.5).abs() < 1e-9);
    }

    #[test]
    fn model_kinds_round_trip() {
        assert_eq!(ModelKind::parse("cosserat"), Some(ModelKind::Cosserat));
        assert_eq!(ModelKind::parse("pcc"), Some(ModelKind::Pcc));
        assert_eq!(ModelKind::parse("Kinematic"), Some(ModelKind::Pcc));
        assert_eq!(ModelKind::parse("nope"), None);
    }

    #[test]
    fn control_state_looks_values_up_by_key() {
        let descriptors = vec![
            ControlDescriptor::new("a", "A", 1.0, 0.0, 2.0, 0.1),
            ControlDescriptor::new("b", "B", 3.0, 0.0, 4.0, 0.1),
        ];
        let mut controls = ControlState::from_descriptors(&descriptors);
        assert_eq!(controls.value(&descriptors, "b"), Some(3.0));
        controls.set(&descriptors, "b", 10.0).unwrap();
        assert_eq!(controls.value(&descriptors, "b"), Some(4.0));
        assert!(matches!(
            controls.set(&descriptors, "z", 0.0),
            Err(SolveError::UnknownControl(_))
        ));
    }

    #[test]
    fn solution_key_changes_with_controls() {
        let design = RobotDesign::new(
            BasePose::default(),
            vec![
                ModuleDesign::Roll(RollDesign { angle_deg: 0.0 }),
                ModuleDesign::Section(SectionDesign::new(Config::default(), Material::PLA)),
                ModuleDesign::Roll(RollDesign { angle_deg: 90.0 }),
                ModuleDesign::Section(SectionDesign::new(Config::default(), Material::PLA)),
            ],
        );
        let controls = ControlState::new(vec![0.0; 4]);
        let key = DeformedState::make_solution_key(ModelKind::Cosserat, &design, &controls, 1);
        let changed_controls = ControlState::new(vec![1.0, 0.0, 0.0, 0.0]);
        let changed = DeformedState::make_solution_key(
            ModelKind::Cosserat,
            &design,
            &changed_controls,
            1,
        );
        assert_ne!(key, changed);
    }
}
