//! Adapter that reproduces the piecewise-constant [`BendModel`] through the
//! backend seam.
//!
//! The model itself is unchanged: this adapter converts the backend's
//! millimetre/degree control state into a [`crate::robot::BasePose`], walks the
//! module chain with the same transforms the legacy `Robot` used, and returns
//! the result as a [`DeformedState`]. Numeric work stays in `f32` until the
//! public `f64` boundary so the kinematic scene is preserved exactly.

#[cfg(target_arch = "wasm32")]
use web_time::Instant;
#[cfg(not(target_arch = "wasm32"))]
use std::time::Instant;

use crate::backend::{
    BACKEND_SOLVER_VERSION, BackendId, ControlDescriptor, ControlState, DeformedState, FrameField,
    FrameSample, KinematicsBackend, ModuleDesign, RobotDesign, SectionShape, SolveDiagnostics,
    SolveError,
};
use crate::kinematics::bending::{BendModel, Matrix4, multiply, rotation_z, transform_point};
use crate::robot::{
    BasePose, MAX_ANGLE, MAX_BASE_ROTATION, MAX_BASE_TRANSLATION, MAX_Q, MIN_ANGLE,
    MIN_BASE_ROTATION, MIN_BASE_TRANSLATION, MIN_Q,
};

/// The piecewise-constant kinematic model behind the backend interface.
#[derive(Debug, Default)]
pub struct KinematicBackend;

impl KinematicsBackend for KinematicBackend {
    fn id(&self) -> BackendId {
        BackendId::Kinematic
    }

    fn controls(&self, design: &RobotDesign) -> Vec<ControlDescriptor> {
        control_descriptors(design)
    }

    fn default_controls(&self, design: &RobotDesign) -> ControlState {
        ControlState::from_descriptors(&self.controls(design))
    }

    fn solve(
        &mut self,
        design: &RobotDesign,
        controls: &ControlState,
    ) -> Result<DeformedState, SolveError> {
        let started = Instant::now();
        let descriptors = control_descriptors(design);
        let value = |key: &str, fallback: f64| controls.value(&descriptors, key).unwrap_or(fallback);

        let base = BasePose::new(
            value("base.x", design.base.x as f64) as f32,
            value("base.y", design.base.y as f64) as f32,
            value("base.z", design.base.z as f64) as f32,
            value("base.roll", design.base.roll_degrees as f64) as f32,
            value("base.pitch", design.base.pitch_degrees as f64) as f32,
            value("base.yaw", design.base.yaw_degrees as f64) as f32,
        );

        let mut pose = base.transform();
        let mut module_poses = Vec::with_capacity(design.modules.len());
        let mut centerline: Vec<[f64; 3]> = Vec::new();
        let mut sections = Vec::new();
        let mut section_ordinal = 0;
        let mut roll_ordinal = 0;

        for module in &design.modules {
            module_poses.push(pose_to_f64(&pose));
            match module {
                ModuleDesign::Roll(roll) => {
                    let key = format!("roll.{roll_ordinal}.angle");
                    let angle = value(&key, roll.angle_deg) as f32;
                    pose = multiply(&pose, &rotation_z(angle.to_radians()));
                    roll_ordinal += 1;
                }
                ModuleDesign::Section(section) => {
                    let key = format!("section.{section_ordinal}.q");
                    let q = value(&key, section.q) as f32;
                    let bend = BendModel::from_config(&section.config, q);

                    let mut world_points = Vec::new();
                    for point in bend.centerline(&section.config) {
                        let world = transform_point(&pose, point);
                        let world = [world[0] as f64, world[1] as f64, world[2] as f64];
                        append_unique(&mut centerline, world);
                        world_points.push(world);
                    }

                    let leader = frame_field(&pose, &bend.frames(&section.config));
                    sections.push(SectionShape {
                        section_index: section_ordinal,
                        leader: leader.clone(),
                        follower: leader,
                        centerline: world_points,
                    });

                    pose = multiply(&pose, &bend.section_transform(&section.config));
                    section_ordinal += 1;
                }
            }
        }

        let tip = transform_point(&pose, [0.0; 3]);
        let tip = [tip[0] as f64, tip[1] as f64, tip[2] as f64];
        let elapsed_ms = started.elapsed().as_secs_f64() * 1e3;
        let diagnostics = SolveDiagnostics {
            converged: true,
            iterations: 0,
            residual: 0.0,
            solve_time_ms: elapsed_ms,
            message: None,
        };
        let solution_key = DeformedState::make_solution_key(
            BackendId::Kinematic,
            design,
            controls,
            BACKEND_SOLVER_VERSION,
        );

        Ok(DeformedState {
            backend: BackendId::Kinematic,
            solution_key,
            sections,
            centerline,
            tip,
            module_poses,
            diagnostics,
        })
    }
}

fn control_descriptors(design: &RobotDesign) -> Vec<ControlDescriptor> {
    let mut controls = Vec::new();
    let translation_min = MIN_BASE_TRANSLATION as f64;
    let translation_max = MAX_BASE_TRANSLATION as f64;
    let rotation_min = MIN_BASE_ROTATION as f64;
    let rotation_max = MAX_BASE_ROTATION as f64;

    for (key, label, value, min, max, step) in [
        (
            "base.x",
            "Base x",
            design.base.x as f64,
            translation_min,
            translation_max,
            0.5,
        ),
        (
            "base.y",
            "Base y",
            design.base.y as f64,
            translation_min,
            translation_max,
            0.5,
        ),
        (
            "base.z",
            "Base z",
            design.base.z as f64,
            translation_min,
            translation_max,
            0.5,
        ),
        (
            "base.roll",
            "Base roll",
            design.base.roll_degrees as f64,
            rotation_min,
            rotation_max,
            0.1,
        ),
        (
            "base.pitch",
            "Base pitch",
            design.base.pitch_degrees as f64,
            rotation_min,
            rotation_max,
            0.1,
        ),
        (
            "base.yaw",
            "Base yaw",
            design.base.yaw_degrees as f64,
            rotation_min,
            rotation_max,
            0.1,
        ),
    ] {
        controls.push(ControlDescriptor::new(key, label, value, min, max, step));
    }

    for (index, section) in design.sections().enumerate() {
        controls.push(ControlDescriptor::new(
            format!("section.{index}.q"),
            format!("Section {index} q"),
            section.q,
            MIN_Q as f64,
            MAX_Q as f64,
            0.1,
        ));
    }

    let mut roll_index = 0;
    for module in &design.modules {
        if let ModuleDesign::Roll(roll) = module {
            controls.push(ControlDescriptor::new(
                format!("roll.{roll_index}.angle"),
                format!("Roll {roll_index} angle"),
                roll.angle_deg,
                MIN_ANGLE as f64,
                MAX_ANGLE as f64,
                0.1,
            ));
            roll_index += 1;
        }
    }

    controls
}

fn frame_field(start: &Matrix4, frames: &[(f32, Matrix4)]) -> FrameField {
    FrameField {
        samples: frames
            .iter()
            .map(|(s_mm, local)| FrameSample {
                s_mm: *s_mm as f64,
                pose: pose_to_f64(&multiply(start, local)),
                centroid_offset_mm: 0.0,
            })
            .collect(),
    }
}

fn pose_to_f64(matrix: &Matrix4) -> [[f64; 4]; 4] {
    let mut out = [[0.0; 4]; 4];
    for row in 0..4 {
        for column in 0..4 {
            out[row][column] = matrix[row][column] as f64;
        }
    }
    out
}

fn append_unique(target: &mut Vec<[f64; 3]>, point: [f64; 3]) {
    if target.last().is_some_and(|last| {
        (last[0] - point[0]).abs() < 1e-4
            && (last[1] - point[1]).abs() < 1e-4
            && (last[2] - point[2]).abs() < 1e-4
    }) {
        return;
    }
    target.push(point);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::backend::{Material, RollDesign, SectionDesign};
    use crate::config::Config;
    use crate::kinematics::bending::BendModel;
    use crate::robot::BasePose;

    fn two_section_design() -> RobotDesign {
        RobotDesign::new(
            BasePose::default(),
            vec![
                ModuleDesign::Section(SectionDesign::new(Config::default(), Material::PLA)),
                ModuleDesign::Roll(RollDesign { angle_deg: 30.0 }),
                ModuleDesign::Section(SectionDesign::new(Config::default(), Material::PLA)),
            ],
        )
    }

    #[test]
    fn controls_expose_base_q_and_rolls() {
        let design = two_section_design();
        let keys: Vec<String> = KinematicBackend
            .controls(&design)
            .into_iter()
            .map(|control| control.key)
            .collect();
        assert_eq!(keys[0], "base.x");
        assert!(keys.contains(&"section.0.q".to_string()));
        assert!(keys.contains(&"section.1.q".to_string()));
        assert!(keys.contains(&"roll.0.angle".to_string()));
    }

    #[test]
    fn solve_matches_section_transforms() {
        let cfg1 = Config::default();
        let cfg2 = Config::default();
        let design = RobotDesign::new(
            BasePose::default(),
            vec![
                ModuleDesign::Section(SectionDesign::new(cfg1.clone(), Material::PLA).with_q(3.0)),
                ModuleDesign::Roll(RollDesign { angle_deg: 45.0 }),
                ModuleDesign::Section(SectionDesign::new(cfg2.clone(), Material::PLA).with_q(-2.0)),
            ],
        );
        let mut backend = KinematicBackend;
        let controls = backend.default_controls(&design);
        let state = backend.solve(&design, &controls).unwrap();

        assert_eq!(state.backend, BackendId::Kinematic);
        assert_eq!(state.module_poses.len(), 3);
        let m1 = BendModel::from_config(&cfg1, 3.0).section_transform(&cfg1);
        let r = rotation_z(45.0_f32.to_radians());
        let m2 = BendModel::from_config(&cfg2, -2.0).section_transform(&cfg2);
        let expected_tip = transform_point(&multiply(&multiply(&m1, &r), &m2), [0.0; 3]);
        for axis in 0..3 {
            assert!((state.tip[axis] as f32 - expected_tip[axis]).abs() < 1e-4);
        }
    }

    #[test]
    fn empty_robot_returns_the_base_origin() {
        let design = RobotDesign::new(BasePose::default(), Vec::new());
        let mut backend = KinematicBackend;
        let controls = backend.default_controls(&design);
        let state = backend.solve(&design, &controls).unwrap();
        assert!(state.centerline.is_empty());
        assert_eq!(state.tip, [0.0; 3]);
        assert!(state.module_poses.is_empty());
    }
}
