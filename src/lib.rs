pub mod backend;
pub mod config;
pub mod kinematics;
pub mod robot;

pub use backend::{
    BACKEND_SOLVER_VERSION, BackendId, ControlDescriptor, ControlState, CutType, DeformedState,
    FrameField, FrameSample, KinematicsBackend, Material, ModuleDesign, RobotDesign, RollDesign,
    SectionDesign, SectionShape, SolveDiagnostics, SolveError, backend_for,
};
pub use config::Config;
pub use kinematics::bending::{
    BendModel, Matrix4, arc_transform, identity, multiply, notch_transform, rotation_x,
    rotation_y, rotation_z, transform_point, translation, translation_xyz,
};
pub use robot::{
    BasePose, MAX_ANGLE, MAX_BASE_ROTATION, MAX_BASE_TRANSLATION, MAX_Q, MIN_ANGLE,
    MIN_BASE_ROTATION, MIN_BASE_TRANSLATION, MIN_Q,
};
