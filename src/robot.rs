//! Shared base-pose and actuation-limit definitions for CPPR models.

use crate::kinematics::bending::{
    Matrix4, multiply, rotation_x, rotation_y, rotation_z, translation_xyz,
};

/// Translation limits for the movable base, in model units.
pub const MIN_BASE_TRANSLATION: f32 = -200.0;
pub const MAX_BASE_TRANSLATION: f32 = 200.0;
/// Rotation limits for the movable base, in degrees.
pub const MIN_BASE_ROTATION: f32 = -180.0;
pub const MAX_BASE_ROTATION: f32 = 180.0;
/// Actuation limits for kinematic push/pull `q`, in millimetres.
pub const MIN_Q: f32 = -20.0;
pub const MAX_Q: f32 = 20.0;
/// Roll angle limits between sections, in degrees.
pub const MIN_ANGLE: f32 = -180.0;
pub const MAX_ANGLE: f32 = 180.0;

/// A 6-DOF pose for the robot base.
///
/// The transform is `translate(x, y, z) * Rz(yaw) * Ry(pitch) * Rx(roll)`,
/// i.e. yaw-pitch-roll with a world-space translation. It is applied before
/// the first module, so it moves the entire chain and its tip.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct BasePose {
    pub x: f32,
    pub y: f32,
    pub z: f32,
    pub roll_degrees: f32,
    pub pitch_degrees: f32,
    pub yaw_degrees: f32,
}

impl BasePose {
    /// Creates a base pose, clamping every component into its valid range.
    pub fn new(
        x: f32,
        y: f32,
        z: f32,
        roll_degrees: f32,
        pitch_degrees: f32,
        yaw_degrees: f32,
    ) -> Self {
        let mut pose = Self {
            x,
            y,
            z,
            roll_degrees,
            pitch_degrees,
            yaw_degrees,
        };
        pose.sanitize();
        pose
    }

    /// Clamps translations and rotations into their valid ranges.
    pub fn sanitize(&mut self) {
        self.x = self.x.clamp(MIN_BASE_TRANSLATION, MAX_BASE_TRANSLATION);
        self.y = self.y.clamp(MIN_BASE_TRANSLATION, MAX_BASE_TRANSLATION);
        self.z = self.z.clamp(MIN_BASE_TRANSLATION, MAX_BASE_TRANSLATION);
        self.roll_degrees = self
            .roll_degrees
            .clamp(MIN_BASE_ROTATION, MAX_BASE_ROTATION);
        self.pitch_degrees = self
            .pitch_degrees
            .clamp(MIN_BASE_ROTATION, MAX_BASE_ROTATION);
        self.yaw_degrees = self.yaw_degrees.clamp(MIN_BASE_ROTATION, MAX_BASE_ROTATION);
    }

    /// Base transform in the model frame (`+z` up, `+x` forward).
    pub fn transform(&self) -> Matrix4 {
        let rotation = multiply(
            &rotation_z(self.yaw_degrees.to_radians()),
            &multiply(
                &rotation_y(self.pitch_degrees.to_radians()),
                &rotation_x(self.roll_degrees.to_radians()),
            ),
        );
        multiply(&translation_xyz(self.x, self.y, self.z), &rotation)
    }
}
