//! 4x4 homogeneous transforms for the bending chain.
//!
//! The section matrices map the **start frame** of a section to its **end
//! frame**. The section body itself is placed with the accumulated start pose;
//! the section matrix is then used to advance the chain.

use crate::design::Config;

use super::section::tube_walls;

pub type Matrix4 = [[f32; 4]; 4];

const EPS: f32 = 1e-6;

/// Axial slices used to bend a notch smoothly. Shared by the mesh builder and
/// the sampled centerline so both follow the same arc.
pub const NOTCH_AXIAL_SEGMENTS: usize = 8;

pub fn identity() -> Matrix4 {
    [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

pub fn translation(z: f32) -> Matrix4 {
    let mut matrix = identity();
    matrix[2][3] = z;
    matrix
}

/// Translation by an arbitrary `(x, y, z)` offset.
pub fn translation_xyz(x: f32, y: f32, z: f32) -> Matrix4 {
    let mut matrix = identity();
    matrix[0][3] = x;
    matrix[1][3] = y;
    matrix[2][3] = z;
    matrix
}

/// Rotation about the model's x axis.
pub fn rotation_x(angle_radians: f32) -> Matrix4 {
    let (sin, cos) = angle_radians.sin_cos();
    [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, cos, -sin, 0.0],
        [0.0, sin, cos, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

/// Rotation about the model's y axis.
pub fn rotation_y(angle_radians: f32) -> Matrix4 {
    let (sin, cos) = angle_radians.sin_cos();
    [
        [cos, 0.0, sin, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [-sin, 0.0, cos, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

/// Rotation about the model's z (axial) axis.
pub fn rotation_z(angle_radians: f32) -> Matrix4 {
    let (sin, cos) = angle_radians.sin_cos();
    [
        [cos, -sin, 0.0, 0.0],
        [sin, cos, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

pub fn multiply(a: &Matrix4, b: &Matrix4) -> Matrix4 {
    let mut out = [[0.0; 4]; 4];
    for row in 0..4 {
        for column in 0..4 {
            out[row][column] = (0..4).map(|k| a[row][k] * b[k][column]).sum();
        }
    }
    out
}

pub fn transform_point(matrix: &Matrix4, point: [f32; 3]) -> [f32; 3] {
    [
        matrix[0][0] * point[0] + matrix[0][1] * point[1] + matrix[0][2] * point[2] + matrix[0][3],
        matrix[1][0] * point[0] + matrix[1][1] * point[1] + matrix[1][2] * point[2] + matrix[1][3],
        matrix[2][0] * point[0] + matrix[2][1] * point[1] + matrix[2][2] * point[2] + matrix[2][3],
    ]
}

/// Bend parameters computed once per redraw.
#[derive(Debug, Clone, Copy)]
pub struct BendModel {
    pub theta: f32,
}

impl BendModel {
    pub fn from_config(config: &Config, q: f32) -> Self {
        let (y1, y2) = neutral_axis_offsets(config);
        let denominator = y1 + y2;
        let theta = if denominator.abs() < EPS {
            0.0
        } else {
            q / denominator
        };
        // Equation 3 from the paper: theta = q / (y1 + y2) is the total bend angle.
        // The per-notch angle is theta / segments.
        let theta_per_notch = theta / (config.segments.max(1) as f32);
        Self {
            theta: theta_per_notch,
        }
    }

    /// Constant-curvature transform over the whole notch.
    pub fn notch_transform(&self, config: &Config) -> Matrix4 {
        arc_transform(self.theta, config.notch_length)
    }

    /// Transform through the first `fraction` of the notch arc.
    ///
    /// `fraction` is the axial position divided by `notch_length`, in `0..=1`.
    /// The mesh builder uses this to bend vertices without needing the
    /// kinematic model to know about meshes.
    pub fn notch_slice_transform(&self, config: &Config, fraction: f32) -> Matrix4 {
        arc_transform(fraction * self.theta, fraction * config.notch_length)
    }

    /// Centerline through the section chain, sampled through each notch arc.
    pub fn centerline(&self, config: &Config) -> Vec<[f32; 3]> {
        let count = config.segments.max(1);
        let notch_length = config.notch_length;
        let mut points = vec![[0.0, 0.0, 0.0]];
        let mut pose = identity();

        for _ in 0..count {
            points.push(transform_point(&pose, [0.0, 0.0, config.uncut_length]));
            pose = multiply(&pose, &uncut_transform(config));

            if notch_length > EPS {
                for sample in 1..=NOTCH_AXIAL_SEGMENTS {
                    let fraction = sample as f32 / NOTCH_AXIAL_SEGMENTS as f32;
                    let local =
                        transform_point(&self.notch_slice_transform(config, fraction), [0.0; 3]);
                    points.push(transform_point(&pose, local));
                }
            } else {
                points.push(transform_point(&pose, [0.0, 0.0, notch_length]));
            }
            pose = multiply(&pose, &self.notch_transform(config));
        }

        let end_effector = config.length_of_end_effector.max(0.0);
        if end_effector > EPS {
            points.push(transform_point(&pose, [0.0, 0.0, end_effector]));
        }

        points
    }

    /// Poses of the section reference line at the same arc-length samples as
    /// [`BendModel::centerline`]. The origin of each pose is the local
    /// centerline, and the returned arc length is in millimetres.
    pub fn frames(&self, config: &Config) -> Vec<(f32, Matrix4)> {
        let count = config.segments.max(1);
        let notch_length = config.notch_length;
        let mut frames = vec![(0.0, identity())];
        let mut pose = identity();
        let mut s = 0.0_f32;

        for _ in 0..count {
            pose = multiply(&pose, &uncut_transform(config));
            s += config.uncut_length;
            frames.push((s, pose));

            if notch_length > EPS {
                for sample in 1..=NOTCH_AXIAL_SEGMENTS {
                    let fraction = sample as f32 / NOTCH_AXIAL_SEGMENTS as f32;
                    let local = self.notch_slice_transform(config, fraction);
                    frames.push((s + fraction * notch_length, multiply(&pose, &local)));
                }
            } else {
                frames.push((s, pose));
            }
            pose = multiply(&pose, &self.notch_transform(config));
            s += notch_length;
        }

        let end_effector = config.length_of_end_effector.max(0.0);
        if end_effector > EPS {
            pose = multiply(&pose, &translation(end_effector));
            s += end_effector;
            frames.push((s, pose));
        }

        frames
    }

    /// Transform from the start of the section to the end of the end effector.
    ///
    /// Composes `segments.max(1)` repetitions of the uncut-then-notch pair,
    /// followed by the end effector, i.e. `(T(c) * T_notch(q))^segments * T(b)`.
    pub fn section_transform(&self, config: &Config) -> Matrix4 {
        let mut matrix = identity();
        let uncut = uncut_transform(config);
        let notch = self.notch_transform(config);

        for _ in 0..config.segments.max(1) {
            matrix = multiply(&matrix, &uncut);
            matrix = multiply(&matrix, &notch);
        }

        multiply(
            &matrix,
            &translation(config.length_of_end_effector.max(0.0)),
        )
    }
}

/// Constant-curvature transform for arc length `s` and bend angle `theta`.
///
/// This is the matrix from the reference figure, with the bend in the `x-z`
/// plane. The `theta -> 0` limit is a straight translation by `s`.
pub fn arc_transform(theta: f32, s: f32) -> Matrix4 {
    if theta.abs() < EPS {
        return translation(s);
    }

    let (sin, cos) = theta.sin_cos();
    [
        [cos, 0.0, sin, s * (1.0 - cos) / theta],
        [0.0, 1.0, 0.0, 0.0],
        [-sin, 0.0, cos, s * sin / theta],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

/// 4x4 transform from the start to the end of one notched section.
///
/// This is the single-call version of [`BendModel::notch_transform`]. The
/// redraw path uses a [`BendModel`] so the neutral offsets are only computed
/// once.
pub fn notch_transform(q: f32, config: &Config) -> Matrix4 {
    BendModel::from_config(config, q).notch_transform(config)
}

pub fn uncut_transform(config: &Config) -> Matrix4 {
    translation(config.uncut_length)
}

/// Neutral-axis offset magnitudes `(y1, y2)` from the paper's section model.
pub fn neutral_axis_offsets(config: &Config) -> (f32, f32) {
    let [outer, inner] = tube_walls(config);
    (outer.neutral_axis().abs(), inner.neutral_axis().abs())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f32, b: f32) -> bool {
        (a - b).abs() < 1e-4
    }

    #[test]
    fn identity_leaves_points_unchanged() {
        let point = [1.0, 2.0, 3.0];
        assert_eq!(transform_point(&identity(), point), point);
    }

    #[test]
    fn translation_moves_along_z() {
        let point = transform_point(&translation(5.0), [1.0, 2.0, 3.0]);
        assert_eq!(point, [1.0, 2.0, 8.0]);
    }

    #[test]
    fn rotation_z_maps_the_x_axis_to_cos_sin() {
        let angle = 0.7_f32;
        let point = transform_point(&rotation_z(angle), [1.0, 0.0, 0.0]);
        assert!(close(point[0], angle.cos()));
        assert!(close(point[1], angle.sin()));
        assert!(close(point[2], 0.0));
    }

    #[test]
    fn translation_xyz_moves_every_axis() {
        let point = transform_point(&translation_xyz(1.0, 2.0, 3.0), [0.0; 3]);
        assert_eq!(point, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn rotation_x_maps_z_to_negative_y() {
        let point = transform_point(&rotation_x(std::f32::consts::FRAC_PI_2), [0.0, 0.0, 1.0]);
        assert!(close(point[0], 0.0));
        assert!(close(point[1], -1.0));
        assert!(close(point[2], 0.0));
    }

    #[test]
    fn rotation_y_maps_z_to_x() {
        let point = transform_point(&rotation_y(std::f32::consts::FRAC_PI_2), [0.0, 0.0, 1.0]);
        assert!(close(point[0], 1.0));
        assert!(close(point[2], 0.0));
    }

    #[test]
    fn multiply_composes_translations() {
        let matrix = multiply(&translation(2.0), &translation(3.0));
        assert_eq!(transform_point(&matrix, [0.0, 0.0, 0.0]), [0.0, 0.0, 5.0]);
    }

    #[test]
    fn notch_transform_is_straight_at_zero_actuation() {
        let config = Config::new(10.0, 5.0, 3.0, 1.5, 5.0, 5.0, 4.0, 6.0, 3, 5.0);
        let end = transform_point(&notch_transform(0.0, &config), [0.0, 0.0, 0.0]);
        assert!(close(end[2], config.notch_length));
    }

    #[test]
    fn notch_transform_matches_constant_curvature_matrix() {
        let config = Config::new(10.0, 5.0, 3.0, 1.5, 5.0, 5.0, 4.0, 6.0, 3, 5.0);
        let (y1, y2) = neutral_axis_offsets(&config);
        let q = 1.0;
        // Equation 3: theta_total = q / (y1 + y2); per-notch angle = theta_total / n
        let theta_total = q / (y1 + y2);
        let theta_per_notch = theta_total / config.segments.max(1) as f32;
        let s = config.notch_length;
        let matrix = notch_transform(q, &config);

        assert!(close(matrix[0][0], theta_per_notch.cos()));
        assert!(close(matrix[0][2], theta_per_notch.sin()));
        assert!(close(matrix[1][1], 1.0));
        assert!(close(matrix[2][0], -theta_per_notch.sin()));
        assert!(close(matrix[2][2], theta_per_notch.cos()));
        assert!(close(
            matrix[0][3],
            s * (1.0 - theta_per_notch.cos()) / theta_per_notch
        ));
        assert!(close(
            matrix[2][3],
            s * theta_per_notch.sin() / theta_per_notch
        ));
    }

    #[test]
    fn centerline_is_straight_at_zero_actuation() {
        let config = Config::new(10.0, 5.0, 3.0, 1.5, 5.0, 5.0, 4.0, 6.0, 3, 8.0);
        let points = BendModel::from_config(&config, 0.0).centerline(&config);
        let total =
            3.0 * (config.uncut_length + config.notch_length) + config.length_of_end_effector;

        let last = points.last().expect("centerline has points");
        assert!(close(last[2], total));
        assert!(
            points
                .iter()
                .all(|point| point[0].abs() < 1e-4 && point[1].abs() < 1e-4)
        );
    }

    #[test]
    fn centerline_handles_nonzero_actuation() {
        let config = Config::default();
        let points = BendModel::from_config(&config, 5.0).centerline(&config);
        assert!(points.len() > 2);
        assert!(
            points
                .iter()
                .all(|point| point.iter().all(|value| value.is_finite()))
        );
    }

    #[test]
    fn frames_follow_the_centerline_and_end_at_the_section_transform() {
        for q in [0.0, 2.5, -4.0] {
            let config = Config::default();
            let bend = BendModel::from_config(&config, q);
            let points = bend.centerline(&config);
            let frames = bend.frames(&config);
            assert_eq!(frames.len(), points.len());
            for ((_, pose), point) in frames.iter().zip(&points) {
                let origin = transform_point(pose, [0.0; 3]);
                for axis in 0..3 {
                    assert!(close(origin[axis], point[axis]));
                }
            }
            let last = transform_point(&frames.last().unwrap().1, [0.0; 3]);
            let expected =
                transform_point(&bend.section_transform(&config), [0.0; 3]);
            for axis in 0..3 {
                assert!(close(last[axis], expected[axis]));
            }
        }
    }

    #[test]
    fn section_transform_matches_centerline_tip() {
        for q in [0.0, 2.5, -4.0] {
            let config = Config::default();
            let bend = BendModel::from_config(&config, q);
            let expected = *bend.centerline(&config).last().unwrap();
            let actual = transform_point(&bend.section_transform(&config), [0.0, 0.0, 0.0]);
            for axis in 0..3 {
                assert!(close(actual[axis], expected[axis]));
            }
        }
    }

    #[test]
    fn section_transform_at_zero_bend_is_a_translation() {
        let config = Config::new(10.0, 5.0, 3.0, 1.5, 5.0, 5.0, 4.0, 6.0, 3, 5.0);
        let m = BendModel::from_config(&config, 0.0).section_transform(&config);
        let expected = 3.0 * (4.0 + 6.0) + 5.0;
        assert!(close(transform_point(&m, [0.0; 3])[2], expected));
        assert!(close(m[0][0], 1.0));
    }

    #[test]
    fn section_transform_includes_the_end_effector() {
        let with = Config::new(10.0, 5.0, 3.0, 1.5, 5.0, 5.0, 4.0, 6.0, 2, 9.0);
        let without = Config::new(10.0, 5.0, 3.0, 1.5, 5.0, 5.0, 4.0, 6.0, 2, 0.0);
        let a = BendModel::from_config(&with, 0.0).section_transform(&with);
        let b = BendModel::from_config(&without, 0.0).section_transform(&without);
        assert!(close(
            transform_point(&a, [0.0; 3])[2] - transform_point(&b, [0.0; 3])[2],
            9.0
        ));
    }

    #[test]
    fn neutral_axis_offsets_are_positive() {
        let (y1, y2) = neutral_axis_offsets(&Config::default());
        assert!(y1 > 0.0);
        assert!(y2 > 0.0);
    }

    #[test]
    fn neutral_axis_offsets_use_paper_wall_formula() {
        let config = Config::new(10.0, 5.0, 3.0, 1.5, 5.0, 5.0, 4.0, 6.0, 3, 5.0);

        let paper_neutral_axis = |radius_outer: f32, radius_inner: f32, notch_depth: f32| {
            let phi_outer = 2.0 * ((notch_depth - radius_outer) / radius_outer).acos();
            let phi_inner = 2.0 * ((notch_depth - radius_outer) / radius_inner).acos();

            let area_outer = radius_outer * radius_outer * (phi_outer - phi_outer.sin()) / 2.0;
            let area_inner = radius_inner * radius_inner * (phi_inner - phi_inner.sin()) / 2.0;

            let y_outer = 4.0 * radius_outer * (0.5 * phi_outer).sin().powi(3)
                / (3.0 * (phi_outer - phi_outer.sin()));
            let y_inner = 4.0 * radius_inner * (0.5 * phi_inner).sin().powi(3)
                / (3.0 * (phi_inner - phi_inner.sin()));

            (y_outer * area_outer - y_inner * area_inner) / (area_outer - area_inner)
        };

        let (y1, y2) = neutral_axis_offsets(&config);
        assert!(close(
            y1,
            paper_neutral_axis(
                config.radius_outer,
                config.outer_bore_radius(),
                config.notch_depth_outer
            )
        ));
        assert!(close(
            y2,
            paper_neutral_axis(
                config.radius_inner,
                config.inner_bore_radius(),
                config.notch_depth_inner
            )
        ));
    }
}
