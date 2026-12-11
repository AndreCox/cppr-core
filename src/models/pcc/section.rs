//! Section formulas from the paper.
//!
//! A notched tube wall is the remaining material of an annulus after a cut of
//! depth `notch_depth`. Equations (1) and (2) of Oliver-Butler et al.,
//! "Concentric agonist-antagonist robots for minimally invasive surgeries"
//! describe the outer and inner circular segments and combine them into the
//! neutral-axis offset of the wall.

use crate::design::Config;

const EPS: f32 = 1e-6;

/// One solid circular segment from Eq. (1) of the paper.
#[derive(Debug, Clone, Copy)]
pub struct Segment {
    phi: f32,
    area: f32,
    y_centerline: f32,
}

impl Segment {
    /// Builds a circular segment of `radius` spanning the arc `phi`.
    pub fn new(radius: f32, phi: f32) -> Self {
        let radius = radius.max(0.0);
        let area = if radius > 0.0 {
            (radius * radius) * (phi - phi.sin()) / 2.0
        } else {
            0.0
        };

        let denominator = 3.0 * (phi - phi.sin());
        let y_centerline = if radius > 0.0 && denominator.abs() > EPS {
            4.0 * radius * (0.5 * phi).sin().powi(3) / denominator
        } else {
            0.0
        };

        Self {
            phi,
            area,
            y_centerline,
        }
    }

    pub fn phi(&self) -> f32 {
        self.phi
    }
}

/// The remaining wall of one notched tube.
///
/// The wall is the outer circular segment minus the inner (bore) circular
/// segment. Their area-weighted difference gives the neutral-axis offset.
#[derive(Debug, Clone, Copy)]
pub struct NotchedTube {
    outer: Segment,
    inner: Segment,
    neutral_axis: f32,
}

impl NotchedTube {
    pub fn new(radius_outer: f32, radius_inner: f32, notch_depth: f32) -> Self {
        let radius_outer = radius_outer.max(0.0);
        let radius_inner = radius_inner.clamp(0.0, radius_outer);
        let notch_depth = notch_depth.max(0.0);

        let phi_outer = arc_angle(notch_depth, radius_outer, radius_outer);
        let phi_inner = arc_angle(notch_depth, radius_outer, radius_inner);
        let outer = Segment::new(radius_outer, phi_outer);
        let inner = Segment::new(radius_inner, phi_inner);

        let remaining_area = outer.area - inner.area;
        let neutral_axis = if remaining_area.abs() > EPS {
            (outer.y_centerline * outer.area - inner.y_centerline * inner.area) / remaining_area
        } else {
            0.0
        };

        Self {
            outer,
            inner,
            neutral_axis,
        }
    }

    /// Neutral-axis offset magnitude from the tube centerline.
    pub fn neutral_axis(&self) -> f32 {
        self.neutral_axis
    }

    pub fn outer(&self) -> Segment {
        self.outer
    }

    pub fn area(&self) -> f32 {
        self.outer.area - self.inner.area
    }
}

/// Builds the notched wall section for the outer and inner tubes.
pub fn tube_walls(config: &Config) -> [NotchedTube; 2] {
    [
        NotchedTube::new(
            config.radius_outer,
            config.outer_bore_radius(),
            config.notch_depth_outer,
        ),
        NotchedTube::new(
            config.radius_inner,
            config.inner_bore_radius(),
            config.notch_depth_inner,
        ),
    ]
}

/// Remaining arc angle for a cut at `notch_depth` through a circle of
/// `segment_radius`. `cut_radius` is the uncut outer radius of the wall.
fn arc_angle(notch_depth: f32, cut_radius: f32, segment_radius: f32) -> f32 {
    if segment_radius <= EPS {
        return 0.0;
    }
    let ratio = ((notch_depth - cut_radius) / segment_radius).clamp(-1.0, 1.0);
    2.0 * ratio.acos()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f32, b: f32) -> bool {
        (a - b).abs() < 1e-3
    }

    #[test]
    fn zero_depth_keeps_the_full_annulus() {
        let tube = NotchedTube::new(10.0, 7.0, 0.0);

        assert!(close(tube.area(), std::f32::consts::PI * (100.0 - 49.0)));
        assert!(close(tube.outer().phi(), std::f32::consts::TAU));
        assert!(close(tube.inner.phi, std::f32::consts::TAU));
        assert!(tube.neutral_axis().abs() < 1e-4);
    }

    #[test]
    fn half_notch_matches_the_half_annulus_centroid() {
        let tube = NotchedTube::new(10.0, 7.0, 10.0);
        let expected = 4.0 * (10.0f32.powi(3) - 7.0f32.powi(3))
            / (3.0 * std::f32::consts::PI * (100.0 - 49.0));

        assert!(close(tube.neutral_axis(), expected));
    }

    #[test]
    fn shallow_notch_keeps_the_whole_bore() {
        let tube = NotchedTube::new(10.0, 7.0, 2.0);

        assert!(close(tube.inner.phi, std::f32::consts::TAU));
        assert!(close(tube.inner.area, std::f32::consts::PI * 49.0));
        assert!(close(tube.inner.y_centerline, 0.0));
        assert!(tube.neutral_axis() > 0.0);
    }

    #[test]
    fn deep_notch_removes_the_whole_bore() {
        let tube = NotchedTube::new(10.0, 7.0, 18.0);

        assert!(close(tube.inner.phi, 0.0));
        assert!(close(tube.inner.area, 0.0));
        assert!(close(tube.neutral_axis(), tube.outer.y_centerline));
    }

    #[test]
    fn zero_depth_and_zero_wall_are_degenerate() {
        let zero_depth = NotchedTube::new(10.0, 7.0, 0.0);
        assert!(close(zero_depth.neutral_axis(), 0.0));

        let zero_wall = NotchedTube::new(10.0, 10.0, 5.0);
        assert!(close(zero_wall.neutral_axis(), 0.0));
    }

    #[test]
    fn tube_walls_use_config_bores() {
        let config = Config::new(10.0, 5.0, 3.0, 1.5, 5.0, 5.0, 4.0, 6.0, 3, 5.0);
        let [outer, inner] = tube_walls(&config);
        let expected_outer = NotchedTube::new(10.0, 7.0, 5.0);
        let expected_inner = NotchedTube::new(5.0, 3.5, 5.0);

        assert!(close(outer.area(), expected_outer.area()));
        assert!(close(outer.neutral_axis(), expected_outer.neutral_axis()));
        assert!(close(inner.area(), expected_inner.area()));
        assert!(close(inner.neutral_axis(), expected_inner.neutral_axis()));
    }
}
