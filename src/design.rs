//! Physical robot and section design types for concentric push-pull robots (CPPR).
//!
//! These types describe tube geometry, material properties, notch cut profiles,
//! base poses, and assembled module chains without committing to a particular
//! governing-equation solver ([`crate::models::pcc`] or
//! [`crate::models::cosserat`]). Public lengths are in millimetres and angles are
//! in degrees.

use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

use crate::models::pcc::bending::{
    Matrix4, multiply, rotation_x, rotation_y, rotation_z, translation_xyz,
};

pub const MIN_OUTER_RADIUS: f32 = 2.0;
pub const MAX_OUTER_RADIUS: f32 = 30.0;
pub const MIN_INNER_RADIUS: f32 = 0.5;
pub const MIN_RADIUS_GAP: f32 = 0.1;
pub const MIN_WALL_THICKNESS: f32 = 0.1;
pub const MIN_LENGTH: f32 = 0.1;
pub const MAX_LENGTH: f32 = 50.0;
pub const MIN_SEGMENTS: usize = 1;
pub const MAX_SEGMENTS: usize = 50;
pub const MIN_END_EFFECTOR_LENGTH: f32 = 0.0;

/// Translation limits for the movable base, in model units (mm).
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

/// Tube and notch geometry for one CPPR section (lengths in millimetres).
#[derive(Debug, Clone)]
pub struct Config {
    pub radius_outer: f32,           // Outer radius of the outer tube.
    pub radius_inner: f32,           // Outer radius of the inner tube.
    pub wall_thickness_outer: f32,   // Wall thickness of the outer tube.
    pub wall_thickness_inner: f32,   // Wall thickness of the inner tube.
    pub notch_depth_outer: f32,      // Referred to as g_o in Oliver-Butler et al.
    pub notch_depth_inner: f32,      // Referred to as g_i in Oliver-Butler et al.
    pub notch_length: f32,           // Referred to as h in Oliver-Butler et al.
    pub uncut_length: f32,           // Referred to as c in Oliver-Butler et al.
    pub segments: usize,             // Number of notched segments (n).
    pub length_of_end_effector: f32, // Rigid distal extension (b).
}

impl Config {
    /// Creates a configuration with the tube radii, wall thicknesses, and
    /// notch parameters.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        radius_outer: f32,
        radius_inner: f32,
        wall_thickness_outer: f32,
        wall_thickness_inner: f32,
        notch_depth_outer: f32,
        notch_depth_inner: f32,
        notch_length: f32,
        uncut_length: f32,
        segments: usize,
        length_of_end_effector: f32,
    ) -> Self {
        Self {
            radius_outer,
            radius_inner,
            wall_thickness_outer,
            wall_thickness_inner,
            notch_depth_outer,
            notch_depth_inner,
            notch_length,
            uncut_length,
            segments,
            length_of_end_effector,
        }
    }

    /// Clamps every field into the range the UI and renderer can handle.
    pub fn sanitize(&mut self) {
        self.radius_outer = self.radius_outer.clamp(MIN_OUTER_RADIUS, MAX_OUTER_RADIUS);
        let max_inner = (self.radius_outer - MIN_RADIUS_GAP).max(MIN_INNER_RADIUS);
        self.radius_inner = self.radius_inner.clamp(MIN_INNER_RADIUS, max_inner);
        let max_outer_wall = (self.radius_outer - MIN_WALL_THICKNESS).max(MIN_WALL_THICKNESS);
        self.wall_thickness_outer = self
            .wall_thickness_outer
            .clamp(MIN_WALL_THICKNESS, max_outer_wall);
        let max_inner_wall = (self.radius_inner - MIN_WALL_THICKNESS).max(MIN_WALL_THICKNESS);
        self.wall_thickness_inner = self
            .wall_thickness_inner
            .clamp(MIN_WALL_THICKNESS, max_inner_wall);
        self.notch_depth_outer = self.notch_depth_outer.clamp(0.0, self.radius_outer * 2.0);
        self.notch_depth_inner = self.notch_depth_inner.clamp(0.0, self.radius_inner * 2.0);
        self.notch_length = self.notch_length.clamp(MIN_LENGTH, MAX_LENGTH);
        self.uncut_length = self.uncut_length.clamp(MIN_LENGTH, MAX_LENGTH);
        self.segments = self.segments.clamp(MIN_SEGMENTS, MAX_SEGMENTS);
        self.length_of_end_effector = self
            .length_of_end_effector
            .clamp(MIN_END_EFFECTOR_LENGTH, MAX_LENGTH);
    }

    /// Inner (bore) radius of the outer tube.
    pub fn outer_bore_radius(&self) -> f32 {
        (self.radius_outer - self.wall_thickness_outer).max(0.0)
    }

    /// Inner (bore) radius of the inner tube.
    pub fn inner_bore_radius(&self) -> f32 {
        (self.radius_inner - self.wall_thickness_inner).max(0.0)
    }
}

impl Default for Config {
    fn default() -> Self {
        Self::new(
            10.0, 5.0, // tube outer radii
            3.0, 1.5, // wall thicknesses
            5.0, 5.0, // notch depths
            5.0, 5.0, // notch and uncut lengths
            10, 5.0, // segments and end-effector length
        )
    }
}

pub(crate) fn hash_config(config: &Config, hasher: &mut DefaultHasher) {
    config.radius_outer.to_bits().hash(hasher);
    config.radius_inner.to_bits().hash(hasher);
    config.wall_thickness_outer.to_bits().hash(hasher);
    config.wall_thickness_inner.to_bits().hash(hasher);
    config.notch_depth_outer.to_bits().hash(hasher);
    config.notch_depth_inner.to_bits().hash(hasher);
    config.notch_length.to_bits().hash(hasher);
    config.uncut_length.to_bits().hash(hasher);
    config.segments.hash(hasher);
    config.length_of_end_effector.to_bits().hash(hasher);
}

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

/// Isotropic material properties in SI units, plus recoverable strain limit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Material {
    pub youngs_modulus_pa: f64,
    pub poisson_ratio: f64,
    pub density_kg_m3: f64,
    /// Allowable peak bending strain as a dimensionless fraction (e.g. `0.02` = 2%).
    pub strain_limit: f64,
}

impl Material {
    pub const fn new(
        youngs_modulus_pa: f64,
        poisson_ratio: f64,
        density_kg_m3: f64,
        strain_limit: f64,
    ) -> Self {
        Self {
            youngs_modulus_pa,
            poisson_ratio,
            density_kg_m3,
            strain_limit,
        }
    }

    /// PLA defaults used by Tummers et al. (2025) for 3D-printed prototypes.
    pub const PLA: Self = Self {
        youngs_modulus_pa: 5.39e9,
        poisson_ratio: 0.35,
        density_kg_m3: 1240.0,
        strain_limit: 0.02,
    };

    /// Standard 3D-printed PLA (CPPR Studio preset).
    pub const PLA_PRINT: Self = Self {
        youngs_modulus_pa: 3.5e9,
        poisson_ratio: 0.35,
        density_kg_m3: 1240.0,
        strain_limit: 0.02,
    };

    /// Superelastic nitinol hypotube (Oliver-Butler et al., Table I).
    pub const NITINOL: Self = Self {
        youngs_modulus_pa: 60.0e9,
        poisson_ratio: 0.33,
        density_kg_m3: 6450.0,
        strain_limit: 0.02,
    };

    /// Stainless steel 304.
    pub const STAINLESS_304: Self = Self {
        youngs_modulus_pa: 193.0e9,
        poisson_ratio: 0.29,
        density_kg_m3: 8000.0,
        strain_limit: 0.004,
    };

    /// Spring steel (1095).
    pub const SPRING_STEEL: Self = Self {
        youngs_modulus_pa: 200.0e9,
        poisson_ratio: 0.29,
        density_kg_m3: 7850.0,
        strain_limit: 0.006,
    };

    /// Aluminium 6061-T6.
    pub const ALUMINIUM_6061: Self = Self {
        youngs_modulus_pa: 69.0e9,
        poisson_ratio: 0.33,
        density_kg_m3: 2700.0,
        strain_limit: 0.004,
    };

    /// Nylon Alloy 910 (3D print, CPPR paper prototype material).
    pub const NYLON_910: Self = Self {
        youngs_modulus_pa: 1.6e9,
        poisson_ratio: 0.39,
        density_kg_m3: 1040.0,
        strain_limit: 0.10,
    };

    /// Nylon 12 (SLS/MJF).
    pub const NYLON_12: Self = Self {
        youngs_modulus_pa: 1.7e9,
        poisson_ratio: 0.40,
        density_kg_m3: 1010.0,
        strain_limit: 0.08,
    };

    /// Nylon + carbon fibre (Markforged).
    pub const NYLON_CF: Self = Self {
        youngs_modulus_pa: 3.0e9,
        poisson_ratio: 0.35,
        density_kg_m3: 1150.0,
        strain_limit: 0.02,
    };

    /// PETG (3D print).
    pub const PETG: Self = Self {
        youngs_modulus_pa: 2.0e9,
        poisson_ratio: 0.38,
        density_kg_m3: 1270.0,
        strain_limit: 0.05,
    };

    /// TPU 95A (3D print).
    pub const TPU_95A: Self = Self {
        youngs_modulus_pa: 50.0e6,
        poisson_ratio: 0.48,
        density_kg_m3: 1210.0,
        strain_limit: 0.25,
    };

    /// PEEK (autoclavable high-performance polymer).
    pub const PEEK: Self = Self {
        youngs_modulus_pa: 3.6e9,
        poisson_ratio: 0.40,
        density_kg_m3: 1300.0,
        strain_limit: 0.04,
    };

    /// Looks up a named material preset (matching CPPR Studio material IDs).
    pub fn from_preset(id: &str) -> Option<Self> {
        match id.trim().to_ascii_lowercase().as_str() {
            "pla_tummers" | "pla-tummers" => Some(Self::PLA),
            "pla" | "pla_print" => Some(Self::PLA_PRINT),
            "nitinol" => Some(Self::NITINOL),
            "stainless304" | "stainless_304" => Some(Self::STAINLESS_304),
            "springsteel" | "spring_steel" => Some(Self::SPRING_STEEL),
            "aluminium6061" | "aluminum6061" | "aluminium_6061" => Some(Self::ALUMINIUM_6061),
            "nylon910" | "nylon_910" => Some(Self::NYLON_910),
            "nylon12" | "nylon_12" | "nylon" => Some(Self::NYLON_12),
            "nylon_cf" | "nyloncf" => Some(Self::NYLON_CF),
            "petg" => Some(Self::PETG),
            "tpu95" | "tpu_95a" => Some(Self::TPU_95A),
            "peek" => Some(Self::PEEK),
            _ => None,
        }
    }

    /// Standard isotropic shear modulus `G = E / (2 (1 + nu))`.
    pub fn shear_modulus_pa(&self) -> f64 {
        self.youngs_modulus_pa / (2.0 * (1.0 + self.poisson_ratio))
    }
}

impl Default for Material {
    fn default() -> Self {
        Self::PLA
    }
}

/// Notch cut geometry profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum CutType {
    #[default]
    Chord,
    Radial,
}

impl CutType {
    pub fn parse(value: &str) -> Self {
        match value.trim().to_ascii_lowercase().as_str() {
            "radial" => Self::Radial,
            _ => Self::Chord,
        }
    }
}

/// A section's design: geometry plus material.
///
/// `notch_depths_*` are optional per-notch depths in millimetres, indexed from
/// the proximal to the distal end. When absent, the constant depth in `config`
/// is used. `notch_angles_deg` is reserved for helical centroid designs; the
/// current Cosserat solver treats every notch as axially aligned.
#[derive(Debug, Clone)]
pub struct SectionDesign {
    pub config: Config,
    pub material: Material,
    pub inner_material: Option<Material>,
    pub cut_type: CutType,
    /// Initial PCC kinematic actuation `q` in millimetres. The Cosserat solver
    /// ignores this field and reads `section.k.push_pull` from `ControlState`.
    pub q: f64,
    pub notch_depths_outer_mm: Option<Vec<f64>>,
    pub notch_depths_inner_mm: Option<Vec<f64>>,
    pub notch_angles_deg: Option<Vec<f64>>,
}

impl SectionDesign {
    pub fn new(config: Config, material: Material) -> Self {
        Self {
            config,
            material,
            inner_material: None,
            cut_type: CutType::Chord,
            q: 0.0,
            notch_depths_outer_mm: None,
            notch_depths_inner_mm: None,
            notch_angles_deg: None,
        }
    }

    pub fn with_q(mut self, q: f64) -> Self {
        self.q = q;
        self
    }
}

/// A rigid roll between two sections.
#[derive(Debug, Clone, Copy)]
pub struct RollDesign {
    pub angle_deg: f64,
}

/// One entry in the chain, in order.
#[derive(Debug, Clone)]
pub enum ModuleDesign {
    Section(SectionDesign),
    Roll(RollDesign),
}

/// Solver- and renderer-neutral description of a CPPR robot.
#[derive(Debug, Clone)]
pub struct RobotDesign {
    pub base: BasePose,
    pub modules: Vec<ModuleDesign>,
    /// Uniform gravitational acceleration in the world frame, m/s².
    pub gravity_world_m_s2: [f64; 3],
}

impl RobotDesign {
    pub fn new(base: BasePose, modules: Vec<ModuleDesign>) -> Self {
        Self {
            base,
            modules,
            gravity_world_m_s2: [0.0, 0.0, -9.81],
        }
    }

    pub fn sections(&self) -> impl Iterator<Item = &SectionDesign> {
        self.modules.iter().filter_map(|module| match module {
            ModuleDesign::Section(section) => Some(section),
            ModuleDesign::Roll(_) => None,
        })
    }

    pub fn section_count(&self) -> usize {
        self.sections().count()
    }

    pub fn roll_count(&self) -> usize {
        self.modules
            .iter()
            .filter(|module| matches!(module, ModuleDesign::Roll(_)))
            .count()
    }

    /// Hash of the geometry and materials, excluding the base pose, gravity,
    /// and roll angles. Used to decide whether a cached chain solver can be
    /// reused with a new control state.
    pub fn geometry_fingerprint(&self) -> u64 {
        let mut hasher = DefaultHasher::new();
        for module in &self.modules {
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
                ModuleDesign::Roll(_) => 1_u8.hash(&mut hasher),
            }
        }
        hasher.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sanitize_clamps_out_of_range_values() {
        let mut config = Config::new(1.0, 20.0, 0.1, 0.1, 50.0, 50.0, -5.0, 100.0, 0, -5.0);

        config.sanitize();

        assert!(config.radius_outer >= MIN_OUTER_RADIUS);
        assert!(config.radius_inner >= MIN_INNER_RADIUS);
        assert!(config.radius_inner <= config.radius_outer - MIN_RADIUS_GAP);
        assert!(config.wall_thickness_outer >= MIN_WALL_THICKNESS);
        assert!(config.wall_thickness_outer <= config.radius_outer - MIN_WALL_THICKNESS);
        assert!(config.wall_thickness_inner >= MIN_WALL_THICKNESS);
        assert!(config.wall_thickness_inner <= config.radius_inner - MIN_WALL_THICKNESS);
        assert!(config.notch_depth_outer <= config.radius_outer * 2.0);
        assert!(config.notch_depth_inner <= config.radius_inner * 2.0);
        assert!(config.notch_length >= MIN_LENGTH);
        assert!(config.notch_length <= MAX_LENGTH);
        assert!(config.uncut_length >= MIN_LENGTH);
        assert!(config.uncut_length <= MAX_LENGTH);
        assert!(config.segments >= MIN_SEGMENTS);
        assert!(config.segments <= MAX_SEGMENTS);
        assert!(config.length_of_end_effector >= MIN_END_EFFECTOR_LENGTH);
        assert!(config.length_of_end_effector <= MAX_LENGTH);
    }

    #[test]
    fn sanitize_preserves_thin_wall_concentric_tubes() {
        let mut config = Config::new(2.997, 2.5005, 0.254, 0.239, 4.0, 3.5, 4.0, 4.0, 10, 0.0);
        config.sanitize();
        assert!((config.radius_outer - 2.997).abs() < 1e-6);
        assert!((config.radius_inner - 2.5005).abs() < 1e-6);
    }

    #[test]
    fn section_design_defaults_q_to_zero() {
        let design = SectionDesign::new(Config::default(), Material::PLA);
        assert_eq!(design.q, 0.0);
    }

    #[test]
    fn material_defaults_are_pla() {
        let material = Material::default();
        assert!((material.youngs_modulus_pa - 5.39e9).abs() < 1.0);
        assert!((material.poisson_ratio - 0.35).abs() < 1e-12);
        assert!((material.density_kg_m3 - 1240.0).abs() < 1e-9);
        assert!((material.strain_limit - 0.02).abs() < 1e-12);
        assert!((material.shear_modulus_pa() - 5.39e9 / 2.7).abs() < 1.0);
        assert_eq!(Material::from_preset("nitinol"), Some(Material::NITINOL));
        assert_eq!(Material::from_preset("nylon910"), Some(Material::NYLON_910));
    }
}
