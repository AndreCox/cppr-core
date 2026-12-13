//! Per-notch bending strain evaluation for concentric push-pull robots.
//!
//! Follows Oliver-Butler et al. (2017, 2022) Eqs. (4), (16)-(17) as used in CPPR
//! Studio, extended cleanly to 3D Cosserat curvatures by including out-of-plane
//! bending `(KY)` and concentrating the unit-cell bend angle over each physical
//! notch length `h`.

use std::f64::consts::PI;

use crate::design::{CutType, SectionDesign};
use crate::models::cosserat::cross_section::CrossSection;
use crate::models::cosserat::section::{NodeState, SectionEvaluation};

/// Peak bending strains and material utilization for one outer/inner notch pair.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct NotchStrain {
    pub notch_index: usize,
    pub kappa_centerline_per_m: f64,
    pub kappa_outer_per_m: f64,
    pub kappa_inner_per_m: f64,
    pub outer_backbone: f64,
    pub outer_cut: f64,
    pub inner_backbone: f64,
    pub inner_cut: f64,
    pub max_strain: f64,
    pub utilization: f64,
}

/// Strain summary across all notches in one CPPR section.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SectionStrain {
    pub notches: Vec<NotchStrain>,
    pub max_strain: f64,
    pub max_utilization: f64,
}

/// Computes `(backbone_edge_strain, cut_edge_strain)` for a single notched tube.
///
/// For planar bending (`kappa_out_of_plane_per_m == 0`), this matches CPPR Studio's
/// `edgeStrains(sec, kappaTube)` (Oliver-Butler Eqs. 16-17). In 3D bending, the
/// cut-corner `z` coordinate and the stationary point on the outer arc are also
/// checked. All lengths are in metres and curvatures in `1/m`.
pub fn tube_edge_strains(
    radius_outer_m: f64,
    radius_inner_m: f64,
    notch_depth_m: f64,
    cut_type: CutType,
    kappa_in_plane_per_m: f64,
    kappa_out_of_plane_per_m: f64,
) -> (f64, f64) {
    let r = radius_outer_m.max(0.0);
    let a = radius_inner_m.clamp(0.0, r);
    if r <= 1e-12 {
        return (0.0, 0.0);
    }

    let cs = CrossSection::notched_with_type(r, a, notch_depth_m, cut_type);
    let gamma = cs.centroid_offset_m.max(0.0);

    let (y_cut, z_cut) = match cut_type {
        CutType::Chord => {
            let y_c = (notch_depth_m - r).clamp(-r, r);
            let z_c = (r * r - y_c * y_c).max(0.0).sqrt();
            (y_c, z_c)
        }
        CutType::Radial => {
            let theta = (notch_depth_m / r).clamp(0.0, PI);
            let (sin_t, cos_t) = theta.sin_cos();
            // CrossSection cuts from the -Y side: y = -R cos(theta) for theta <= pi/2,
            // moving to the bore circle y = -a cos(theta) for theta > pi/2.
            let y_c = if cos_t >= 0.0 {
                -r * cos_t
            } else {
                -a * cos_t
            };
            let z_c = if cos_t >= 0.0 {
                r * sin_t
            } else {
                r.max(a) * sin_t
            };
            (y_c, z_c)
        }
    };

    let kz = kappa_in_plane_per_m.abs();
    let ky = kappa_out_of_plane_per_m.abs();
    let c_back = (r - gamma).max(0.0);
    let c_cut = (gamma - y_cut).max(0.0);

    let mut e_back = kz * c_back;
    let mut e_cut = kz * c_cut;

    if ky > 1e-12 {
        e_cut += ky * z_cut;
        let alpha = ky.atan2(kz);
        for angle in [alpha, PI - alpha] {
            let (sin_a, cos_a) = angle.sin_cos();
            let y = r * cos_a;
            let z = r * sin_a;
            if y >= y_cut - 1e-12 {
                e_back = e_back.max(kz * (y - gamma).abs() + ky * z.abs());
            }
        }
        // In radial cuts that remain narrower at the bore, check extreme z on the outer arc
        // when theta < pi/2 (already covered above) or z = R when y_cut < 0.
        if y_cut <= 0.0 {
            e_back = e_back.max(kz * gamma + ky * r);
        }
    }

    (e_back, e_cut)
}

/// Evaluates [`NotchStrain`] for one notch given the outer-tube signed in-plane
/// curvature `kappa_o_per_m` (`> 0` when bending closes the outer notch, i.e.
/// inner tube pulled / on inside of bend) and optional out-of-plane curvatures.
pub fn notch_strain_from_outer_kappa(
    notch_index: usize,
    section: &SectionDesign,
    g_outer_mm: f64,
    g_inner_mm: f64,
    kappa_o_per_m: f64,
    ky_o_per_m: f64,
    ky_i_per_m: f64,
) -> NotchStrain {
    let r_o = section.config.radius_outer as f64 * 1e-3;
    let a_o = section.config.outer_bore_radius() as f64 * 1e-3;
    let r_i = section.config.radius_inner as f64 * 1e-3;
    let a_i = section.config.inner_bore_radius() as f64 * 1e-3;
    let d_o = g_outer_mm * 1e-3;
    let d_i = g_inner_mm * 1e-3;

    let cs_o = CrossSection::notched_with_type(r_o, a_o, d_o, section.cut_type);
    let cs_i = CrossSection::notched_with_type(r_i, a_i, d_i, section.cut_type);
    let d1 = cs_o.centroid_offset_m;
    let dk = cs_i.centroid_offset_m;

    let den_c = (1.0 - d1 * kappa_o_per_m).max(1e-3);
    let den_i = (1.0 - (d1 + dk) * kappa_o_per_m).max(1e-3);
    let kappa_centerline_per_m = kappa_o_per_m / den_c;
    let kappa_inner_per_m = kappa_o_per_m / den_i;

    let (outer_backbone, outer_cut) =
        tube_edge_strains(r_o, a_o, d_o, section.cut_type, kappa_o_per_m, ky_o_per_m);
    let (inner_backbone, inner_cut) = tube_edge_strains(
        r_i,
        a_i,
        d_i,
        section.cut_type,
        kappa_inner_per_m,
        ky_i_per_m,
    );

    let max_strain = outer_backbone
        .max(outer_cut)
        .max(inner_backbone)
        .max(inner_cut);
    let limit_o = section.material.strain_limit.max(1e-9);
    let limit_i = section
        .inner_material
        .unwrap_or(section.material)
        .strain_limit
        .max(1e-9);
    let utilization = (outer_backbone / limit_o)
        .max(outer_cut / limit_o)
        .max(inner_backbone / limit_i)
        .max(inner_cut / limit_i);

    NotchStrain {
        notch_index,
        kappa_centerline_per_m,
        kappa_outer_per_m: kappa_o_per_m,
        kappa_inner_per_m,
        outer_backbone,
        outer_cut,
        inner_backbone,
        inner_cut,
        max_strain,
        utilization,
    }
}

/// Evaluates [`NotchStrain`] directly from the planar centerline curvature `kappa_c_per_m`
/// (`> 0` when the inner tube sits on the inside of the bend), matching CPPR Studio's
/// `notchStrains(pair, kappa)`.
pub fn notch_strain_from_centerline_kappa(
    notch_index: usize,
    section: &SectionDesign,
    g_outer_mm: f64,
    g_inner_mm: f64,
    kappa_c_per_m: f64,
) -> NotchStrain {
    let r_o = section.config.radius_outer as f64 * 1e-3;
    let a_o = section.config.outer_bore_radius() as f64 * 1e-3;
    let d_o = g_outer_mm * 1e-3;
    let d1 = CrossSection::notched_with_type(r_o, a_o, d_o, section.cut_type).centroid_offset_m;
    let den_o = (1.0 + d1 * kappa_c_per_m).max(1e-3);
    let kappa_o_per_m = kappa_c_per_m / den_o;
    notch_strain_from_outer_kappa(
        notch_index,
        section,
        g_outer_mm,
        g_inner_mm,
        kappa_o_per_m,
        0.0,
        0.0,
    )
}

fn summarize_section(notches: Vec<NotchStrain>) -> SectionStrain {
    let max_strain = notches.iter().map(|n| n.max_strain).fold(0.0_f64, f64::max);
    let max_utilization = notches
        .iter()
        .map(|n| n.utilization)
        .fold(0.0_f64, f64::max);
    SectionStrain {
        notches,
        max_strain,
        max_utilization,
    }
}

fn depth_at(per_notch: Option<&Vec<f64>>, index: usize, fallback: f32) -> f64 {
    per_notch
        .and_then(|v| v.get(index).copied())
        .unwrap_or(fallback as f64)
}

/// Computes per-notch bending strain for a PCC section from its per-notch bend angle `theta`.
pub fn compute_pcc_section_strain(section: &SectionDesign, theta_per_notch_rad: f64) -> SectionStrain {
    let n = section.config.segments.max(1);
    let h_m = (section.config.notch_length as f64 * 1e-3).max(1e-6);
    let kappa_o_per_m = theta_per_notch_rad / h_m;

    let mut notches = Vec::with_capacity(n);
    for idx in 0..n {
        let g_o = depth_at(
            section.notch_depths_outer_mm.as_ref(),
            idx,
            section.config.notch_depth_outer,
        );
        let g_i = depth_at(
            section.notch_depths_inner_mm.as_ref(),
            idx,
            section.config.notch_depth_inner,
        );
        notches.push(notch_strain_from_outer_kappa(
            idx,
            section,
            g_o,
            g_i,
            kappa_o_per_m,
            0.0,
            0.0,
        ));
    }
    summarize_section(notches)
}

/// Integrates `f(node)` over `[s_start, s_end]` along sorted Cosserat integration nodes
/// using piecewise-linear trapezoidal quadrature with interpolated endpoints.
fn integrate_cell(
    nodes: &[NodeState],
    s_start: f64,
    s_end: f64,
    f: impl Fn(&NodeState) -> f64,
) -> f64 {
    if nodes.is_empty() || s_end <= s_start {
        return 0.0;
    }
    if nodes.len() == 1 {
        return f(&nodes[0]) * (s_end - s_start);
    }

    let sample_at = |s_target: f64| -> f64 {
        if s_target <= nodes[0].s {
            return f(&nodes[0]);
        }
        let last = nodes.len() - 1;
        if s_target >= nodes[last].s {
            return f(&nodes[last]);
        }
        let upper = nodes.partition_point(|n| n.s < s_target).clamp(1, last);
        let a = &nodes[upper - 1];
        let b = &nodes[upper];
        let span = b.s - a.s;
        if span.abs() < 1e-15 {
            f(a)
        } else {
            let t = ((s_target - a.s) / span).clamp(0.0, 1.0);
            let fa = f(a);
            let fb = f(b);
            fa + (fb - fa) * t
        }
    };

    let mut total = 0.0;
    let mut prev_s = s_start;
    let mut prev_v = sample_at(s_start);

    for node in nodes {
        if node.s > s_start && node.s < s_end {
            let cur_v = f(node);
            total += 0.5 * (prev_v + cur_v) * (node.s - prev_s);
            prev_s = node.s;
            prev_v = cur_v;
        }
    }

    let end_v = sample_at(s_end);
    total += 0.5 * (prev_v + end_v) * (s_end - prev_s);
    total
}

/// Computes per-notch bending strain for a solved 3D Cosserat section.
///
/// Because the Cosserat solver homogenizes notch stiffness across each unit cell
/// `pitch = notch_length + uncut_length`, the total angular deflection over cell `j`
/// is integrated across `[j * pitch, (j + 1) * pitch]` and concentrated into the
/// physical notch length `h` where bending occurs.
pub fn compute_cosserat_section_strain(
    section: &SectionDesign,
    evaluation: &SectionEvaluation,
) -> SectionStrain {
    let n = section.config.segments.max(1);
    let h_m = (section.config.notch_length as f64 * 1e-3).max(1e-6);
    let c_m = (section.config.uncut_length as f64 * 1e-3).max(0.0);
    let pitch_m = (h_m + c_m).max(1e-6);

    let mut notches = Vec::with_capacity(n);
    for idx in 0..n {
        let s_start = idx as f64 * pitch_m;
        let s_end = (idx + 1) as f64 * pitch_m;

        // In the Cosserat paper frame, `xi1[2] < 0` bends toward -Y (closing the outer notch).
        let kappa_o_per_m =
            -integrate_cell(&evaluation.nodes, s_start, s_end, |node| node.xi1[2]) / h_m;
        let ky_o_per_m =
            integrate_cell(&evaluation.nodes, s_start, s_end, |node| node.xi1[1]) / h_m;
        let ky_i_per_m = integrate_cell(&evaluation.nodes, s_start, s_end, |node| {
            node.xik[1] * (-node.h)
        }) / h_m;

        let g_o = depth_at(
            section.notch_depths_outer_mm.as_ref(),
            idx,
            section.config.notch_depth_outer,
        );
        let g_i = depth_at(
            section.notch_depths_inner_mm.as_ref(),
            idx,
            section.config.notch_depth_inner,
        );
        notches.push(notch_strain_from_outer_kappa(
            idx,
            section,
            g_o,
            g_i,
            kappa_o_per_m,
            ky_o_per_m,
            ky_i_per_m,
        ));
    }
    summarize_section(notches)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::design::{BasePose, Config, Material, ModuleDesign, RobotDesign};
    use crate::models::cosserat::CosseratSolver;
    use crate::models::cosserat::section::SolverSettings;
    use crate::models::pcc::PccSolver;
    use crate::solver::ModelSolver;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn zero_actuation_yields_zero_strain_in_both_solvers() {
        let design = RobotDesign::new(
            BasePose::default(),
            vec![ModuleDesign::Section(SectionDesign::new(
                Config::default(),
                Material::NITINOL,
            ))],
        );

        let mut pcc = PccSolver;
        let pcc_ctrl = pcc.default_controls(&design);
        let pcc_state = pcc.solve(&design, &pcc_ctrl).unwrap();
        assert_eq!(pcc_state.max_strain(), 0.0);
        assert_eq!(pcc_state.max_strain_utilization(), 0.0);
        assert!(!pcc_state.exceeds_strain_limit(1.0));

        let mut cos = CosseratSolver::new(SolverSettings {
            samples_per_notch: 3,
            planar: true,
            torsion_modes: 0,
            ..Default::default()
        });
        let mut cos_ctrl = cos.default_controls(&design);
        cos_ctrl.gravity_enabled = false;
        let cos_state = cos.solve(&design, &cos_ctrl).unwrap();
        assert!(cos_state.max_strain() < 1e-10);
        assert!(cos_state.max_strain_utilization() < 1e-8);
    }

    #[test]
    fn chord_and_radial_strains_match_analytic_oliver_butler_formulas() {
        let cfg = Config::new(3.0, 1.5, 1.0, 1.0, 4.5, 2.0, 5.0, 5.0, 8, 0.0);

        for cut_type in [CutType::Chord, CutType::Radial] {
            let mut sec = SectionDesign::new(cfg.clone(), Material::NITINOL);
            sec.cut_type = cut_type;

            for kappa_c in [30.0_f64, -30.0_f64] {
                let st = notch_strain_from_centerline_kappa(0, &sec, 4.5, 2.0, kappa_c);
                let cs_o = CrossSection::notched_with_type(3e-3, 2e-3, 4.5e-3, cut_type);
                let cs_i = CrossSection::notched_with_type(1.5e-3, 0.5e-3, 2.0e-3, cut_type);

                let expected_ko = kappa_c / (1.0 + cs_o.centroid_offset_m * kappa_c);
                let expected_ki = kappa_c / (1.0 - cs_i.centroid_offset_m * kappa_c);
                assert!(close(st.kappa_outer_per_m, expected_ko, 1e-9));
                assert!(close(st.kappa_inner_per_m, expected_ki, 1e-6));
                assert!(close(
                    st.outer_backbone,
                    expected_ko.abs() * (3e-3 - cs_o.centroid_offset_m),
                    1e-9
                ));
                assert!(close(
                    st.inner_backbone,
                    expected_ki.abs() * (1.5e-3 - cs_i.centroid_offset_m),
                    1e-9
                ));

                if kappa_c > 0.0 {
                    // Inner tube sits on the inside of the bend -> higher curvature than outer.
                    assert!(expected_ki.abs() > kappa_c.abs());
                } else {
                    assert!(expected_ko.abs() > kappa_c.abs());
                }
            }
        }
    }

    #[test]
    fn dual_material_utilization_uses_inner_material_limit() {
        let cfg = Config::new(3.0, 1.5, 1.0, 1.0, 4.5, 2.0, 5.0, 5.0, 8, 0.0);
        let mut sec = SectionDesign::new(cfg, Material::NYLON_910);
        sec.inner_material = Some(Material::STAINLESS_304); // 0.004 vs 0.10

        let st = notch_strain_from_centerline_kappa(0, &sec, 4.5, 2.0, 20.0);
        let inner_max = st.inner_backbone.max(st.inner_cut);
        assert!(close(st.utilization, inner_max / 0.004, 1e-6));
    }

    #[test]
    fn pcc_and_cosserat_single_section_bending_strains_agree() {
        let cfg = Config::new(3.0, 1.5, 1.0, 1.0, 5.0, 2.0, 5.0, 5.0, 12, 0.0);
        let design = RobotDesign::new(
            BasePose::default(),
            vec![ModuleDesign::Section(SectionDesign::new(
                cfg,
                Material::NITINOL,
            ))],
        );

        let mut pcc = PccSolver;
        let pcc_desc = pcc.controls(&design);
        let mut pcc_ctrl = pcc.default_controls(&design);
        pcc_ctrl.set(&pcc_desc, "section.0.q", -2.5).unwrap();
        let pcc_state = pcc.solve(&design, &pcc_ctrl).unwrap();

        let mut cos = CosseratSolver::new(SolverSettings {
            curvature_modes: 5,
            torsion_modes: 0,
            planar: true,
            samples_per_notch: 4,
            ..Default::default()
        });
        let cos_desc = cos.controls(&design);
        let mut cos_ctrl = cos.default_controls(&design);
        cos_ctrl.gravity_enabled = false;
        cos_ctrl.set(&cos_desc, "section.0.push_pull", 2.5).unwrap();
        let cos_state = cos.solve(&design, &cos_ctrl).unwrap();
        assert!(cos_state.diagnostics.converged);

        let pcc_max = pcc_state.max_strain();
        let cos_max = cos_state.max_strain();
        assert!(pcc_max > 0.005);
        let rel_diff = (cos_max - pcc_max).abs() / cos_max.max(pcc_max);
        assert!(
            rel_diff < 0.25,
            "PCC max_strain={pcc_max:.5}, Cosserat max_strain={cos_max:.5}, rel_diff={rel_diff:.3}"
        );
    }
}
