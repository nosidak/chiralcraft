//! ChiralCraft Scene Models:
//! - Enhanced Stereochemistry (`Abs`, `Or(n)`, `And(n)`)
//! - Live Reaction Stoichiometry Grid (`MW`, `Eq.`, `mmol`, `Mass`, `Density`, `Volume`, `% Yield`)
//! - Gel Electrophoresis Plate (`GEP`) with MW markers & migration bands
//! - Ring Fill & Atom Highlight colors + Reaction AutoNumber labels

use std::collections::HashMap;

use chiralcraft_chem::{compute_analysis_report, BondDisplay, ChemAtom, ChemMolecule};

use crate::{DocumentScene, SceneArrow};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnhancedStereoKind {
    Absolute,
    Or(u32),
    And(u32),
}

impl EnhancedStereoKind {
    pub fn display_label(self) -> String {
        match self {
            Self::Absolute => "abs".to_string(),
            Self::Or(n) => format!("or{n}"),
            Self::And(n) => format!("&{n}"),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct StoichiometryRow {
    pub mol_idx: usize,
    pub role: String, // "Reactant" | "Product"
    pub label: String,
    pub formula: String,
    pub mw: f64,
    pub equivalents: f64,
    pub mmol: f64,
    pub mass_mg: f64,
    pub density_g_ml: f64,
    pub volume_ul: f64,
    pub yield_pct: f64,
}

impl StoichiometryRow {
    /// Recomputes `mmol`, `mass_mg`, and `volume_ul` from `base_mmol` and `equivalents` / `yield_pct`.
    pub fn recalculate(&mut self, base_mmol: f64) {
        if self.role == "Reactant" {
            self.mmol = base_mmol * self.equivalents;
            self.mass_mg = self.mmol * self.mw;
        } else {
            self.mmol = base_mmol * self.equivalents * (self.yield_pct / 100.0);
            self.mass_mg = self.mmol * self.mw;
        }
        self.volume_ul = if self.density_g_ml > 0.01 {
            self.mass_mg / self.density_g_ml
        } else {
            0.0
        };
    }
}

/// Builds a live Reaction Stoichiometry Grid from the molecules & reaction arrow in `scene`.
pub fn build_stoichiometry_rows(scene: &DocumentScene, base_mmol: f64) -> Vec<StoichiometryRow> {
    let arrow = scene.arrows.first();
    let mut rows = Vec::new();
    let mut r_idx = 1usize;
    let mut p_idx = 1usize;
    for (mi, mol) in scene.molecules.iter().enumerate() {
        if mol.atoms.is_empty() {
            continue;
        }
        let n_atoms = mol.atoms.len() as f64;
        let cx = mol.atoms.iter().map(|a| a.x).sum::<f64>() / n_atoms;
        let cy = mol.atoms.iter().map(|a| a.y).sum::<f64>() / n_atoms;
        let is_product = arrow
            .map(|a| {
                let mx = 0.5 * (a.tail.0 + a.head.0);
                let my = 0.5 * (a.tail.1 + a.head.1);
                let proj = (cx - mx) * (a.head.0 - a.tail.0) + (cy - my) * (a.head.1 - a.tail.1);
                let signed = if a.arrowhead_head == "Retrosynthetic" {
                    -proj
                } else {
                    proj
                };
                signed > 0.0
            })
            .unwrap_or(false);
        let rep = compute_analysis_report(mol);
        let (role, label) = if is_product {
            let l = format!("Product {p_idx}");
            p_idx += 1;
            ("Product".to_string(), l)
        } else {
            let l = format!("Reactant {r_idx}");
            r_idx += 1;
            ("Reactant".to_string(), l)
        };
        let mut row = StoichiometryRow {
            mol_idx: mi,
            role,
            label,
            formula: rep.formula,
            mw: rep.mol_weight,
            equivalents: 1.0,
            mmol: base_mmol,
            mass_mg: base_mmol * rep.mol_weight,
            density_g_ml: 1.0,
            volume_ul: base_mmol * rep.mol_weight,
            yield_pct: 100.0,
        };
        row.recalculate(base_mmol);
        rows.push(row);
    }
    rows
}

/// Formats the Stoichiometry Grid as a clean text table for pasting onto the canvas or CSV export.
pub fn format_stoichiometry_text(rows: &[StoichiometryRow], csv: bool) -> String {
    let sep = if csv { "," } else { " | " };
    let mut out = format!(
        "Compound{sep}Role{sep}Formula{sep}MW{sep}Eq.{sep}mmol{sep}Mass (mg){sep}Yield (%)\n"
    );
    for r in rows {
        out.push_str(&format!(
            "{}{sep}{}{sep}{}{sep}{:.2}{sep}{:.2}{sep}{:.3}{sep}{:.1}{sep}{:.1}\n",
            r.label, r.role, r.formula, r.mw, r.equivalents, r.mmol, r.mass_mg, r.yield_pct
        ));
    }
    out
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct GreenChemMetrics {
    pub atom_economy_pct: Option<f64>,
    pub reaction_mass_efficiency_pct: Option<f64>,
    pub e_factor: Option<f64>,
    pub product_mw: f64,
    pub reactants_mw_sum: f64,
}

/// Computes Trost Atom Economy (%AE), Reaction Mass Efficiency (%RME), and Sheldon E-Factor
/// from live stoichiometry rows and an isolated reaction yield percentage (`0..=100`).
pub fn compute_green_chem_metrics(rows: &[StoichiometryRow], yield_pct: f64) -> GreenChemMetrics {
    let mut reactants_mw_sum = 0.0_f64;
    let mut total_reactant_mg = 0.0_f64;
    let mut reactant_mass_invalid = false;
    for r in rows {
        if r.role != "Product" && r.role != "Catalyst" && r.mw.is_finite() && r.mw > 0.0 {
            reactants_mw_sum += r.mw;
            if !r.mass_mg.is_finite() {
                reactant_mass_invalid = true;
            } else if r.mass_mg > 0.0 {
                total_reactant_mg += r.mass_mg;
            }
        }
    }
    if !reactants_mw_sum.is_finite() {
        reactants_mw_sum = 0.0;
    }
    if reactant_mass_invalid || !total_reactant_mg.is_finite() {
        total_reactant_mg = f64::NAN;
    }

    let first_product = rows
        .iter()
        .find(|r| r.role == "Product" && r.mw.is_finite() && r.mw > 0.0);
    let (product_mw, product_mass_mg) = match first_product {
        Some(p) if p.mass_mg.is_finite() => (p.mw, p.mass_mg.max(0.0)),
        Some(p) => (p.mw, f64::NAN),
        None => (0.0, 0.0),
    };

    let yield_frac = if yield_pct.is_finite() {
        yield_pct.clamp(0.0, 100.0) / 100.0
    } else {
        0.0
    };
    let actual_prod_mg = product_mass_mg * yield_frac;

    let atom_economy_pct = if reactants_mw_sum.is_finite()
        && reactants_mw_sum > 0.0
        && product_mw.is_finite()
        && product_mw > 0.0
    {
        let v = product_mw / reactants_mw_sum * 100.0;
        v.is_finite().then(|| v.min(100.0))
    } else {
        None
    };

    let masses_valid = total_reactant_mg.is_finite()
        && total_reactant_mg > 0.0
        && actual_prod_mg.is_finite()
        && actual_prod_mg > 0.0;

    let reaction_mass_efficiency_pct = if masses_valid {
        let v = actual_prod_mg / total_reactant_mg * 100.0;
        v.is_finite().then(|| v.min(100.0))
    } else {
        None
    };

    let e_factor = if masses_valid {
        let diff = total_reactant_mg - actual_prod_mg;
        let v = if diff.is_finite() {
            diff.max(0.0) / actual_prod_mg
        } else {
            f64::NAN
        };
        v.is_finite().then_some(v)
    } else {
        None
    };

    GreenChemMetrics {
        atom_economy_pct,
        reaction_mass_efficiency_pct,
        e_factor,
        product_mw,
        reactants_mw_sum,
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct GelLane {
    pub name: String,
    /// Relative migration positions `0.05..=0.95` from top wells downward
    pub bands: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SceneGelPlate {
    pub id: u32,
    pub bbox: (f64, f64, f64, f64),
    pub lanes: Vec<GelLane>,
}

impl SceneGelPlate {
    pub fn default_at(id: u32, x: f64, y: f64) -> Self {
        Self {
            id,
            bbox: (x, y, x + 96.0, y + 84.0),
            lanes: vec![
                GelLane { name: "M".to_string(), bands: vec![0.18, 0.32, 0.48, 0.64, 0.80] },
                GelLane { name: "1".to_string(), bands: vec![0.34, 0.72] },
                GelLane { name: "2".to_string(), bands: vec![0.46, 0.68] },
                GelLane { name: "3".to_string(), bands: vec![0.28, 0.52, 0.78] },
            ],
        }
    }
}

fn esc_gel_field(s: &str) -> String {
    s.replace('%', "%25")
        .replace('|', "%7C")
        .replace(';', "%3B")
        .replace(':', "%3A")
        .replace(',', "%2C")
        .replace('\r', "%0D")
        .replace('\n', "%0A")
}

fn unesc_gel_field(s: &str) -> String {
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len());
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            match s.get(i..i + 3).unwrap_or("") {
                "%25" => { out.push('%'); i += 3; continue; }
                "%7C" => { out.push('|'); i += 3; continue; }
                "%3B" => { out.push(';'); i += 3; continue; }
                "%3A" => { out.push(':'); i += 3; continue; }
                "%2C" => { out.push(','); i += 3; continue; }
                "%0D" => { out.push('\r'); i += 3; continue; }
                "%0A" => { out.push('\n'); i += 3; continue; }
                _ => {}
            }
        }
        if let Some(ch) = s[i..].chars().next() {
            out.push(ch);
            i += ch.len_utf8();
        } else {
            break;
        }
    }
    out
}

fn extract_tag_attr<'a>(tag: &'a str, attr_name: &str) -> Option<&'a str> {
    let bytes = tag.as_bytes();
    let needle = format!("{attr_name}=\"");
    let mut pos = 0usize;
    while let Some(rel) = tag[pos..].find(&needle) {
        let start = pos + rel;
        let preceded_by_ws = start == 0 || bytes[start - 1].is_ascii_whitespace();
        let val_start = start + needle.len();
        if preceded_by_ws {
            let val_end = tag[val_start..].find('"')? + val_start;
            return Some(&tag[val_start..val_end]);
        }
        pos = val_start;
    }
    None
}

/// Serializes `SceneGelPlate` entries into a CDXML `<objecttag Name="ChiralCraftGelPlate" Value="..."/>`
/// preserving plate IDs, bounding boxes, lane names, and migration band positions.
pub fn serialize_gel_plates_cdxml(plates: &[SceneGelPlate]) -> String {
    if plates.is_empty() {
        return String::new();
    }
    let mut raw = String::new();
    for gp in plates {
        let lanes_enc: Vec<String> = gp
            .lanes
            .iter()
            .map(|l| {
                let bands_s: Vec<String> = l.bands.iter().map(|b| format!("{b:.4}")).collect();
                format!("{}:{}", esc_gel_field(&l.name), bands_s.join(","))
            })
            .collect();
        raw.push_str(&format!(
            "GP|{}|{:.4},{:.4},{:.4},{:.4}|{}\n",
            gp.id,
            gp.bbox.0,
            gp.bbox.1,
            gp.bbox.2,
            gp.bbox.3,
            lanes_enc.join(";")
        ));
    }
    let b64 = chiralcraft_formats::base64_encode(raw.as_bytes());
    format!("<objecttag id=\"990002\" Name=\"ChiralCraftGelPlate\" Value=\"{b64}\"/>")
}

/// Restores `SceneGelPlate` entries from `<objecttag Name="ChiralCraftGelPlate" Value="..."/>` tags in CDXML text.
pub fn restore_gel_plates_from_cdxml(cdxml: &str) -> Vec<SceneGelPlate> {
    let mut plates = Vec::new();
    let mut cursor = 0usize;
    while let Some(rel) = cdxml[cursor..].find("<objecttag") {
        let tag_start = cursor + rel;
        let Some(end_rel) = cdxml[tag_start..].find('>') else {
            break;
        };
        let tag = &cdxml[tag_start..=tag_start + end_rel];
        cursor = tag_start + end_rel + 1;

        let name = extract_tag_attr(tag, "Name").or_else(|| extract_tag_attr(tag, "name"));
        if name != Some("ChiralCraftGelPlate") {
            continue;
        }
        let Some(b64) = extract_tag_attr(tag, "Value").or_else(|| extract_tag_attr(tag, "value")) else {
            continue;
        };
        let Ok(bytes) = chiralcraft_formats::base64_decode(b64) else {
            continue;
        };
        let Ok(raw) = String::from_utf8(bytes) else {
            continue;
        };
        for line in raw.lines() {
            let parts: Vec<&str> = line.split('|').collect();
            if parts.first().copied() != Some("GP") || parts.len() < 4 {
                continue;
            }
            let Ok(id) = parts[1].parse::<u32>() else {
                continue;
            };
            let bb: Vec<f64> = parts[2].split(',').filter_map(|v| v.parse().ok()).collect();
            if bb.len() != 4 {
                continue;
            }
            let lanes: Vec<GelLane> = if parts[3].is_empty() {
                Vec::new()
            } else {
                parts[3]
                    .split(';')
                    .filter_map(|entry| {
                        let (raw_name, raw_bands) = entry.split_once(':')?;
                        let bands = if raw_bands.is_empty() {
                            Vec::new()
                        } else {
                            raw_bands.split(',').filter_map(|b| b.parse::<f64>().ok()).collect()
                        };
                        Some(GelLane {
                            name: unesc_gel_field(raw_name),
                            bands,
                        })
                    })
                    .collect()
            };
            plates.push(SceneGelPlate {
                id,
                bbox: (bb[0], bb[1], bb[2], bb[3]),
                lanes,
            });
        }
    }
    plates
}

/// Renders all `SceneGelPlate` diagrams to crisp vector SVG elements matching the canvas appearance.
pub fn render_gel_plates_svg(plates: &[SceneGelPlate], dark_ink: bool) -> String {
    let mut svg = String::new();
    let ink = if dark_ink { "#1A1A1A" } else { "#F0F4F8" };
    let gel_bg = if dark_ink { "#F5F8FC" } else { "#242C3A" };
    let well_fill = if dark_ink { "#D7D7D7" } else { "#4A5568" };
    let band_col = if dark_ink { "#23375F" } else { "#82BEFF" };

    for gep in plates {
        let (x1, y1, x2, y2) = gep.bbox;
        let rx = x1.min(x2);
        let ry = y1.min(y2);
        let w = (x2 - x1).abs().max(24.0);
        let h = (y2 - y1).abs().max(32.0);
        svg.push_str(&format!(
            "<rect x=\"{rx:.2}\" y=\"{ry:.2}\" width=\"{w:.2}\" height=\"{h:.2}\" rx=\"1.0\" fill=\"{gel_bg}\" stroke=\"{ink}\" stroke-width=\"0.60\"/>\n"
        ));
        let nlanes = gep.lanes.len().max(1) as f64;
        let lane_w = w / nlanes;
        for (li, lane) in gep.lanes.iter().enumerate() {
            let lx = rx + (li as f64 + 0.5) * lane_w;
            let ww = lane_w * 0.58;
            let wh = 4.0;
            let wx = lx - ww * 0.5;
            let wy = ry + 6.0;
            svg.push_str(&format!(
                "<rect x=\"{wx:.2}\" y=\"{wy:.2}\" width=\"{ww:.2}\" height=\"{wh:.2}\" rx=\"0.5\" fill=\"{well_fill}\" stroke=\"{ink}\" stroke-width=\"0.50\"/>\n"
            ));
            let esc_name = lane
                .name
                .replace('&', "&amp;")
                .replace('<', "&lt;")
                .replace('>', "&gt;")
                .replace('"', "&quot;");
            svg.push_str(&format!(
                "<text x=\"{lx:.2}\" y=\"{:.2}\" font-size=\"7.5\" text-anchor=\"middle\" fill=\"{ink}\">{esc_name}</text>\n",
                ry - 3.0
            ));
            let bw = lane_w * 0.62;
            let bh = 2.2;
            let bx = lx - bw * 0.5;
            for &pos_f in &lane.bands {
                let by = ry + 12.0 + pos_f * (h - 16.0);
                svg.push_str(&format!(
                    "<rect x=\"{bx:.2}\" y=\"{:.2}\" width=\"{bw:.2}\" height=\"{bh:.2}\" rx=\"0.5\" fill=\"{band_col}\"/>\n",
                    by - bh * 0.5
                ));
            }
        }
    }
    svg
}

/// Finds all 3..=8-membered ring vertex polygons in `mol` for `Colors > Ring Fill Color`.
pub fn extract_ring_polygons(mol: &ChemMolecule) -> Vec<Vec<(f64, f64)>> {
    let rings = crate::find_chordless_small_rings(mol, 8);
    let mut polys = Vec::new();
    for (verts, _) in rings {
        if verts.len() >= 3 {
            let pts: Vec<(f64, f64)> = verts
                .iter()
                .filter_map(|&vi| mol.atoms.get(vi).map(|a| (a.x, a.y)))
                .collect();
            if pts.len() >= 3 {
                polys.push(pts);
            }
        }
    }
    polys
}

// ============================================================================
// Crossing-Bond Clearance (Bridge Gaps) & 3D Rear Opacity Helpers
// ============================================================================

/// Detects all strict segment-segment intersections between non-adjacent bonds in `mol`.
/// Returns a map from the **rear** bond index to the intersection coordinates `(ix, iy)`
/// where a front bond crosses over it, so renderers can cleanly split the rear bond with a bridge gap!
pub fn find_bond_crossings(mol: &ChemMolecule) -> HashMap<usize, Vec<(f64, f64)>> {
    let mut rear_gaps: HashMap<usize, Vec<(f64, f64)>> = HashMap::new();
    let nb = mol.bonds.len();
    for i in 0..nb {
        let bi = &mol.bonds[i];
        if !bi.visible || bi.begin_atom >= mol.atoms.len() || bi.end_atom >= mol.atoms.len() {
            continue;
        }
        let a1 = &mol.atoms[bi.begin_atom];
        let a2 = &mol.atoms[bi.end_atom];
        let (x1, y1, x2, y2) = (a1.x, a1.y, a2.x, a2.y);
        for j in (i + 1)..nb {
            let bj = &mol.bonds[j];
            if !bj.visible || bj.begin_atom >= mol.atoms.len() || bj.end_atom >= mol.atoms.len() {
                continue;
            }
            // Skip adjacent bonds sharing a vertex
            if bi.begin_atom == bj.begin_atom
                || bi.begin_atom == bj.end_atom
                || bi.end_atom == bj.begin_atom
                || bi.end_atom == bj.end_atom
            {
                continue;
            }
            let b1 = &mol.atoms[bj.begin_atom];
            let b2 = &mol.atoms[bj.end_atom];
            let (x3, y3, x4, y4) = (b1.x, b1.y, b2.x, b2.y);
            let denom = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4);
            if denom.abs() < 1e-6 {
                continue;
            }
            let t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / denom;
            let u = -((x1 - x2) * (y1 - y3) - (y1 - y2) * (x1 - x3)) / denom;
            if t > 0.14 && t < 0.86 && u > 0.14 && u < 0.86 {
                let ix = x1 + t * (x2 - x1);
                let iy = y1 + t * (y2 - y1);
                // Choose which bond is behind:
                // 1) If 3D coords exist, lower average Z is rear;
                // 2) Wedged/Bold bonds stay in front of plain/hashed bonds;
                // 3) Otherwise higher index is rear (deterministic).
                let zi = 0.5 * (a1.z_coord + a2.z_coord);
                let zj = 0.5 * (b1.z_coord + b2.z_coord);
                let is_front_style = |d: BondDisplay| {
                    matches!(d, BondDisplay::WedgeBegin | BondDisplay::WedgeEnd | BondDisplay::Bold)
                };
                let rear_idx = if mol.has_3d_coords && (zi - zj).abs() > 0.25 {
                    if zi < zj { i } else { j }
                } else if is_front_style(bi.display) && !is_front_style(bj.display) {
                    j
                } else if is_front_style(bj.display) && !is_front_style(bi.display) {
                    i
                } else {
                    j
                };
                rear_gaps.entry(rear_idx).or_default().push((ix, iy));
            }
        }
    }
    rear_gaps
}

/// Splits a segment `(x1, y1) -> (x2, y2)` into visible sub-segments leaving a clean `gap_radius`
/// clearance around every crossing point in `crossings`.
pub fn split_segment_for_crossings(
    x1: f64,
    y1: f64,
    x2: f64,
    y2: f64,
    crossings: &[(f64, f64)],
    gap_radius: f64,
) -> Vec<((f64, f64), (f64, f64))> {
    if crossings.is_empty() || gap_radius <= 0.1 {
        return vec![((x1, y1), (x2, y2))];
    }
    let dx = x2 - x1;
    let dy = y2 - y1;
    let len = dx.hypot(dy);
    if len < 1e-4 {
        return vec![((x1, y1), (x2, y2))];
    }
    let dt = (gap_radius / len).clamp(0.02, 0.35);
    let mut intervals: Vec<(f64, f64)> = crossings
        .iter()
        .map(|&(ix, iy)| {
            let t = (((ix - x1) * dx + (iy - y1) * dy) / (len * len)).clamp(0.0, 1.0);
            ((t - dt).max(0.0), (t + dt).min(1.0))
        })
        .collect();
    intervals.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let mut out = Vec::new();
    let mut cur = 0.0_f64;
    for (g0, g1) in intervals {
        if g0 > cur + 0.02 {
            out.push(((x1 + dx * cur, y1 + dy * cur), (x1 + dx * g0, y1 + dy * g0)));
        }
        cur = cur.max(g1);
    }
    if cur < 0.98 {
        out.push(((x1 + dx * cur, y1 + dy * cur), (x2, y2)));
    }
    out
}

/// Computes normalized Z depth `[0.0 = furthest back, 1.0 = frontmost]` for every atom in `mol`,
/// mapping to opacity in `[rear_opacity, 1.0]` when `mol.has_3d_coords` is true.
pub fn compute_3d_atom_opacities(mol: &ChemMolecule, rear_opacity: f32) -> Vec<f32> {
    let n = mol.atoms.len();
    let ro = rear_opacity.clamp(0.0, 1.0);
    if !mol.has_3d_coords || ro >= 0.995 || n == 0 {
        return vec![1.0; n];
    }
    let mut min_z = f64::INFINITY;
    let mut max_z = f64::NEG_INFINITY;
    for a in &mol.atoms {
        min_z = min_z.min(a.z_coord);
        max_z = max_z.max(a.z_coord);
    }
    let span = max_z - min_z;
    if span < 1e-4 {
        return vec![1.0; n];
    }
    mol.atoms
        .iter()
        .map(|a| {
            let t = ((a.z_coord - min_z) / span).clamp(0.0, 1.0) as f32;
            ro + t * (1.0 - ro)
        })
        .collect()
}

// ============================================================================
// Catalytic Cycle Builder & Clean-Up
// ============================================================================

/// Arranges `mol_indices` (3..=8 intermediates) neatly around an ellipse `(cx, cy, rx, ry)`
/// and adds curved reaction arrows connecting consecutive intermediates in the cycle!
pub fn arrange_catalytic_cycle(
    scene: &mut DocumentScene,
    next_id: &mut u32,
    mol_indices: &[usize],
    cx: f64,
    cy: f64,
    rx: f64,
    ry: f64,
    clockwise: bool,
) -> usize {
    let valid: Vec<usize> = mol_indices
        .iter()
        .copied()
        .filter(|&mi| mi < scene.molecules.len() && !scene.molecules[mi].atoms.is_empty())
        .collect();
    let n = valid.len();
    if n < 2 {
        return 0;
    }

    let mol_visual_radius = |m: &ChemMolecule| -> f64 {
        let (mut vx1, mut vy1, mut vx2, mut vy2) =
            (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for a in &m.atoms {
            let label_hw = a
                .label
                .as_deref()
                .map(|l| (l.chars().count() as f64) * 3.2)
                .unwrap_or(0.0);
            let label_hh = if a.label.is_some() { 6.0 } else { 0.0 };
            vx1 = vx1.min(a.x - label_hw);
            vx2 = vx2.max(a.x + label_hw);
            vy1 = vy1.min(a.y - label_hh);
            vy2 = vy2.max(a.y + label_hh);
        }
        if vx1.is_finite() {
            0.5 * (vx2 - vx1).hypot(vy2 - vy1).max(20.0)
        } else {
            10.0
        }
    };

    // Remove previous cycle arrows so Clean Up Cycle is idempotent. Only curved arrows whose tail and head
    // sit at the trimmed rim of two *different* cycle members are ours; user mechanism arrows survive.
    let old_centers: Vec<(f64, f64, f64)> = valid
        .iter()
        .filter_map(|&mi| {
            let m = &scene.molecules[mi];
            let (mut x1, mut y1, mut x2, mut y2) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
            for a in &m.atoms {
                x1 = x1.min(a.x);
                y1 = y1.min(a.y);
                x2 = x2.max(a.x);
                y2 = y2.max(a.y);
            }
            x1.is_finite().then(|| (0.5 * (x1 + x2), 0.5 * (y1 + y2), mol_visual_radius(m) + 12.0))
        })
        .collect();
    let near = |p: (f64, f64), i: usize| {
        let (x, y, r) = old_centers[i];
        (p.0 - x).hypot(p.1 - y) <= r
    };
    let k = old_centers.len();
    scene.arrows.retain(|a| {
        if a.arrowhead_head != "Curved" && a.arrowhead_head != "CurvedCCW" {
            return true;
        }
        let ours = (0..k).any(|i| near(a.tail, i) && (0..k).any(|j| j != i && near(a.head, j)));
        !ours
    });

    let mut centers = Vec::with_capacity(n);
    for (k, &mi) in valid.iter().enumerate() {
        let dir = if clockwise { 1.0 } else { -1.0 };
        let ang = -std::f64::consts::FRAC_PI_2 + dir * (k as f64) * std::f64::consts::TAU / (n as f64);
        let tx = cx + rx * ang.cos();
        let ty = cy + ry * ang.sin();
        let mut shift: Option<(f64, f64)> = None;
        if let Some(m) = scene.molecules.get_mut(mi) {
            let (mut x1, mut y1, mut x2, mut y2) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
            for a in &m.atoms {
                x1 = x1.min(a.x);
                y1 = y1.min(a.y);
                x2 = x2.max(a.x);
                y2 = y2.max(a.y);
            }
            if x1.is_finite() {
                let dx = tx - 0.5 * (x1 + x2);
                let dy = ty - 0.5 * (y1 + y2);
                for a in &mut m.atoms {
                    a.x += dx;
                    a.y += dy;
                }
                shift = Some((dx, dy));
            }
            let rad = mol_visual_radius(m);
            centers.push((tx, ty, rad));
        }
        if let Some((dx, dy)) = shift {
            for c in &mut scene.aromatic_circles {
                if c.molecule_idx == Some(mi) {
                    c.center_x += dx;
                    c.center_y += dy;
                }
            }
        }
    }

    // Connect consecutive intermediates along the cycle with clean curved arrows trimmed to bounding radii
    let arrow_kind = if clockwise { "Curved" } else { "CurvedCCW" };
    for k in 0..centers.len() {
        let (x1, y1, r1) = centers[k];
        let (x2, y2, r2) = centers[(k + 1) % centers.len()];
        let dvx = x2 - x1;
        let dvy = y2 - y1;
        let dist = dvx.hypot(dvy).max(1.0);
        let ux = dvx / dist;
        let uy = dvy / dist;
        let pad1 = (r1 + 10.0).min(dist * 0.35);
        let pad2 = (r2 + 10.0).min(dist * 0.35);
        let tail = (x1 + ux * pad1, y1 + uy * pad1);
        let head = (x2 - ux * pad2, y2 - uy * pad2);
        let aid = *next_id;
        *next_id += 1;
        scene.arrows.push(SceneArrow {
            id: aid,
            tail,
            head,
            arrowhead_head: arrow_kind.to_string(),
            arrowhead_tail: None,
            no_go: None,
            dipole: false,
        });
    }
    n
}

/// Inserts a starter 4-step Pd-catalyzed cross-coupling catalytic cycle ready to edit!
pub fn insert_starter_catalytic_cycle(scene: &mut DocumentScene, next_id: &mut u32, cx: f64, cy: f64) -> Vec<usize> {
    let labels = ["L₂Pd(0)", "Ar–Pd(II)–X", "Ar–Pd(II)–R", "L₂Pd(0) + Ar–R"];
    let mut idxs = Vec::new();
    for lbl in labels {
        let mut m = ChemMolecule::new();
        let aid = *next_id;
        *next_id += 1;
        let mut a = ChemAtom::new(aid, 46); // Pd
        a.label = Some(lbl.to_string());
        a.x = cx;
        a.y = cy;
        m.add_atom(a);
        idxs.push(scene.molecules.len());
        scene.molecules.push(m);
    }
    arrange_catalytic_cycle(scene, next_id, &idxs, cx, cy, 105.0, 88.0, true);
    idxs
}

// ============================================================================
// Live Linked Property & Name Captions
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LinkedCaptionKind {
    Formula,
    MolecularWeight,
    ExactMass,
    IupacName,
    FullSummary,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LinkedCaption {
    pub caption_id: u32,
    pub molecule_idx: usize,
    pub kind: LinkedCaptionKind,
    pub decimals: usize,
}

pub fn format_linked_caption_text(
    mol: &ChemMolecule,
    kind: LinkedCaptionKind,
    decimals: usize,
    live_name: &str,
) -> String {
    let rep = compute_analysis_report(mol);
    match kind {
        LinkedCaptionKind::Formula => format!("Formula: {}", rep.formula),
        LinkedCaptionKind::MolecularWeight => format!("MW: {:.*}", decimals, rep.mol_weight),
        LinkedCaptionKind::ExactMass => format!("Exact Mass: {:.*}", decimals, rep.exact_mass),
        LinkedCaptionKind::IupacName => live_name.to_string(),
        LinkedCaptionKind::FullSummary => format!(
            "{}  |  {}  |  MW: {:.*}",
            live_name, rep.formula, decimals, rep.mol_weight
        ),
    }
}

// ============================================================================
// Export Preferences (DPI, Margin, Copy Background)
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CopyBackground {
    Transparent,
    White,
    DarkSlide,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExportOptions {
    pub png_dpi: u32,
    pub svg_padding_pt: f64,
    pub copy_bg: CopyBackground,
}

impl Default for ExportOptions {
    fn default() -> Self {
        Self {
            png_dpi: 300,
            svg_padding_pt: 20.0,
            copy_bg: CopyBackground::Transparent,
        }
    }
}

impl ExportOptions {
    /// Converts target DPI (`150`, `300`, `600`) to raster pixel scale factor relative to 72 pt/in.
    pub fn png_scale(&self) -> f64 {
        (self.png_dpi.clamp(72, 1200) as f64) / 72.0
    }
}

// ============================================================================
// 2D -> 3D Conformer Lift (Pure-Rust Stereochemistry & Hybridization Preserving)
// ============================================================================

/// Lifts a 2D `ChemMolecule` into a clean 3D conformer (`has_3d_coords = true`) preserving:
/// - Planar sp²/aromatic rings & double bonds
/// - Tetrahedral Z-elevation on wedged (`+z`) and hashed (`-z`) stereobonds
/// - Gentle alternating chair-like puckering on saturated 6-membered rings and sp³ chains
pub fn lift_molecule_2d_to_3d(mol: &ChemMolecule) -> ChemMolecule {
    let mut out = mol.clone();
    if out.atoms.is_empty() {
        return out;
    }
    if out.has_3d_coords && out.atoms.iter().any(|a| a.z_coord.abs() > 0.25) {
        return out;
    }
    let n = out.atoms.len();
    let mut is_unsat = vec![false; n];
    let mut adj: Vec<Vec<(usize, BondDisplay)>> = vec![Vec::new(); n];
    for b in &out.bonds {
        if b.begin_atom < n && b.end_atom < n {
            if b.order >= 2 {
                is_unsat[b.begin_atom] = true;
                is_unsat[b.end_atom] = true;
            }
            adj[b.begin_atom].push((b.end_atom, b.display));
            adj[b.end_atom].push((b.begin_atom, match b.display {
                BondDisplay::WedgeBegin => BondDisplay::WedgeEnd,
                BondDisplay::WedgeEnd => BondDisplay::WedgeBegin,
                BondDisplay::WedgedHashBegin => BondDisplay::WedgedHashEnd,
                BondDisplay::WedgedHashEnd => BondDisplay::WedgedHashBegin,
                other => other,
            }));
        }
    }

    // 1. Honor explicit stereo wedges / hashes first
    let mut z = vec![0.0_f64; n];
    let mut pinned = vec![false; n];
    for b in &out.bonds {
        if b.begin_atom >= n || b.end_atom >= n {
            continue;
        }
        let dlen = (out.atoms[b.end_atom].x - out.atoms[b.begin_atom].x)
            .hypot(out.atoms[b.end_atom].y - out.atoms[b.begin_atom].y)
            .max(10.0);
        let lift = dlen * 0.62;
        match b.display {
            BondDisplay::WedgeBegin | BondDisplay::HollowWedgeBegin => {
                z[b.end_atom] = lift;
                pinned[b.end_atom] = true;
            }
            BondDisplay::WedgeEnd | BondDisplay::HollowWedgeEnd => {
                z[b.begin_atom] = lift;
                pinned[b.begin_atom] = true;
            }
            BondDisplay::WedgedHashBegin | BondDisplay::Hash => {
                z[b.end_atom] = -lift;
                pinned[b.end_atom] = true;
            }
            BondDisplay::WedgedHashEnd => {
                z[b.begin_atom] = -lift;
                pinned[b.begin_atom] = true;
            }
            _ => {}
        }
    }

    // 2. Apply alternating sp3 tetrahedral / chair-like Z puckering on non-unsaturated atoms
    let mut visited = vec![false; n];
    for start in 0..n {
        if visited[start] {
            continue;
        }
        let mut queue = std::collections::VecDeque::new();
        visited[start] = true;
        queue.push_back((start, 0usize));
        while let Some((u, depth)) = queue.pop_front() {
            if !pinned[u] && !is_unsat[u] && adj[u].len() >= 2 {
                let sign = if depth % 2 == 0 { 1.0 } else { -1.0 };
                let amp = if adj[u].len() >= 3 { 4.8 } else { 3.2 };
                z[u] = sign * amp;
            }
            for &(v, _) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    queue.push_back((v, depth + 1));
                }
            }
        }
    }

    // Center mean Z to 0
    let mean_z = z.iter().sum::<f64>() / (n as f64);
    for (i, a) in out.atoms.iter_mut().enumerate() {
        a.z_coord = z[i] - mean_z;
    }
    out.has_3d_coords = true;
    out
}

// ============================================================================
// Smart Reverse-Order Group Typing (Left-Facing Bond End Abbreviations)
// ============================================================================

/// Recognizes reversed left-facing functional group abbreviations (e.g. `O2N`, `MeO`, `AcO`,
/// `F3C`, `HO`, `H2N`, `BocHN`, `HO2C`) and returns `(canonical_nickname, formatted_display)`.
pub fn resolve_reverse_abbreviation(raw: &str) -> Option<(&'static str, &'static str)> {
    let clean: String = raw.trim().replace(['-', '–', '—'], "");
    match clean.as_str() {
        "HO" => Some(("OH", "HO")),
        "HS" => Some(("SH", "HS")),
        "H2N" | "H₂N" => Some(("NH2", "H₂N")),
        "H3N+" | "H₃N⁺" => Some(("NH3+", "H₃N⁺")),
        "O2N" | "O₂N" => Some(("NO2", "O₂N")),
        "ON" => Some(("NO", "ON")),
        "NC" => Some(("CN", "NC")),
        "MeO" => Some(("OMe", "MeO")),
        "EtO" => Some(("OEt", "EtO")),
        "PrO" => Some(("OPr", "PrO")),
        "iPrO" => Some(("OiPr", "iPrO")),
        "BuO" => Some(("OBu", "BuO")),
        "tBuO" => Some(("OtBu", "tBuO")),
        "PhO" => Some(("OPh", "PhO")),
        "BnO" => Some(("OBn", "BnO")),
        "AcO" => Some(("OAc", "AcO")),
        "BzO" => Some(("OBz", "BzO")),
        "MsO" => Some(("OMs", "MsO")),
        "TsO" => Some(("OTs", "TsO")),
        "TfO" => Some(("OTf", "TfO")),
        "F3C" | "F₃C" => Some(("CF3", "F₃C")),
        "Cl3C" | "Cl₃C" => Some(("CCl3", "Cl₃C")),
        "F3CO" | "F₃CO" => Some(("OCF3", "F₃CO")),
        "MeS" => Some(("SMe", "MeS")),
        "PhS" => Some(("SPh", "PhS")),
        "Me2N" | "Me₂N" => Some(("NMe2", "Me₂N")),
        "Et2N" | "Et₂N" => Some(("NEt2", "Et₂N")),
        "AcHN" => Some(("NHAc", "AcHN")),
        "BocHN" => Some(("NHBoc", "BocHN")),
        "CbzHN" => Some(("NHCbz", "CbzHN")),
        "FmocHN" => Some(("NHFmoc", "FmocHN")),
        "TsHN" => Some(("NHTs", "TsHN")),
        "HO2C" | "HO₂C" | "HOOC" => Some(("COOH", "HO₂C")),
        "MeO2C" | "MeO₂C" => Some(("CO2Me", "MeO₂C")),
        "EtO2C" | "EtO₂C" => Some(("CO2Et", "EtO₂C")),
        "tBuO2C" | "tBuO₂C" => Some(("CO2tBu", "tBuO₂C")),
        "H2NOC" | "H₂NOC" => Some(("CONH2", "H₂NOC")),
        "OHC" => Some(("CHO", "OHC")),
        "Me3Si" | "Me₃Si" => Some(("TMS", "Me₃Si")),
        "TBDMSO" => Some(("OTBDMS", "TBDMSO")),
        "TBSO" => Some(("OTBS", "TBSO")),
        "TIPSO" => Some(("OTIPS", "TIPSO")),
        "THPO" => Some(("OTHP", "THPO")),
        "MOMO" => Some(("OMOM", "MOMO")),
        _ => None,
    }
}

// ============================================================================
// Chemistry-Aware Document Diff / Compare
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DiffStatus {
    Unchanged,
    Added,
    Removed,
    Modified,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MolDiffEntry {
    pub status: DiffStatus,
    pub left_index: Option<usize>,
    pub right_index: Option<usize>,
    pub left_formula: String,
    pub right_formula: String,
    pub left_smiles: String,
    pub right_smiles: String,
    pub left_mw: f64,
    pub right_mw: f64,
    pub summary: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct DocumentDiff {
    pub left_name: String,
    pub right_name: String,
    pub entries: Vec<MolDiffEntry>,
    pub added_captions: Vec<String>,
    pub removed_captions: Vec<String>,
    pub arrow_delta: isize,
    pub table_delta: isize,
    pub tlc_delta: isize,
    pub curve_delta: isize,
    pub graphic_delta: isize,
    pub energy_profile_delta: isize,
    pub gel_plate_delta: isize,
    pub arrows_modified: bool,
    pub curves_modified: bool,
    pub graphics_modified: bool,
    pub tables_modified: bool,
    pub tlc_modified: bool,
    pub energy_profiles_modified: bool,
    pub gel_plates_modified: bool,
    pub header_footer_modified: bool,
}

impl DocumentDiff {
    pub fn has_changes(&self) -> bool {
        self.entries.iter().any(|e| e.status != DiffStatus::Unchanged)
            || !self.added_captions.is_empty()
            || !self.removed_captions.is_empty()
            || self.arrow_delta != 0
            || self.table_delta != 0
            || self.tlc_delta != 0
            || self.curve_delta != 0
            || self.graphic_delta != 0
            || self.energy_profile_delta != 0
            || self.gel_plate_delta != 0
            || self.arrows_modified
            || self.curves_modified
            || self.graphics_modified
            || self.tables_modified
            || self.tlc_modified
            || self.energy_profiles_modified
            || self.gel_plates_modified
            || self.header_footer_modified
    }

    pub fn format_text_report(&self) -> String {
        let mut out = format!("Chemical Diff: {}  vs  {}\n", self.left_name, self.right_name);
        let unchanged = self.entries.iter().filter(|e| e.status == DiffStatus::Unchanged).count();
        let modified = self.entries.iter().filter(|e| e.status == DiffStatus::Modified).count();
        let added = self.entries.iter().filter(|e| e.status == DiffStatus::Added).count();
        let removed = self.entries.iter().filter(|e| e.status == DiffStatus::Removed).count();
        out.push_str(&format!(
            "Molecules: {unchanged} unchanged, {modified} modified, {added} added, {removed} removed\n"
        ));
        for e in &self.entries {
            let tag = match e.status {
                DiffStatus::Unchanged => "  [=]",
                DiffStatus::Modified => "  [~]",
                DiffStatus::Added => "  [+]",
                DiffStatus::Removed => "  [-]",
            };
            out.push_str(&format!("{tag} {}\n", e.summary));
        }
        for c in &self.added_captions {
            out.push_str(&format!("  [+caption] {c}\n"));
        }
        for c in &self.removed_captions {
            out.push_str(&format!("  [-caption] {c}\n"));
        }
        if self.arrow_delta != 0 || self.table_delta != 0 || self.tlc_delta != 0 {
            out.push_str(&format!(
                "Objects delta: arrows {:+}, tables {:+}, TLC plates {:+}\n",
                self.arrow_delta, self.table_delta, self.tlc_delta
            ));
        }
        if self.curve_delta != 0
            || self.graphic_delta != 0
            || self.energy_profile_delta != 0
            || self.gel_plate_delta != 0
        {
            out.push_str(&format!(
                "Extended delta: curves {:+}, graphics {:+}, energy profiles {:+}, gel plates {:+}\n",
                self.curve_delta, self.graphic_delta, self.energy_profile_delta, self.gel_plate_delta
            ));
        }
        let mut mod_parts = Vec::new();
        if self.arrows_modified { mod_parts.push("arrows"); }
        if self.curves_modified { mod_parts.push("curves"); }
        if self.graphics_modified { mod_parts.push("graphics"); }
        if self.tables_modified { mod_parts.push("tables"); }
        if self.tlc_modified { mod_parts.push("TLC plates"); }
        if self.energy_profiles_modified { mod_parts.push("energy profiles"); }
        if self.gel_plates_modified { mod_parts.push("gel plates"); }
        if self.header_footer_modified { mod_parts.push("header/footer"); }
        if !mod_parts.is_empty() {
            out.push_str(&format!("Modified scene sections: {}\n", mod_parts.join(", ")));
        }
        out
    }
}

/// Compares two `InteractiveDocument` instances chemically by SMILES, molecular formula, MW,
/// stereochemistry, captions, and reaction objects rather than raw XML lines.
pub fn compare_documents(left: &crate::InteractiveDocument, right: &crate::InteractiveDocument) -> DocumentDiff {
    let summarize = |m: &ChemMolecule| -> (String, String, f64, usize, Vec<u8>, Vec<u8>) {
        let rep = compute_analysis_report(m);
        let smi = chiralcraft_formats::molecule_to_smiles(m);
        let stereo_cnt = m
            .bonds
            .iter()
            .filter(|b| !matches!(b.display, BondDisplay::Solid))
            .count();
        let st = chiralcraft_chem::perceive_stereochemistry(m);
        let mut atom_st: Vec<u8> = st.atom_stereo.values().copied().collect();
        atom_st.sort_unstable();
        let mut bond_st: Vec<u8> = st.bond_stereo.values().copied().collect();
        bond_st.sort_unstable();
        (rep.formula, smi, rep.mol_weight, stereo_cnt, atom_st, bond_st)
    };

    let l_info: Vec<_> = left.scene.molecules.iter().map(summarize).collect();
    let r_info: Vec<_> = right.scene.molecules.iter().map(summarize).collect();
    let mut l_matched = vec![false; l_info.len()];
    let mut r_matched = vec![false; r_info.len()];
    let mut entries = Vec::new();

    // Pass 1: exact chemical match (same formula + SMILES + stereobonds + perceived CIP R/S & E/Z multiset)
    for (li, (lf, ls, lmw, lst, las, lbs)) in l_info.iter().enumerate() {
        if let Some(ri) = r_info.iter().enumerate().position(|(ri, (rf, rs, _, rst, ras, rbs))| {
            !r_matched[ri] && lf == rf && ls == rs && lst == rst && las == ras && lbs == rbs
        }) {
            l_matched[li] = true;
            r_matched[ri] = true;
            entries.push(MolDiffEntry {
                status: DiffStatus::Unchanged,
                left_index: Some(li),
                right_index: Some(ri),
                left_formula: lf.clone(),
                right_formula: r_info[ri].0.clone(),
                left_smiles: ls.clone(),
                right_smiles: r_info[ri].1.clone(),
                left_mw: *lmw,
                right_mw: r_info[ri].2,
                summary: format!("Mol #{}: {} ({}) unchanged", li + 1, lf, ls),
            });
        }
    }

    // Pass 2: pair remaining by position/index as Modified
    let rem_l: Vec<usize> = (0..l_info.len()).filter(|&i| !l_matched[i]).collect();
    let rem_r: Vec<usize> = (0..r_info.len()).filter(|&i| !r_matched[i]).collect();
    let pair_n = rem_l.len().min(rem_r.len());
    for k in 0..pair_n {
        let li = rem_l[k];
        let ri = rem_r[k];
        let (lf, ls, lmw, lst, las, lbs) = &l_info[li];
        let (rf, rs, rmw, rst, ras, rbs) = &r_info[ri];
        let dmw = rmw - lmw;
        let reason = if ls == rs && (lst != rst || las != ras || lbs != rbs) {
            format!("stereochemistry changed ({lst} -> {rst} stereobonds)")
        } else {
            format!("{lf} ({ls}) -> {rf} ({rs}), ΔMW {dmw:+.2}")
        };
        entries.push(MolDiffEntry {
            status: DiffStatus::Modified,
            left_index: Some(li),
            right_index: Some(ri),
            left_formula: lf.clone(),
            right_formula: rf.clone(),
            left_smiles: ls.clone(),
            right_smiles: rs.clone(),
            left_mw: *lmw,
            right_mw: *rmw,
            summary: format!("Mol #{} -> #{}: {reason}", li + 1, ri + 1),
        });
    }
    for &li in rem_l.iter().skip(pair_n) {
        let (lf, ls, lmw, _, _, _) = &l_info[li];
        entries.push(MolDiffEntry {
            status: DiffStatus::Removed,
            left_index: Some(li),
            right_index: None,
            left_formula: lf.clone(),
            right_formula: String::new(),
            left_smiles: ls.clone(),
            right_smiles: String::new(),
            left_mw: *lmw,
            right_mw: 0.0,
            summary: format!("Removed Mol #{}: {} ({}, MW {:.2})", li + 1, lf, ls, lmw),
        });
    }
    for &ri in rem_r.iter().skip(pair_n) {
        let (rf, rs, rmw, _, _, _) = &r_info[ri];
        entries.push(MolDiffEntry {
            status: DiffStatus::Added,
            left_index: None,
            right_index: Some(ri),
            left_formula: String::new(),
            right_formula: rf.clone(),
            left_smiles: String::new(),
            right_smiles: rs.clone(),
            left_mw: 0.0,
            right_mw: *rmw,
            summary: format!("Added Mol #{}: {} ({}, MW {:.2})", ri + 1, rf, rs, rmw),
        });
    }

    let mut l_counts: HashMap<&str, usize> = HashMap::new();
    for c in &left.scene.captions {
        *l_counts.entry(c.text.as_str()).or_insert(0) += 1;
    }
    let mut r_counts: HashMap<&str, usize> = HashMap::new();
    for c in &right.scene.captions {
        *r_counts.entry(c.text.as_str()).or_insert(0) += 1;
    }
    let mut added_captions = Vec::new();
    for c in &right.scene.captions {
        if let Some(cnt) = l_counts.get_mut(c.text.as_str()) {
            if *cnt > 0 {
                *cnt -= 1;
                continue;
            }
        }
        added_captions.push(c.text.clone());
    }
    let mut removed_captions = Vec::new();
    for c in &left.scene.captions {
        if let Some(cnt) = r_counts.get_mut(c.text.as_str()) {
            if *cnt > 0 {
                *cnt -= 1;
                continue;
            }
        }
        removed_captions.push(c.text.clone());
    }

    DocumentDiff {
        left_name: left.name.clone(),
        right_name: right.name.clone(),
        entries,
        added_captions,
        removed_captions,
        arrow_delta: (right.scene.arrows.len() as isize) - (left.scene.arrows.len() as isize),
        table_delta: (right.scene.tables.len() as isize) - (left.scene.tables.len() as isize),
        tlc_delta: (right.scene.tlc_plates.len() as isize) - (left.scene.tlc_plates.len() as isize),
        curve_delta: (right.scene.curves.len() as isize) - (left.scene.curves.len() as isize),
        graphic_delta: (right.scene.graphics.len() as isize) - (left.scene.graphics.len() as isize),
        energy_profile_delta: (right.scene.energy_profiles.len() as isize)
            - (left.scene.energy_profiles.len() as isize),
        gel_plate_delta: (right.scene.gel_plates.len() as isize)
            - (left.scene.gel_plates.len() as isize),
        arrows_modified: left.scene.arrows != right.scene.arrows,
        curves_modified: left.scene.curves != right.scene.curves,
        graphics_modified: left.scene.graphics != right.scene.graphics,
        tables_modified: left.scene.tables != right.scene.tables,
        tlc_modified: left.scene.tlc_plates != right.scene.tlc_plates,
        energy_profiles_modified: left.scene.energy_profiles != right.scene.energy_profiles,
        gel_plates_modified: left.scene.gel_plates != right.scene.gel_plates,
        header_footer_modified: left.scene.header_footer != right.scene.header_footer,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AromaticCircle, CaptionNode, DocumentSettings, InteractiveDocument, LabelJustification};

    #[test]
    fn test_catalytic_cycle_cleanup_idempotent_and_keeps_user_curved_arrows() {
        let mut scene = DocumentScene::default();
        let mut nid = 1000u32;
        // User mechanism arrow far from the cycle.
        scene.arrows.push(SceneArrow {
            id: 1,
            tail: (600.0, 600.0),
            head: (640.0, 620.0),
            arrowhead_head: "Curved".to_string(),
            arrowhead_tail: None,
            no_go: None,
            dipole: false,
        });
        let idxs = insert_starter_catalytic_cycle(&mut scene, &mut nid, 250.0, 210.0);
        assert_eq!(scene.arrows.len(), 1 + 4);
        arrange_catalytic_cycle(&mut scene, &mut nid, &idxs, 250.0, 210.0, 105.0, 88.0, true);
        assert_eq!(scene.arrows.len(), 1 + 4, "re-running cleanup must replace, not duplicate");
        assert!(scene.arrows.iter().any(|a| a.id == 1), "user curved arrow must survive");
    }

    #[test]
    fn test_catalytic_cycle_ccw_and_aromatic_circle_translation() {
        let mut scene = DocumentScene::default();
        let mut nid = 200u32;
        let idxs = insert_starter_catalytic_cycle(&mut scene, &mut nid, 200.0, 200.0);
        // Attach an aromatic circle to member 0 at its current position
        let (x0, y0) = (scene.molecules[idxs[0]].atoms[0].x, scene.molecules[idxs[0]].atoms[0].y);
        scene.aromatic_circles.push(AromaticCircle {
            molecule_idx: Some(idxs[0]),
            center_x: x0,
            center_y: y0,
            radius: 10.0,
        });
        arrange_catalytic_cycle(&mut scene, &mut nid, &idxs, 320.0, 260.0, 110.0, 90.0, false);
        assert_eq!(scene.arrows.len(), 4);
        assert!(
            scene.arrows.iter().all(|a| a.arrowhead_head == "CurvedCCW"),
            "CCW catalytic cycle must emit CurvedCCW arrows"
        );
        let (nx0, ny0) = (scene.molecules[idxs[0]].atoms[0].x, scene.molecules[idxs[0]].atoms[0].y);
        assert!((scene.aromatic_circles[0].center_x - nx0).abs() < 1e-6);
        assert!((scene.aromatic_circles[0].center_y - ny0).abs() < 1e-6);
        // Re-running CCW cleanup remains idempotent
        arrange_catalytic_cycle(&mut scene, &mut nid, &idxs, 320.0, 260.0, 110.0, 90.0, false);
        assert_eq!(scene.arrows.len(), 4);
    }

    #[test]
    fn test_gel_plates_cdxml_and_svg_roundtrip() {
        let mut plate = SceneGelPlate::default_at(7, 40.0, 50.0);
        plate.lanes.push(GelLane {
            name: "Ctrl;A:1|2,3%".to_string(),
            bands: vec![0.25, 0.75],
        });
        let xml = serialize_gel_plates_cdxml(&[plate.clone()]);
        assert!(xml.contains("ChiralCraftGelPlate"));
        let wrapped = format!("<CDXML><page id=\"1\">{xml}</page></CDXML>");
        let restored = restore_gel_plates_from_cdxml(&wrapped);
        assert_eq!(restored.len(), 1);
        assert_eq!(restored[0].id, 7);
        assert_eq!(restored[0].lanes.len(), plate.lanes.len());
        assert_eq!(restored[0].lanes[4].name, "Ctrl;A:1|2,3%");
        assert!((restored[0].lanes[4].bands[0] - 0.25).abs() < 1e-4);

        let svg = render_gel_plates_svg(&restored, true);
        assert!(svg.contains("<rect") && svg.contains("Ctrl;A:1|2,3%"));
    }

    #[test]
    fn test_stoichiometry_rtl_vertical_and_retrosynthetic() {
        let mk_mol = |x: f64, y: f64| {
            let mut m = ChemMolecule::new();
            let mut a = ChemAtom::new(1, 6);
            a.x = x;
            a.y = y;
            m.add_atom(a);
            m
        };
        // Right-to-left arrow: right molecule is Reactant, left molecule is Product
        let mut rtl = DocumentScene::default();
        rtl.molecules.push(mk_mol(260.0, 100.0));
        rtl.molecules.push(mk_mol(40.0, 100.0));
        rtl.arrows.push(SceneArrow {
            id: 1,
            tail: (200.0, 100.0),
            head: (100.0, 100.0),
            arrowhead_head: "Full".to_string(),
            arrowhead_tail: None,
            no_go: None,
            dipole: false,
        });
        let rows = build_stoichiometry_rows(&rtl, 1.0);
        assert_eq!(rows[0].role, "Reactant");
        assert_eq!(rows[1].role, "Product");

        // Retrosynthetic LTR arrow (Target => Synthon): left Target is Product, right Synthon is Reactant
        let mut retro = DocumentScene::default();
        retro.molecules.push(mk_mol(40.0, 100.0));
        retro.molecules.push(mk_mol(260.0, 100.0));
        retro.arrows.push(SceneArrow {
            id: 2,
            tail: (100.0, 100.0),
            head: (200.0, 100.0),
            arrowhead_head: "Retrosynthetic".to_string(),
            arrowhead_tail: None,
            no_go: None,
            dipole: false,
        });
        let retro_rows = build_stoichiometry_rows(&retro, 1.0);
        assert_eq!(retro_rows[0].role, "Product");
        assert_eq!(retro_rows[1].role, "Reactant");
    }

    #[test]
    fn test_compare_documents_multiset_captions_and_scene_objects() {
        let mut left = InteractiveDocument::new_saved_seed("L", DocumentSettings::acs_document_1996());
        let cap = |id: u32, text: &str| CaptionNode {
            id,
            x: 10.0,
            y: 10.0,
            text: text.to_string(),
            element: None,
            generic_nickname: None,
            warning: None,
            justification: LabelJustification::Left,
        };
        left.scene.captions.push(cap(1, "+"));
        let mut right = left.clone();
        right.scene.captions.push(cap(2, "+"));
        let diff = compare_documents(&left, &right);
        assert!(diff.has_changes());
        assert_eq!(diff.added_captions, vec!["+".to_string()]);
        assert!(diff.removed_captions.is_empty());

        let mut right_gel = left.clone();
        right_gel.scene.gel_plates.push(SceneGelPlate::default_at(1, 10.0, 10.0));
        let diff_gel = compare_documents(&left, &right_gel);
        assert!(diff_gel.has_changes());
        assert_eq!(diff_gel.gel_plate_delta, 1);
    }

    #[test]
    fn test_green_chem_metrics_addition_condensation_yield_and_empty() {
        let mk_row = |mol_idx: usize, role: &str, mw: f64, eq: f64, base_mmol: f64| {
            let mut r = StoichiometryRow {
                mol_idx,
                role: role.to_string(),
                label: format!("{role} {}", mol_idx + 1),
                formula: String::new(),
                mw,
                equivalents: eq,
                mmol: 0.0,
                mass_mg: 0.0,
                density_g_ml: 1.0,
                volume_ul: 0.0,
                yield_pct: 100.0,
            };
            r.recalculate(base_mmol);
            r
        };

        // 1. 100% Atom Economy addition (Diels-Alder: butadiene 54.09 + ethylene 28.05 -> cyclohexene 82.14)
        let da_rows = vec![
            mk_row(0, "Reactant", 54.09, 1.0, 1.0),
            mk_row(1, "Reactant", 28.05, 1.0, 1.0),
            mk_row(2, "Product", 82.14, 1.0, 1.0),
        ];
        let da_100 = compute_green_chem_metrics(&da_rows, 100.0);
        assert!((da_100.atom_economy_pct.unwrap() - 100.0).abs() < 1e-6);
        assert!((da_100.reaction_mass_efficiency_pct.unwrap() - 100.0).abs() < 1e-6);
        assert!(da_100.e_factor.unwrap().abs() < 1e-6);
        assert!((da_100.product_mw - 82.14).abs() < 1e-6);
        assert!((da_100.reactants_mw_sum - 82.14).abs() < 1e-6);

        // 2. Condensation with byproduct (Aspirin: salicylic acid 138.12 + Ac2O 102.09 -> aspirin 180.16)
        let aspirin_rows = vec![
            mk_row(0, "Reactant", 138.12, 1.0, 1.0),
            mk_row(1, "Reactant", 102.09, 1.0, 1.0),
            mk_row(2, "Product", 180.16, 1.0, 1.0),
        ];
        // At 80% yield: AE = 180.16 / 240.21 * 100 = 75.001%, RME = 144.128 / 240.21 * 100 = 60.001%,
        // E-factor = (240.21 - 144.128) / 144.128 = 0.66664
        let asp_80 = compute_green_chem_metrics(&aspirin_rows, 80.0);
        assert!((asp_80.atom_economy_pct.unwrap() - 75.00104).abs() < 0.01);
        assert!((asp_80.reaction_mass_efficiency_pct.unwrap() - 60.00083).abs() < 0.01);
        assert!((asp_80.e_factor.unwrap() - 0.66664).abs() < 0.001);

        // 3. Empty and no-product edge cases
        let empty = compute_green_chem_metrics(&[], 80.0);
        assert_eq!(empty, GreenChemMetrics::default());

        let no_prod = compute_green_chem_metrics(&[mk_row(0, "Reactant", 100.0, 1.0, 1.0)], 80.0);
        assert_eq!(no_prod.atom_economy_pct, None);
        assert_eq!(no_prod.reaction_mass_efficiency_pct, None);
        assert_eq!(no_prod.e_factor, None);
        assert!((no_prod.reactants_mw_sum - 100.0).abs() < 1e-6);
        assert_eq!(no_prod.product_mw, 0.0);

        // 4. Extreme 1e307 scale overflow must not fabricate 100% RME / 0.0 E-Factor or inf
        let huge_rows = vec![
            mk_row(0, "Reactant", 138.12, 1.0, 1e307),
            mk_row(1, "Reactant", 102.09, 1.0, 1e307),
            mk_row(2, "Product", 180.16, 1.0, 1e307),
        ];
        let huge_m = compute_green_chem_metrics(&huge_rows, 80.0);
        assert!((huge_m.atom_economy_pct.unwrap() - 75.00104).abs() < 0.01);
        assert_eq!(huge_m.reaction_mass_efficiency_pct, None);
        assert_eq!(huge_m.e_factor, None);
    }
}
