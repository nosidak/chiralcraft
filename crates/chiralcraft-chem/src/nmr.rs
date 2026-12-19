//! Pure-Rust ¹H-NMR and ¹³C-NMR Chemical Shift & Multiplet Prediction Engine
//! for ChiralCraft parity (`Structure > Predict 1H-NMR / 13C-NMR Shifts`).
//!
//! Computes chemically realistic δ (ppm) chemical shifts, vicinal ³J splitting multiplicities,
//! per-atom shift assignments, simulated Lorentzian spectrum curves, and publication-ready
//! NMR multiplet reports directly from `ChemMolecule` + `CcVal` + `CcAromaticityInfo`.

use std::collections::BTreeMap;

use crate::{CcAromaticityInfo, CcVal, ChemMolecule};

#[derive(Debug, Clone, PartialEq)]
pub struct NmrPeak {
    pub atom_idx: usize,
    pub shift_ppm: f64,
    pub protons: i32,
    pub multiplicity: String,
    pub j_hz: Vec<f64>,
    pub environment: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct NmrPrediction {
    pub nucleus: &'static str,
    pub freq_mhz: f64,
    pub peaks: Vec<NmrPeak>,
    pub report_text: String,
}

impl NmrPrediction {
    /// Evaluates a Lorentzian sum spectrum over `n_points` spanning `[min_ppm, max_ppm]`.
    /// Returns `(ppm, intensity)` normalized to `0.0..=1.0`.
    pub fn simulate_spectrum(&self, min_ppm: f64, max_ppm: f64, n_points: usize) -> Vec<(f64, f64)> {
        let n = n_points.max(32);
        let gamma = if self.nucleus == "1H" { 0.035 } else { 0.45 };
        let mut pts = Vec::with_capacity(n);
        let mut max_i = 1e-6_f64;

        let freq = if self.freq_mhz.is_finite() && self.freq_mhz > 0.0 {
            self.freq_mhz
        } else if self.nucleus == "1H" {
            400.0
        } else {
            100.0
        };
        for k in 0..n {
            let ppm = min_ppm + (max_ppm - min_ppm) * (k as f64) / ((n - 1) as f64);
            let mut y = 0.0;
            for pk in &self.peaks {
                let weight = (pk.protons.max(1) as f64).min(9.0);
                // Render multiplet sub-lines for 1H-NMR
                let sublines: Vec<(f64, f64)> = if self.nucleus == "1H" && !pk.j_hz.is_empty() {
                    let dj = pk.j_hz[0] / freq;
                    match pk.multiplicity.as_str() {
                        m if binomial_lines(m).is_some() => {
                            let lines = binomial_lines(m).unwrap_or(1);
                            let total = (1u64 << (lines - 1)) as f64;
                            let mut coeff = 1.0_f64;
                            (0..lines)
                                .map(|k| {
                                    let w = coeff / total;
                                    coeff = coeff * ((lines - 1 - k) as f64) / ((k + 1) as f64);
                                    ((k as f64 - (lines - 1) as f64 * 0.5) * dj, w)
                                })
                                .collect()
                        }
                        "dd" => {
                            let dj2 = pk.j_hz.get(1).copied().unwrap_or(2.2) / freq;
                            vec![
                                (-0.5 * dj - 0.5 * dj2, 0.25),
                                (-0.5 * dj + 0.5 * dj2, 0.25),
                                (0.5 * dj - 0.5 * dj2, 0.25),
                                (0.5 * dj + 0.5 * dj2, 0.25),
                            ]
                        }
                        "m" => vec![
                            (-1.2 * dj, 0.15),
                            (-0.6 * dj, 0.25),
                            (0.0, 0.30),
                            (0.6 * dj, 0.25),
                            (1.2 * dj, 0.15),
                        ],
                        _ => vec![(0.0, 1.0)],
                    }
                } else {
                    vec![(0.0, 1.0)]
                };
                for (off, rel) in sublines {
                    let dx = ppm - (pk.shift_ppm + off);
                    y += weight * rel * (gamma * gamma) / (dx * dx + gamma * gamma);
                }
            }
            if y > max_i {
                max_i = y;
            }
            pts.push((ppm, y));
        }
        for p in &mut pts {
            p.1 /= max_i;
        }
        pts
    }
}

/// First-order n+1 rule (equal ³J): `n` vicinal protons give n+1 lines.
fn n_plus_one_multiplicity(n: i32, aromatic: bool) -> (String, Vec<f64>) {
    let name = match n {
        i32::MIN..=0 => return ("s".to_string(), Vec::new()),
        1 => "d",
        2 => "t",
        3 => "q",
        4 => "quint",
        5 => "sext",
        6 => "sept",
        _ => "m",
    };
    (name.to_string(), vec![if aromatic { 7.8 } else { 7.1 }])
}

/// Binomial (Pascal) line count for first-order multiplicity labels; `None` for others.
fn binomial_lines(mult: &str) -> Option<usize> {
    match mult {
        "d" => Some(2),
        "t" => Some(3),
        "q" => Some(4),
        "quint" => Some(5),
        "sext" => Some(6),
        "sept" => Some(7),
        _ => None,
    }
}

fn bond_order_between(mol: &ChemMolecule, u: usize, v: usize) -> i32 {
    mol.bonds
        .iter()
        .find(|b| (b.begin_atom == u && b.end_atom == v) || (b.begin_atom == v && b.end_atom == u))
        .map(|b| b.order)
        .unwrap_or(1)
}

fn has_carbonyl_o(mol: &ChemMolecule, c_idx: usize) -> bool {
    mol.neighbors(c_idx)
        .iter()
        .any(|&(nb, bi)| mol.atoms[nb].z == 8 && mol.bonds[bi].order == 2)
}

fn is_carboxyl_carbon(mol: &ChemMolecule, c_idx: usize) -> bool {
    if mol.atoms[c_idx].z != 6 {
        return false;
    }
    let mut dbl_o = false;
    let mut sgl_o = false;
    for &(nb, bi) in &mol.neighbors(c_idx) {
        if mol.atoms[nb].z == 8 {
            if mol.bonds[bi].order == 2 {
                dbl_o = true;
            } else if mol.bonds[bi].order == 1 {
                sgl_o = true;
            }
        }
    }
    dbl_o && sgl_o
}

fn is_amide_carbon(mol: &ChemMolecule, c_idx: usize) -> bool {
    mol.atoms[c_idx].z == 6
        && has_carbonyl_o(mol, c_idx)
        && mol.neighbors(c_idx).iter().any(|&(nb, _)| mol.atoms[nb].z == 7)
}

fn is_nitro_n(mol: &ChemMolecule, n_idx: usize) -> bool {
    if mol.atoms[n_idx].z != 7 {
        return false;
    }
    let o_cnt = mol
        .neighbors(n_idx)
        .iter()
        .filter(|&&(nb, _)| mol.atoms[nb].z == 8)
        .count();
    o_cnt >= 2
}

/// Finds all simple 6-membered cycles composed exclusively of aromatic bonds.
/// Each ring is stored in cyclic vertex order so intra-ring ortho/meta/para distance is exact.
fn aromatic_six_rings(mol: &ChemMolecule, arom: &CcAromaticityInfo) -> Vec<[usize; 6]> {
    let n = mol.atoms.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (bi, b) in mol.bonds.iter().enumerate() {
        if arom.is_bond_aromatic(bi) && b.begin_atom < n && b.end_atom < n && b.begin_atom != b.end_atom {
            adj[b.begin_atom].push(b.end_atom);
            adj[b.end_atom].push(b.begin_atom);
        }
    }
    for nbrs in &mut adj {
        nbrs.sort_unstable();
        nbrs.dedup();
    }
    let mut rings = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    for start in 0..n {
        if adj[start].len() < 2 {
            continue;
        }
        for &v1 in &adj[start] {
            if v1 <= start {
                continue;
            }
            for &v2 in &adj[v1] {
                if v2 <= start || v2 == v1 {
                    continue;
                }
                for &v3 in &adj[v2] {
                    if v3 <= start || v3 == v1 || v3 == v2 {
                        continue;
                    }
                    for &v4 in &adj[v3] {
                        if v4 <= start || v4 == v1 || v4 == v2 || v4 == v3 {
                            continue;
                        }
                        for &v5 in &adj[v4] {
                            if v5 <= start || v5 == v1 || v5 == v2 || v5 == v3 || v5 == v4 {
                                continue;
                            }
                            if adj[v5].binary_search(&start).is_ok() {
                                let mut key = [start, v1, v2, v3, v4, v5];
                                key.sort_unstable();
                                if seen.insert(key) {
                                    rings.push([start, v1, v2, v3, v4, v5]);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    rings
}

/// Shortest bond distance (`0..=3`) between `u` and `v` within a shared 6-membered aromatic ring.
fn same_arom_ring_distance(rings: &[[usize; 6]], u: usize, v: usize) -> Option<usize> {
    let mut best: Option<usize> = None;
    for ring in rings {
        if let (Some(pu), Some(pv)) = (
            ring.iter().position(|&x| x == u),
            ring.iter().position(|&x| x == v),
        ) {
            let diff = pu.abs_diff(pv);
            let d = diff.min(6 - diff);
            best = Some(best.map_or(d, |b| b.min(d)));
        }
    }
    best
}

/// Predicts ¹H-NMR chemical shifts (400 MHz) and splitting patterns for every H-bearing atom.
pub fn predict_1h_nmr(mol: &ChemMolecule) -> NmrPrediction {
    let val = CcVal::compute(mol);
    let arom = CcAromaticityInfo::perceive(mol);
    let arom_rings = aromatic_six_rings(mol, &arom);
    let mut peaks = Vec::new();

    // Precompute aromatic substituent increments (ortho, meta, para) relative to benzene (7.27 ppm)
    let mut arom_substituents: Vec<(usize, (f64, f64, f64))> = Vec::new();
    for (i, a) in mol.atoms.iter().enumerate() {
        if arom.is_atom_aromatic(i) && a.z == 6 {
            for &(nb, _) in &mol.neighbors(i) {
                if !arom.is_atom_aromatic(nb) {
                    let inc = match mol.atoms[nb].z {
                        8 => {
                            if mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && has_carbonyl_o(mol, nn)) {
                                (-0.25, 0.03, -0.13) // -OAc
                            } else {
                                (-0.56, -0.12, -0.45) // -OH / -OR
                            }
                        }
                        7 => {
                            if is_nitro_n(mol, nb) {
                                (0.95, 0.26, 0.38) // -NO2
                            } else if mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && has_carbonyl_o(mol, nn)) {
                                (0.12, -0.07, -0.28) // -NHAc
                            } else {
                                (-0.75, -0.25, -0.65) // -NH2 / -NR2
                            }
                        }
                        6 => {
                            if is_carboxyl_carbon(mol, nb) {
                                (0.85, 0.18, 0.28) // -COOH / -COOR
                            } else if has_carbonyl_o(mol, nb) {
                                (0.62, 0.14, 0.21) // -CHO / -COR
                            } else if mol.neighbors(nb).iter().any(|&(nn, bi)| mol.atoms[nn].z == 7 && mol.bonds[bi].order == 3) {
                                (0.36, 0.18, 0.28) // -CN
                            } else {
                                (-0.18, -0.09, -0.18) // -Alkyl
                            }
                        }
                        9 => (-0.29, -0.02, -0.23),
                        17 => (0.03, -0.02, -0.09),
                        35 => (0.18, -0.08, -0.04),
                        53 => (0.39, -0.21, 0.00),
                        16 => (-0.08, -0.16, -0.22),
                        _ => (0.0, 0.0, 0.0),
                    };
                    arom_substituents.push((i, inc));
                }
            }
        }
    }

    for (i, a) in mol.atoms.iter().enumerate() {
        let impl_h = val.implicit_h_counts.get(i).copied().unwrap_or(0) as i32;
        let expl_h = mol
            .neighbors(i)
            .iter()
            .filter(|&&(nb, _)| mol.atoms[nb].z == 1)
            .count() as i32;
        let total_h = impl_h + expl_h;
        if total_h <= 0 || a.z == 1 {
            continue;
        }

        let nbrs = mol.neighbors(i);
        let (shift, env, is_exchangeable) = if a.z == 8 {
            // -OH: carboxylic acid vs phenol vs alcohol
            let attached_c = nbrs.iter().find(|&&(nb, _)| mol.atoms[nb].z == 6).map(|&(nb, _)| nb);
            if let Some(ci) = attached_c {
                if is_carboxyl_carbon(mol, ci) {
                    (11.80, "Carboxylic acid -COOH".to_string(), true)
                } else if arom.is_atom_aromatic(ci) {
                    (5.35, "Phenolic -OH".to_string(), true)
                } else {
                    (3.65, "Alcohol -OH".to_string(), true)
                }
            } else {
                (4.79, "Hydroxyl -OH".to_string(), true)
            }
        } else if a.z == 7 {
            if nbrs.iter().any(|&(nb, _)| mol.atoms[nb].z == 6 && has_carbonyl_o(mol, nb)) {
                (8.05, "Amide -NH-".to_string(), true)
            } else if nbrs.iter().any(|&(nb, _)| mol.atoms[nb].z == 6 && arom.is_atom_aromatic(nb)) {
                (4.00, "Aniline -NH2".to_string(), true)
            } else if nbrs.iter().any(|&(nb, _)| mol.atoms[nb].z == 6) {
                (1.85, "Aliphatic amine -NH".to_string(), true)
            } else {
                (2.20, "Amine -NH".to_string(), true)
            }
        } else if a.z == 16 {
            (1.65, "Thiol -SH".to_string(), true)
        } else if a.z == 6 {
            // Carbon-bound protons
            let max_order = nbrs.iter().map(|&(_, bi)| mol.bonds[bi].order).max().unwrap_or(1);
            if has_carbonyl_o(mol, i) {
                let mut s = 9.75;
                if nbrs.iter().any(|&(nb, _)| arom.is_atom_aromatic(nb)) {
                    s = 10.02; // Benzaldehyde
                }
                (s, "Aldehyde -CHO".to_string(), false)
            } else if arom.is_atom_aromatic(i) {
                let mut s = 7.27;
                // Heteroaromatic ring boost (pyridine-like imine N only, restricted to the same 6-ring)
                for (j, aj) in mol.atoms.iter().enumerate() {
                    if arom.is_atom_aromatic(j) && aj.z == 7 {
                        let j_nbrs = mol.neighbors(j);
                        let j_heavy_deg = j_nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].z > 0 && !matches!(mol.atoms[nb].z, 1 | 225 | 226)).count();
                        let j_h = val.implicit_h(j) as usize + j_nbrs.iter().filter(|&&(nb, _)| matches!(mol.atoms[nb].z, 1 | 225 | 226)).count();
                        if j_heavy_deg == 2 && j_h == 0 {
                            match same_arom_ring_distance(&arom_rings, i, j) {
                                Some(1) => s += 1.32,
                                Some(2) => s += 0.02,
                                Some(3) => s += 0.42,
                                _ => {}
                            }
                        }
                    }
                }
                for &(sub_c, (do_, dm, dp)) in &arom_substituents {
                    if let Some(d) = same_arom_ring_distance(&arom_rings, i, sub_c) {
                        match d {
                            1 => s += do_,
                            2 => s += dm,
                            3 => s += dp,
                            _ => {}
                        }
                    }
                }
                (s.clamp(5.8, 9.4), "Aromatic CH".to_string(), false)
            } else if max_order == 3 {
                (2.55, "Terminal alkyne ≡CH".to_string(), false)
            } else if max_order == 2 {
                // Alkene proton (Pascual–Meier–Simon baseline 5.25 ppm)
                let mut s: f64 = 5.25;
                for &(nb, bi) in &nbrs {
                    if mol.bonds[bi].order == 1 {
                        s += match mol.atoms[nb].z {
                            8 => 1.22,
                            7 => 0.80,
                            17 => 1.08,
                            35 => 1.07,
                            6 if arom.is_atom_aromatic(nb) => 1.38,
                            6 if has_carbonyl_o(mol, nb) => 1.00,
                            6 => 0.45,
                            _ => 0.0,
                        };
                    }
                }
                (s.clamp(4.4, 8.2), "Alkene =CH".to_string(), false)
            } else {
                // sp3 CH4 / CH3 / CH2 / CH (Shoolery's additive increments!)
                let mut ewg_shoolery: Vec<f64> = Vec::new();
                let mut alkyl_shoolery: f64 = 0.0;
                let mut single_inc: f64 = 0.0;
                for &(nb, _) in &nbrs {
                    let z = mol.atoms[nb].z;
                    if z == 1 {
                        continue;
                    }
                    match z {
                        8 => {
                            let d = if mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && has_carbonyl_o(mol, nn)) {
                                2.95 // R-COO-CH2- (~4.15)
                            } else if mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && arom.is_atom_aromatic(nn)) {
                                2.88 // Ar-O-CH3 (~3.76)
                            } else {
                                2.38 // HO-CH2- / R-O-CH2- (~3.63)
                            };
                            single_inc += d;
                            ewg_shoolery.push(d);
                        }
                        7 => {
                            let d = if is_nitro_n(mol, nb) {
                                3.40
                            } else if mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && has_carbonyl_o(mol, nn)) {
                                2.05
                            } else {
                                1.50
                            };
                            single_inc += d;
                            ewg_shoolery.push(d);
                        }
                        9 => {
                            single_inc += 3.45;
                            ewg_shoolery.push(3.45);
                        }
                        17 => {
                            single_inc += 2.53;
                            ewg_shoolery.push(2.53);
                        }
                        35 => {
                            single_inc += 2.33;
                            ewg_shoolery.push(2.33);
                        }
                        53 => {
                            single_inc += 2.15;
                            ewg_shoolery.push(2.15);
                        }
                        16 => {
                            single_inc += 1.45;
                            ewg_shoolery.push(1.45);
                        }
                        6 => {
                            if is_carboxyl_carbon(mol, nb) {
                                single_inc += 1.22; // CH3-COOH (~2.10)
                                ewg_shoolery.push(1.55);
                            } else if has_carbonyl_o(mol, nb) {
                                single_inc += 1.24; // CH3-C=O (~2.12)
                                ewg_shoolery.push(1.70);
                            } else if arom.is_atom_aromatic(nb) {
                                single_inc += 1.44; // Ph-CH3 (~2.32)
                                ewg_shoolery.push(1.85);
                            } else if mol.neighbors(nb).iter().any(|&(nn, bi)| mol.atoms[nn].z == 7 && mol.bonds[bi].order == 3) {
                                single_inc += 1.12; // CH3-CN (~2.00)
                                ewg_shoolery.push(1.70);
                            } else if mol.neighbors(nb).iter().any(|&(_, bi)| mol.bonds[bi].order == 2) {
                                single_inc += 0.82; // Allylic (~1.70)
                                ewg_shoolery.push(1.32);
                            } else if mol.neighbors(nb).iter().any(|&(_, bi)| mol.bonds[bi].order == 3) {
                                single_inc += 0.95; // Propargylic
                                ewg_shoolery.push(1.44);
                            } else {
                                // Beta-inductive effect from heteroatoms on neighbor carbon
                                let beta_het = mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && matches!(mol.atoms[nn].z, 7 | 8 | 9 | 17 | 35));
                                single_inc += if beta_het { 0.30 } else { 0.05 };
                                alkyl_shoolery += if beta_het { 0.72 } else { 0.47 };
                            }
                        }
                        _ => {}
                    }
                }
                let s: f64 = if total_h <= 2 && ewg_shoolery.len() >= 2 {
                    // True Shoolery equation (0.23 base + alkyl + EWG sigmas, with mild 3rd-geminal attenuation)
                    ewg_shoolery.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
                    let ewg_sum: f64 = ewg_shoolery
                        .iter()
                        .enumerate()
                        .map(|(idx, &d)| if idx < 2 { d } else { d * 0.78 })
                        .sum();
                    0.23 + alkyl_shoolery + ewg_sum
                } else {
                    let base: f64 = match total_h {
                        4 => 0.23,
                        3 => 0.88,
                        2 => 1.25,
                        _ => 1.55,
                    };
                    base + single_inc
                };
                let kind = match total_h {
                    4 => "Methane CH4",
                    3 => "Aliphatic -CH3",
                    2 => "Aliphatic -CH2-",
                    _ => "Aliphatic >CH-",
                };
                (s.clamp(0.15, 7.8), kind.to_string(), false)
            }
        } else {
            (2.0, "Heteroatom H".to_string(), true)
        };

        // Determine vicinal 3J splitting from neighboring carbon-bound protons
        let (mult, js) = if is_exchangeable {
            ("s".to_string(), Vec::new())
        } else {
            let mut vicinal_groups: Vec<i32> = Vec::new();
            for &(nb, _) in &nbrs {
                if mol.atoms[nb].z == 6 {
                    let nb_h = val.implicit_h_counts.get(nb).copied().unwrap_or(0) as i32
                        + mol
                            .neighbors(nb)
                            .iter()
                            .filter(|&&(nn, _)| mol.atoms[nn].z == 1)
                            .count() as i32;
                    if nb_h > 0 {
                        vicinal_groups.push(nb_h);
                    }
                }
            }
            n_plus_one_multiplicity(vicinal_groups.iter().sum(), arom.is_atom_aromatic(i))
        };

        peaks.push(NmrPeak {
            atom_idx: i,
            shift_ppm: (shift * 100.0).round() / 100.0,
            protons: total_h,
            multiplicity: mult,
            j_hz: js,
            environment: env,
        });
    }

    // Detect chemically equivalent vicinal pairs via WL topological + shift color refinement
    // so truly symmetric pairs (ethane, benzene, ClCH2-CH2Cl, HOOC-CH2-CH2-COOH) collapse to
    // singlets while non-equivalent interior CH2s (pentane/heptane/octane) still split properly.
    let n_atoms = mol.atoms.len();
    let shift_by_atom: BTreeMap<usize, (i32, String)> = peaks
        .iter()
        .map(|p| (p.atom_idx, ((p.shift_ppm * 100.0).round() as i32, p.environment.clone())))
        .collect();
    let heavy_nbrs: Vec<Vec<(usize, i32)>> = (0..n_atoms)
        .map(|u| {
            mol.neighbors(u)
                .into_iter()
                .filter(|&(nb, _)| mol.atoms[nb].z > 0 && !matches!(mol.atoms[nb].z, 1 | 225 | 226))
                .map(|(nb, bi)| {
                    let ord = if arom.is_bond_aromatic(bi) {
                        6
                    } else {
                        mol.bonds[bi].order
                    };
                    (nb, ord)
                })
                .collect()
        })
        .collect();
    let total_h_all: Vec<i32> = (0..n_atoms)
        .map(|u| {
            val.implicit_h_counts.get(u).copied().unwrap_or(0) as i32
                + mol
                    .neighbors(u)
                    .iter()
                    .filter(|&&(nb, _)| mol.atoms[nb].z == 1)
                    .count() as i32
        })
        .collect();
    let mut colors: Vec<usize> = {
        let mut init_map: BTreeMap<(i32, i32, usize, i32, Option<(i32, String)>), usize> = BTreeMap::new();
        let mut c = Vec::with_capacity(n_atoms);
        for u in 0..n_atoms {
            let key = (
                mol.atoms[u].z,
                mol.atoms[u].charge,
                heavy_nbrs[u].len(),
                total_h_all[u],
                shift_by_atom.get(&u).cloned(),
            );
            let next_id = init_map.len();
            let id = *init_map.entry(key).or_insert(next_id);
            c.push(id);
        }
        c
    };
    let rounds = n_atoms.clamp(2, 8);
    for _ in 0..rounds {
        let mut next_map: BTreeMap<(usize, Vec<(i32, usize)>), usize> = BTreeMap::new();
        let mut next_colors = Vec::with_capacity(n_atoms);
        for u in 0..n_atoms {
            let mut nsig: Vec<(i32, usize)> = heavy_nbrs[u]
                .iter()
                .map(|&(v, ord)| (ord, colors[v]))
                .collect();
            nsig.sort_unstable();
            let next_id = next_map.len();
            let id = *next_map.entry((colors[u], nsig)).or_insert(next_id);
            next_colors.push(id);
        }
        if next_colors == colors {
            break;
        }
        colors = next_colors;
    }

    for p in &mut peaks {
        if p.multiplicity == "s" {
            continue;
        }
        let my_color = colors[p.atom_idx];
        let mut non_equiv_vic: Vec<i32> = Vec::new();
        for &(nb, _) in &mol.neighbors(p.atom_idx) {
            if mol.atoms[nb].z == 6 {
                if colors[nb] == my_color {
                    continue;
                }
                let nb_h = total_h_all[nb];
                if nb_h > 0 {
                    non_equiv_vic.push(nb_h);
                }
            }
        }
        let (m, js) = n_plus_one_multiplicity(non_equiv_vic.iter().sum(), arom.is_atom_aromatic(p.atom_idx));
        p.multiplicity = m;
        p.j_hz = js;
    }

    peaks.sort_by(|a, b| b.shift_ppm.partial_cmp(&a.shift_ppm).unwrap_or(std::cmp::Ordering::Equal));

    // Group equivalent peaks within 0.03 ppm ONLY when multiplicity & environment match (never merge e.g. CH2 q + OH s)
    let mut grouped: BTreeMap<(i32, String, String), (f64, i32, String, Vec<f64>)> = BTreeMap::new();
    for p in &peaks {
        let bucket = (p.shift_ppm * 30.0).round() as i32;
        grouped
            .entry((bucket, p.multiplicity.clone(), p.environment.clone()))
            .and_modify(|e| e.1 += p.protons)
            .or_insert_with(|| (p.shift_ppm, p.protons, p.multiplicity.clone(), p.j_hz.clone()));
    }
    let parts: Vec<String> = grouped
        .values()
        .rev()
        .map(|(s, h, m, js)| {
            if js.is_empty() {
                format!("{s:.2} ({m}, {h}H)")
            } else {
                let jstr: Vec<String> = js.iter().map(|j| format!("{j:.1}")).collect();
                format!("{s:.2} ({m}, J = {} Hz, {h}H)", jstr.join(", "))
            }
        })
        .collect();
    let report_text = if parts.is_empty() {
        "1H NMR (400 MHz): no protons".to_string()
    } else {
        format!("1H NMR (400 MHz): δ {}.", parts.join(", "))
    };

    NmrPrediction {
        nucleus: "1H",
        freq_mhz: 400.0,
        peaks,
        report_text,
    }
}

/// Predicts ¹³C-NMR chemical shifts (100 MHz) for every carbon atom in `mol`.
pub fn predict_13c_nmr(mol: &ChemMolecule) -> NmrPrediction {
    let val = CcVal::compute(mol);
    let arom = CcAromaticityInfo::perceive(mol);
    let arom_rings = aromatic_six_rings(mol, &arom);
    let mut peaks = Vec::new();

    // Aromatic carbon substituent increments (ipso, ortho, meta, para) from benzene (128.5 ppm)
    let mut arom_subs: Vec<(usize, (f64, f64, f64, f64))> = Vec::new();
    for (i, a) in mol.atoms.iter().enumerate() {
        if arom.is_atom_aromatic(i) && a.z == 6 {
            for &(nb, _) in &mol.neighbors(i) {
                if !arom.is_atom_aromatic(nb) {
                    let inc = match mol.atoms[nb].z {
                        8 => {
                            if mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && has_carbonyl_o(mol, nn)) {
                                (22.4, -7.1, 1.1, -3.2) // -OAc
                            } else {
                                (26.9, -12.7, 1.4, -7.3) // -OH / -OR
                            }
                        }
                        7 => {
                            if is_nitro_n(mol, nb) {
                                (19.9, -4.9, 0.9, 6.1) // -NO2
                            } else {
                                (18.2, -13.4, 0.8, -10.0) // -NH2
                            }
                        }
                        6 => {
                            if is_carboxyl_carbon(mol, nb) {
                                (2.1, 1.5, 0.0, 5.1) // -COOH / -COOR
                            } else if has_carbonyl_o(mol, nb) {
                                (8.6, 1.3, 0.6, 5.5) // -CHO / -COR
                            } else if mol.neighbors(nb).iter().any(|&(nn, bi)| mol.atoms[nn].z == 7 && mol.bonds[bi].order == 3) {
                                (-15.4, 3.6, 0.6, 3.9) // -CN
                            } else {
                                (9.3, 0.8, 0.0, -2.9) // -Alkyl
                            }
                        }
                        9 => (34.8, -12.9, 1.4, -4.5),
                        17 => (6.2, 0.4, 1.3, -1.9),
                        35 => (-5.5, 3.4, 1.7, -1.6),
                        53 => (-34.1, 8.7, 1.4, -1.4),
                        16 => (10.2, -1.5, 0.4, -3.6),
                        _ => (0.0, 0.0, 0.0, 0.0),
                    };
                    arom_subs.push((i, inc));
                }
            }
        }
    }

    for (i, a) in mol.atoms.iter().enumerate() {
        if a.z != 6 {
            continue;
        }
        let nbrs = mol.neighbors(i);
        let max_order = nbrs.iter().map(|&(_, bi)| mol.bonds[bi].order).max().unwrap_or(1);
        let impl_h = val.implicit_h_counts.get(i).copied().unwrap_or(0) as i32;
        let expl_h = nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].z == 1).count() as i32;
        let total_c_h = impl_h + expl_h;

        let (shift, env) = if has_carbonyl_o(mol, i) {
            if is_carboxyl_carbon(mol, i) {
                let is_ester = nbrs.iter().any(|&(nb, bi)| {
                    mol.atoms[nb].z == 8
                        && mol.bonds[bi].order == 1
                        && mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && mol.atoms[nn].z == 6)
                });
                if is_ester {
                    (170.5, "Ester C=O".to_string())
                } else {
                    (176.2, "Carboxylic acid C=O".to_string())
                }
            } else if is_amide_carbon(mol, i) {
                (170.8, "Amide C=O".to_string())
            } else if total_c_h >= 1 {
                let s = if nbrs.iter().any(|&(nb, _)| arom.is_atom_aromatic(nb)) { 192.3 } else { 200.5 };
                (s, "Aldehyde C=O".to_string())
            } else {
                let s = if nbrs.iter().any(|&(nb, _)| arom.is_atom_aromatic(nb)) { 198.1 } else { 207.2 };
                (s, "Ketone C=O".to_string())
            }
        } else if nbrs.iter().any(|&(nb, bi)| mol.atoms[nb].z == 7 && mol.bonds[bi].order == 3) {
            (118.2, "Nitrile C≡N".to_string())
        } else if arom.is_atom_aromatic(i) {
            let mut s = 128.5;
            for (j, aj) in mol.atoms.iter().enumerate() {
                if arom.is_atom_aromatic(j) && aj.z == 7 {
                    let j_nbrs = mol.neighbors(j);
                    let j_heavy_deg = j_nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].z > 1).count();
                    let j_h = val.implicit_h(j) as usize + j_nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].z == 1).count();
                    if j_heavy_deg == 2 && j_h == 0 {
                        match same_arom_ring_distance(&arom_rings, i, j) {
                            Some(1) => s += 21.4,
                            Some(2) => s -= 4.7,
                            Some(3) => s += 7.4,
                            _ => {}
                        }
                    }
                }
            }
            for &(sub_c, (di, do_, dm, dp)) in &arom_subs {
                match same_arom_ring_distance(&arom_rings, i, sub_c) {
                    Some(0) => s += di,
                    Some(1) => s += do_,
                    Some(2) => s += dm,
                    Some(3) => s += dp,
                    _ => {}
                }
            }
            (s.clamp(95.0, 172.0), "Aromatic C".to_string())
        } else if max_order == 3 {
            let s = if total_c_h >= 1 { 68.5 } else { 81.2 };
            (s, "Alkyne C≡".to_string())
        } else if max_order == 2 {
            let mut s: f64 = 123.3;
            for &(nb, _) in &nbrs {
                if bond_order_between(mol, i, nb) == 1 {
                    s += match mol.atoms[nb].z {
                        8 => 28.0,
                        7 => 18.0,
                        17 => 3.0,
                        6 => 10.6,
                        _ => 0.0,
                    };
                }
            }
            (s.clamp(98.0, 162.0), "Alkene C=".to_string())
        } else {
            // Grant–Paul sp3 carbon increments (base -2.3 ppm)
            let mut s: f64 = -2.3;
            let mut alpha_c = 0usize;
            for &(nb, _) in &nbrs {
                match mol.atoms[nb].z {
                    1 => {}
                    6 => {
                        alpha_c += 1;
                        if has_carbonyl_o(mol, nb) {
                            s += 22.5;
                        } else if arom.is_atom_aromatic(nb) {
                            s += 23.0;
                        } else {
                            s += 9.1;
                            // Beta atoms only for aliphatic alpha-carbons (carbonyl/aromatic already include beta deshielding)
                            for &(bb, _) in &mol.neighbors(nb) {
                                if bb != i {
                                    match mol.atoms[bb].z {
                                        6 => s += 9.4,
                                        8 => s += 10.0,
                                        7 => s += 11.0,
                                        17 => s += 10.5,
                                        _ => {}
                                    }
                                }
                            }
                        }
                    }
                    8 => {
                        let is_ester_o = mol.neighbors(nb).iter().any(|&(nn, _)| nn != i && has_carbonyl_o(mol, nn));
                        s += if is_ester_o { 51.0 } else { 49.0 };
                    }
                    7 => s += 29.0,
                    9 => s += 68.0,
                    17 => s += 31.0,
                    35 => s += 20.0,
                    53 => s -= 6.0,
                    16 => s += 11.0,
                    _ => {}
                }
            }
            if alpha_c >= 3 {
                s -= 2.5; // steric branching correction
            }
            (s.clamp(-3.0, 105.0), "Aliphatic C".to_string())
        };

        peaks.push(NmrPeak {
            atom_idx: i,
            shift_ppm: (shift * 10.0).round() / 10.0,
            protons: 1,
            multiplicity: "s".to_string(),
            j_hz: Vec::new(),
            environment: env,
        });
    }

    peaks.sort_by(|a, b| b.shift_ppm.partial_cmp(&a.shift_ppm).unwrap_or(std::cmp::Ordering::Equal));

    let mut uniq_shifts: Vec<f64> = Vec::new();
    for p in &peaks {
        if uniq_shifts.last().map(|&l| (l - p.shift_ppm).abs() > 0.15).unwrap_or(true) {
            uniq_shifts.push(p.shift_ppm);
        }
    }
    let parts: Vec<String> = uniq_shifts.iter().map(|s| format!("{s:.1}")).collect();
    let report_text = if parts.is_empty() {
        "13C NMR (100 MHz): no carbons".to_string()
    } else {
        format!("13C NMR (100 MHz): δ {}.", parts.join(", "))
    };

    NmrPrediction {
        nucleus: "13C",
        freq_mhz: 100.0,
        peaks,
        report_text,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondDisplay, ChemAtom, ChemBond};

    fn make_ethanol() -> ChemMolecule {
        let mut m = ChemMolecule::default();
        m.atoms.push(ChemAtom::new(1, 6)); // CH3
        m.atoms.push(ChemAtom::new(2, 6)); // CH2
        m.atoms.push(ChemAtom::new(3, 8)); // OH
        m.bonds.push(ChemBond { id: 10, begin_atom: 0, end_atom: 1, order: 1, display: BondDisplay::Solid, visible: true, ignore_warnings: false });
        m.bonds.push(ChemBond { id: 11, begin_atom: 1, end_atom: 2, order: 1, display: BondDisplay::Solid, visible: true, ignore_warnings: false });
        m
    }

    fn make_benzene() -> ChemMolecule {
        let mut m = ChemMolecule::default();
        for i in 0..6 {
            m.atoms.push(ChemAtom::new((i + 1) as u32, 6));
        }
        for i in 0..6 {
            m.bonds.push(ChemBond {
                id: (10 + i) as u32,
                begin_atom: i,
                end_atom: (i + 1) % 6,
                order: if i % 2 == 0 { 2 } else { 1 },
                display: BondDisplay::Solid,
                visible: true,
                ignore_warnings: false,
            });
        }
        m
    }

    #[test]
    fn test_nmr_ethanol_and_benzene_realistic_shifts() {
        let eth = make_ethanol();
        let h = predict_1h_nmr(&eth);
        let ch3 = h.peaks.iter().find(|p| p.atom_idx == 0).unwrap();
        let ch2 = h.peaks.iter().find(|p| p.atom_idx == 1).unwrap();
        assert!((ch3.shift_ppm - 1.18).abs() < 0.25 && ch3.multiplicity == "t");
        assert!((ch2.shift_ppm - 3.68).abs() < 0.30 && ch2.multiplicity == "q");

        let c = predict_13c_nmr(&eth);
        let c_ch2 = c.peaks.iter().find(|p| p.atom_idx == 1).unwrap();
        let c_ch3 = c.peaks.iter().find(|p| p.atom_idx == 0).unwrap();
        assert!(c_ch2.shift_ppm > 50.0 && c_ch2.shift_ppm < 66.0);
        assert!(c_ch3.shift_ppm > 12.0 && c_ch3.shift_ppm < 24.0);

        let benz = make_benzene();
        let hb = predict_1h_nmr(&benz);
        assert!((hb.peaks[0].shift_ppm - 7.27).abs() < 0.05);
        let cb = predict_13c_nmr(&benz);
        assert!((cb.peaks[0].shift_ppm - 128.5).abs() < 0.2);
        assert!(!hb.simulate_spectrum(0.0, 12.0, 128).is_empty());
    }

    #[test]
    fn test_n_plus_one_septet_for_propane_ch2() {
        let mut m = ChemMolecule::default();
        for i in 0..3 {
            m.atoms.push(ChemAtom::new((i + 1) as u32, 6));
        }
        for i in 0..2 {
            m.bonds.push(ChemBond { id: (10 + i) as u32, begin_atom: i, end_atom: i + 1, order: 1, display: BondDisplay::Solid, visible: true, ignore_warnings: false });
        }
        let h = predict_1h_nmr(&m);
        let ch2 = h.peaks.iter().find(|p| p.atom_idx == 1).unwrap();
        assert_eq!(ch2.multiplicity, "sept", "CH2 flanked by 6 H must be a septet");
        assert_eq!(h.peaks.iter().find(|p| p.atom_idx == 0).unwrap().multiplicity, "t");
        let spec = h.simulate_spectrum(0.0, 3.0, 2000);
        assert!(spec.iter().all(|p| p.1.is_finite() && p.1 <= 1.0 + 1e-12));
    }

    #[test]
    fn test_nmr_amide_nh_independent_of_bond_order() {
        // N-methylacetamide: CH3(0) - NH(1) - C(=O)(2) - CH3(3), O(4)
        // Methyl bond is added BEFORE carbonyl bond so naive first-neighbor lookup failed.
        let mut m = ChemMolecule::new();
        m.add_atom(ChemAtom::new(1, 6)); // 0: N-Me
        m.add_atom(ChemAtom::new(2, 7)); // 1: NH
        m.add_atom(ChemAtom::new(3, 6)); // 2: C=O
        m.add_atom(ChemAtom::new(4, 6)); // 3: acyl Me
        m.add_atom(ChemAtom::new(5, 8)); // 4: =O
        m.add_bond(10, 1, 0, 1, BondDisplay::Solid); // alkyl C first
        m.add_bond(11, 1, 2, 1, BondDisplay::Solid); // carbonyl C second
        m.add_bond(12, 2, 3, 1, BondDisplay::Solid);
        m.add_bond(13, 2, 4, 2, BondDisplay::Solid);

        let h = predict_1h_nmr(&m);
        let nh = h.peaks.iter().find(|p| p.atom_idx == 1).unwrap();
        assert!((nh.shift_ppm - 8.05).abs() < 0.05, "expected amide NH ~8.05, got {}", nh.shift_ppm);
        assert!(nh.environment.contains("Amide"));
    }

    #[test]
    fn test_nmr_same_ring_isolation_for_2_phenylpyridine() {
        // Ring A: pyridine (0=N, 1..=5=C); Ring B: phenyl (6..=11=C), linked 1-6.
        let mut m = ChemMolecule::new();
        m.add_atom(ChemAtom::new(1, 7)); // 0: pyridine N
        for i in 1..6 {
            m.add_atom(ChemAtom::new((i + 1) as u32, 6));
        }
        for i in 0..6 {
            m.add_bond((10 + i) as u32, i, (i + 1) % 6, if i % 2 == 0 { 2 } else { 1 }, BondDisplay::Solid);
        }
        for i in 0..6 {
            m.add_atom(ChemAtom::new((7 + i) as u32, 6));
        }
        for i in 0..6 {
            m.add_bond((20 + i) as u32, 6 + i, 6 + (i + 1) % 6, if i % 2 == 0 { 2 } else { 1 }, BondDisplay::Solid);
        }
        m.add_bond(30, 1, 6, 1, BondDisplay::Solid);

        let h = predict_1h_nmr(&m);
        // Ortho CH on phenyl ring (atom 7) must NOT receive pyridine-N shift boost!
        let ph_ortho = h.peaks.iter().find(|p| p.atom_idx == 7).unwrap();
        assert!(
            (ph_ortho.shift_ppm - 7.27).abs() < 0.05,
            "phenyl CH must stay near 7.27, got {}",
            ph_ortho.shift_ppm
        );
        // Pyridine alpha-CH (atom 5, adjacent to N) MUST still get the +1.32 boost (~8.59).
        let py_alpha = h.peaks.iter().find(|p| p.atom_idx == 5).unwrap();
        assert!(py_alpha.shift_ppm > 8.4, "pyridine alpha CH expected >8.4, got {}", py_alpha.shift_ppm);

        let c = predict_13c_nmr(&m);
        let ph_c = c.peaks.iter().find(|p| p.atom_idx == 7).unwrap();
        assert!((ph_c.shift_ppm - 128.5).abs() < 0.2, "phenyl C must stay near 128.5, got {}", ph_c.shift_ppm);
    }

    #[test]
    fn test_nmr_shoolery_ch2cl2_chcl3_and_pentane_splitting() {
        // CH2Cl2 -> ~5.29 ppm (exp 5.30)
        let mut dcm = ChemMolecule::new();
        dcm.add_atom(ChemAtom::new(1, 6));
        dcm.add_atom(ChemAtom::new(2, 17));
        dcm.add_atom(ChemAtom::new(3, 17));
        dcm.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        dcm.add_bond(11, 0, 2, 1, BondDisplay::Solid);
        let h_dcm = predict_1h_nmr(&dcm);
        assert!(
            (h_dcm.peaks[0].shift_ppm - 5.30).abs() < 0.15,
            "CH2Cl2 expected ~5.30, got {}",
            h_dcm.peaks[0].shift_ppm
        );

        // CHCl3 -> ~7.26 ppm (exp 7.26)
        let mut chcl3 = dcm.clone();
        chcl3.add_atom(ChemAtom::new(4, 17));
        chcl3.add_bond(12, 0, 3, 1, BondDisplay::Solid);
        let h_chcl3 = predict_1h_nmr(&chcl3);
        assert!(
            (h_chcl3.peaks[0].shift_ppm - 7.26).abs() < 0.15,
            "CHCl3 expected ~7.26, got {}",
            h_chcl3.peaks[0].shift_ppm
        );

        // Pentane: C1 (CH2) splits with C0+C2 -> sextet; C2 (CH2) splits with C1+C3 -> quintet
        let mut pent = ChemMolecule::new();
        for i in 0..5 {
            pent.add_atom(ChemAtom::new((i + 1) as u32, 6));
        }
        for i in 0..4 {
            pent.add_bond((10 + i) as u32, i, i + 1, 1, BondDisplay::Solid);
        }
        let h_pent = predict_1h_nmr(&pent);
        let c1 = h_pent.peaks.iter().find(|p| p.atom_idx == 1).unwrap();
        let c2 = h_pent.peaks.iter().find(|p| p.atom_idx == 2).unwrap();
        assert_eq!(c1.multiplicity, "sext");
        assert_eq!(c2.multiplicity, "quint");

        // 1,2-Dichloroethane: symmetric Cl-CH2-CH2-Cl must remain a singlet
        let mut dce = ChemMolecule::new();
        dce.add_atom(ChemAtom::new(1, 17));
        dce.add_atom(ChemAtom::new(2, 6));
        dce.add_atom(ChemAtom::new(3, 6));
        dce.add_atom(ChemAtom::new(4, 17));
        dce.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        dce.add_bond(11, 1, 2, 1, BondDisplay::Solid);
        dce.add_bond(12, 2, 3, 1, BondDisplay::Solid);
        let h_dce = predict_1h_nmr(&dce);
        assert!(h_dce.peaks.iter().all(|p| p.multiplicity == "s"));
    }

    #[test]
    fn test_nmr_kekulized_naphthalene_and_phenanthrene_symmetry() {
        let build = |n_c: usize, bonds: &[(usize, usize, i32)]| {
            let mut m = ChemMolecule::new();
            for i in 0..n_c {
                m.add_atom(ChemAtom::new((i + 1) as u32, 6));
            }
            for (bi, &(a, b, o)) in bonds.iter().enumerate() {
                m.add_bond((bi + 1) as u32, a, b, o, BondDisplay::Solid);
            }
            m
        };

        // Naphthalene (asymmetric Kekule form: central bond 4-5 single, ring 1 & ring 2 differently Kekulized)
        let naph_kek = build(
            10,
            &[
                (0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 0, 2),
                (5, 6, 1), (6, 7, 2), (7, 8, 1), (8, 9, 2), (9, 4, 1),
            ],
        );
        // Same naphthalene with explicit aromatic bond order 6
        let naph_arom = build(
            10,
            &[
                (0, 1, 6), (1, 2, 6), (2, 3, 6), (3, 4, 6), (4, 5, 6), (5, 0, 6),
                (5, 6, 6), (6, 7, 6), (7, 8, 6), (8, 9, 6), (9, 4, 6),
            ],
        );
        let h_kek = predict_1h_nmr(&naph_kek);
        let h_arom = predict_1h_nmr(&naph_arom);
        assert_eq!(h_kek.peaks.len(), 8);
        assert_eq!(h_kek.report_text, h_arom.report_text);
        // All four beta-CH carbons (1, 2, 7, 8) collapse pairwise with their equivalent beta neighbor
        // and split only with their adjacent alpha-CH -> doublet "d".
        for &beta in &[1usize, 2, 7, 8] {
            let p = h_kek.peaks.iter().find(|p| p.atom_idx == beta).unwrap();
            assert_eq!(p.multiplicity, "d", "naphthalene beta-CH {beta} expected d, got {}", p.multiplicity);
        }

        // Phenanthrene with opposite Kekule forms on the two outer rings:
        // central C9=C10 protons (atoms 6 and 7) are chemically equivalent and must collapse to "s".
        let phen_asym = build(
            14,
            &[
                (0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 0, 2),
                (5, 6, 1), (6, 7, 2), (7, 8, 1), (8, 9, 2), (9, 4, 1),
                (8, 10, 1), (10, 11, 2), (11, 12, 1), (12, 13, 2), (13, 9, 1),
            ],
        );
        let h_phen = predict_1h_nmr(&phen_asym);
        for &c9_10 in &[6usize, 7] {
            let p = h_phen.peaks.iter().find(|p| p.atom_idx == c9_10).unwrap();
            assert_eq!(p.multiplicity, "s", "phenanthrene C9/C10 atom {c9_10} must collapse to s, got {}", p.multiplicity);
        }
    }
}
