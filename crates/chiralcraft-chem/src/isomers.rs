//! Physiological pH Microspecies & Isoelectric Point (pI), Tautomer Enumerator,
//! Stereoisomer Enumerator, Resonance Structure Generator, and Curved-Arrow Electron Pusher.

use std::collections::BTreeSet;

use crate::{
    perceive_stereochemistry, BondDisplay, CcAromaticityInfo, CcVal, ChemMolecule,
};

fn build_adj(mol: &ChemMolecule) -> Vec<Vec<(usize, usize, i32)>> {
    let n = mol.atoms.len();
    let mut adj = vec![Vec::new(); n];
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.begin_atom < n && b.end_atom < n {
            adj[b.begin_atom].push((b.end_atom, bi, b.order));
            adj[b.end_atom].push((b.begin_atom, bi, b.order));
        }
    }
    adj
}

// ============================================================================
// 1. Physiological pH Microspecies & Isoelectric Point (pI)
// ============================================================================

#[derive(Debug, Clone, PartialEq)]
pub struct IonizableSite {
    pub atom_idx: usize,
    pub label: &'static str,
    pub pka: f64,
    pub is_acid: bool, // true: 0 -> -1 above pKa; false (base): +1 -> 0 above pKa
}

#[derive(Debug, Clone, PartialEq)]
pub struct MicrospeciesResult {
    pub ph: f64,
    pub net_charge: f64,
    pub formal_charge_sum: i32,
    pub isoelectric_point: Option<f64>,
    pub sites: Vec<IonizableSite>,
    pub molecule: ChemMolecule,
}

/// Identifies common organic acid/base ionizable sites with empirical macro-pKa values.
pub fn detect_ionizable_sites(mol: &ChemMolecule) -> Vec<IonizableSite> {
    let n = mol.atoms.len();
    let adj = build_adj(mol);
    let val = CcVal::compute(mol);
    let arom = CcAromaticityInfo::perceive(mol);
    let mut sites = Vec::new();

    let mut seen_guanidine_c = BTreeSet::new();
    for i in 0..n {
        let a = &mol.atoms[i];
        let z = a.z;
        let heavy_nbrs: Vec<(usize, i32)> = adj[i]
            .iter()
            .filter(|&&(nb, _, _)| mol.atoms[nb].z > 0 && !matches!(mol.atoms[nb].z, 1 | 225 | 226))
            .map(|&(nb, _, o)| (nb, o))
            .collect();
        let imp_h = val.implicit_h_counts.get(i).copied().unwrap_or(0) as usize;
        let exp_h = adj[i].iter().filter(|&&(nb, _, _)| matches!(mol.atoms[nb].z, 1 | 225 | 226)).count();
        let total_h = imp_h + exp_h;

        if z == 8 && heavy_nbrs.len() == 1 && heavy_nbrs[0].1 == 1 {
            let (nb, _) = heavy_nbrs[0];
            if mol.atoms[nb].z == 6 {
                let has_co = adj[nb].iter().any(|&(k, _, o)| k != i && mol.atoms[k].z == 8 && o == 2);
                if has_co {
                    sites.push(IonizableSite { atom_idx: i, label: "Carboxylic Acid", pka: 4.2, is_acid: true });
                } else if arom.is_atom_aromatic(nb) {
                    sites.push(IonizableSite { atom_idx: i, label: "Phenol", pka: 9.9, is_acid: true });
                }
            } else if matches!(mol.atoms[nb].z, 15 | 16) {
                sites.push(IonizableSite { atom_idx: i, label: "Sulfonic / Phosphoric Acid", pka: 1.9, is_acid: true });
            }
        } else if z == 16 && heavy_nbrs.len() == 1 && total_h >= 1 {
            sites.push(IonizableSite { atom_idx: i, label: "Thiol", pka: 8.5, is_acid: true });
        } else if z == 7 {
            let is_amide = heavy_nbrs.iter().any(|&(nb, _)| {
                mol.atoms[nb].z == 6 && adj[nb].iter().any(|&(k, _, o)| mol.atoms[k].z == 8 && o == 2)
            });
            let is_nitro = heavy_nbrs.iter().filter(|&&(nb, _)| mol.atoms[nb].z == 8).count() >= 2;
            let is_nitrile = heavy_nbrs.iter().any(|&(_, o)| o == 3);
            let is_azide = heavy_nbrs.iter().any(|&(nb, o)| {
                mol.atoms[nb].z == 7
                    && (o == 2
                        || adj[nb]
                            .iter()
                            .any(|&(k, _, ko)| k != i && mol.atoms[k].z == 7 && ko == 3))
            });
            if is_amide || is_nitro || is_nitrile || is_azide {
                continue;
            }
            let is_sulfonamide = heavy_nbrs.iter().any(|&(nb, _)| {
                mol.atoms[nb].z == 16 && adj[nb].iter().any(|&(k, _, o)| mol.atoms[k].z == 8 && o == 2)
            });
            if is_sulfonamide {
                if total_h >= 1 || a.charge == -1 {
                    sites.push(IonizableSite { atom_idx: i, label: "Sulfonamide", pka: 10.1, is_acid: true });
                }
                continue;
            }
            if arom.is_atom_aromatic(i) {
                // Neutral pyridine-type N, or its drawn conjugate acid [nH+] (pyridinium)
                if heavy_nbrs.len() == 2 && (total_h == 0 || (a.charge == 1 && total_h == 1)) {
                    sites.push(IonizableSite { atom_idx: i, label: "Pyridine / Imidazole-like N", pka: 5.3, is_acid: false });
                }
                continue;
            }
            let attached_arom = heavy_nbrs.iter().any(|&(nb, _)| arom.is_atom_aromatic(nb));
            let guanidine_c = heavy_nbrs.iter().find_map(|&(nb, _)| {
                (mol.atoms[nb].z == 6 && adj[nb].iter().filter(|&&(k, _, _)| mol.atoms[k].z == 7).count() >= 3)
                    .then_some(nb)
            });
            if let Some(gc) = guanidine_c {
                if seen_guanidine_c.insert(gc) {
                    let guan_ns: Vec<(usize, i32)> = adj[gc]
                        .iter()
                        .filter(|&&(k, _, _)| mol.atoms[k].z == 7)
                        .map(|&(k, _, o)| (k, o))
                        .collect();
                    let chosen_n = guan_ns
                        .iter()
                        .find(|&&(k, o)| mol.atoms[k].charge > 0 && o == 2)
                        .or_else(|| guan_ns.iter().find(|&&(k, _)| mol.atoms[k].charge > 0))
                        .or_else(|| guan_ns.iter().find(|&&(_, o)| o == 2))
                        .map(|&(k, _)| k)
                        .unwrap_or(i);
                    sites.push(IonizableSite { atom_idx: chosen_n, label: "Guanidine", pka: 12.5, is_acid: false });
                }
            } else if attached_arom {
                if heavy_nbrs.len() <= 3 && (a.charge <= 0 || (a.charge == 1 && total_h >= 1)) {
                    sites.push(IonizableSite { atom_idx: i, label: "Aniline", pka: 4.6, is_acid: false });
                }
            } else if heavy_nbrs.len() <= 3 && (a.charge <= 0 || (a.charge == 1 && total_h >= 1)) {
                // includes a drawn ammonium N+ with H (titratable conjugate acid), not quaternary NR4+
                sites.push(IonizableSite { atom_idx: i, label: "Aliphatic Amine", pka: 9.8, is_acid: false });
            }
        }
    }
    sites
}

pub fn net_charge_at_ph(sites: &[IonizableSite], ph: f64) -> f64 {
    sites
        .iter()
        .map(|s| {
            if s.is_acid {
                -1.0 / (1.0 + 10.0_f64.powf(s.pka - ph))
            } else {
                1.0 / (1.0 + 10.0_f64.powf(ph - s.pka))
            }
        })
        .sum()
}

/// Computes the dominant protonation microspecies at `ph` (`1.0..=14.0`), fractional net charge, and isoelectric point `pI`.
pub fn compute_microspecies_at_ph(mol: &ChemMolecule, ph: f64) -> MicrospeciesResult {
    let mut sites = detect_ionizable_sites(mol);
    let mut out = mol.clone();
    let adj = build_adj(mol);
    let val = CcVal::compute(mol);

    // Ensure non-primary nitrogens on the same guanidine carbon do not retain an extra +1 charge
    let mut extra_guanidine_ns: BTreeSet<usize> = BTreeSet::new();
    for s in &sites {
        if s.label == "Guanidine" {
            if let Some(gc) = adj[s.atom_idx].iter().find_map(|&(nb, _, _)| {
                (mol.atoms[nb].z == 6
                    && adj[nb].iter().filter(|&&(k, _, _)| mol.atoms[k].z == 7).count() >= 3)
                    .then_some(nb)
            }) {
                for &(k, _, _) in &adj[gc] {
                    if k != s.atom_idx && mol.atoms[k].z == 7 && mol.atoms[k].charge > 0 {
                        let k_heavy_deg = adj[k].iter().filter(|&&(nb, _, _)| mol.atoms[nb].z > 0 && !matches!(mol.atoms[nb].z, 1 | 225 | 226)).count();
                        if k_heavy_deg <= 3 {
                            extra_guanidine_ns.insert(k);
                        }
                    }
                }
            }
        }
    }

    let site_atoms: BTreeSet<usize> = sites.iter().map(|s| s.atom_idx).collect();
    let perm_charge: f64 = out
        .atoms
        .iter()
        .enumerate()
        .filter(|(i, _)| !site_atoms.contains(i) && !extra_guanidine_ns.contains(i))
        .map(|(_, a)| a.charge as f64)
        .sum();

    let mut atoms_to_remove: BTreeSet<usize> = BTreeSet::new();
    let mut apply_charge_change = |atom_idx: usize, new_charge: i32| {
        let old_charge = out.atoms[atom_idx].charge;
        let delta = new_charge - old_charge;
        out.atoms[atom_idx].charge = new_charge;
        if delta == 0 {
            return;
        }
        if let Some(h) = out.atoms[atom_idx].explicit_num_hydrogens {
            out.atoms[atom_idx].explicit_num_hydrogens = Some((h + delta).max(0));
        }
        if delta < 0 {
            let imp_h = val.implicit_h_counts.get(atom_idx).copied().unwrap_or(0) as usize;
            let need_drop = (-delta) as usize;
            if need_drop > imp_h {
                let mut to_remove = need_drop - imp_h;
                for &(nb, _, _) in &adj[atom_idx] {
                    if to_remove == 0 {
                        break;
                    }
                    if matches!(mol.atoms[nb].z, 1 | 225 | 226) && adj[nb].len() == 1 && atoms_to_remove.insert(nb) {
                        to_remove -= 1;
                    }
                }
            }
        }
    };

    for s in &sites {
        let new_charge = if s.is_acid {
            if ph > s.pka { -1 } else { 0 }
        } else if ph < s.pka {
            1
        } else {
            0
        };
        apply_charge_change(s.atom_idx, new_charge);
    }
    for &other_n in &extra_guanidine_ns {
        apply_charge_change(other_n, 0);
    }

    if !atoms_to_remove.is_empty() {
        let mut old_to_new: Vec<Option<usize>> = vec![None; out.atoms.len()];
        let mut new_atoms = Vec::with_capacity(out.atoms.len() - atoms_to_remove.len());
        for (old_i, atom) in out.atoms.into_iter().enumerate() {
            if !atoms_to_remove.contains(&old_i) {
                old_to_new[old_i] = Some(new_atoms.len());
                new_atoms.push(atom);
            }
        }
        let mut new_bonds = Vec::with_capacity(out.bonds.len());
        for mut b in out.bonds.into_iter() {
            if let (Some(nb), Some(ne)) = (
                old_to_new.get(b.begin_atom).copied().flatten(),
                old_to_new.get(b.end_atom).copied().flatten(),
            ) {
                b.begin_atom = nb;
                b.end_atom = ne;
                new_bonds.push(b);
            }
        }
        out.atoms = new_atoms;
        out.bonds = new_bonds;
        for s in &mut sites {
            if let Some(ni) = old_to_new.get(s.atom_idx).copied().flatten() {
                s.atom_idx = ni;
            }
        }
    }
    let net_charge = perm_charge + net_charge_at_ph(&sites, ph);
    let formal_charge_sum = out.atoms.iter().map(|a| a.charge).sum();

    // Solve pI (pH where net_charge == 0) via bisection if charge crosses zero across 0..=14
    let q_lo = perm_charge + net_charge_at_ph(&sites, 0.0);
    let q_hi = perm_charge + net_charge_at_ph(&sites, 14.0);
    let isoelectric_point = if q_lo >= 0.0 && q_hi <= 0.0 && !sites.is_empty() {
        let mut lo = 0.0_f64;
        let mut hi = 14.0_f64;
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if perm_charge + net_charge_at_ph(&sites, mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some(0.5 * (lo + hi))
    } else {
        None
    };

    MicrospeciesResult {
        ph,
        net_charge,
        formal_charge_sum,
        isoelectric_point,
        sites,
        molecule: out,
    }
}

// ============================================================================
// 2. Tautomer Enumerator (1,3-Prototropic Shifts: Keto-Enol, Amide-Imidic, Imine-Enamine)
// ============================================================================

fn bond_signature(mol: &ChemMolecule) -> String {
    let mut parts: Vec<String> = mol
        .bonds
        .iter()
        .map(|b| {
            let (u, v) = if b.begin_atom < b.end_atom {
                (b.begin_atom, b.end_atom)
            } else {
                (b.end_atom, b.begin_atom)
            };
            format!("{u}-{v}:{}:{:?}", b.order, b.display)
        })
        .collect();
    parts.sort();
    let chgs: Vec<String> = mol.atoms.iter().map(|a| format!("{}:{}", a.z, a.charge)).collect();
    format!("{}|{}", chgs.join(","), parts.join(";"))
}

/// Enumerates valid prototropic tautomers (keto–enol, imine–enamine, amide/lactam–imidic acid,
/// and 1,3-heterocyclic H-shifts).
pub fn enumerate_tautomers(mol: &ChemMolecule, max_count: usize) -> Vec<(String, ChemMolecule)> {
    let n = mol.atoms.len();
    let adj = build_adj(mol);
    let val = CcVal::compute(mol);
    let mut results = vec![("Input tautomer".to_string(), mol.clone())];
    let mut seen = BTreeSet::new();
    seen.insert(bond_signature(mol));

    // Match 1,3-triad: X(=)Y(-)Z-H  -->  H-X(-)Y(=)Z
    for y in 0..n {
        if !matches!(mol.atoms[y].z, 6 | 7) {
            continue;
        }
        for &(x, bx, ox) in &adj[y] {
            if ox != 2 || !matches!(mol.atoms[x].z, 6 | 7 | 8 | 16) {
                continue;
            }
            let x_heavy_deg = adj[x].iter().filter(|&&(nb, _, _)| mol.atoms[nb].z > 0 && !matches!(mol.atoms[nb].z, 1 | 225 | 226)).count();
            for &(z, bz, oz) in &adj[y] {
                if z == x || oz != 1 || !matches!(mol.atoms[z].z, 6 | 7 | 8 | 16) {
                    continue;
                }
                let z_heavy_deg = adj[z].iter().filter(|&&(nb, _, _)| mol.atoms[nb].z > 0 && !matches!(mol.atoms[nb].z, 1 | 225 | 226)).count();
                // Skip degenerate identity swaps (e.g. carboxylic acids, symmetric amidines)
                if mol.atoms[x].z == mol.atoms[z].z && x_heavy_deg == 1 && z_heavy_deg == 1 {
                    continue;
                }
                let zh = val.implicit_h_counts.get(z).copied().unwrap_or(0);
                let exp_h_bond = if zh == 0 {
                    adj[z]
                        .iter()
                        .find(|&&(nb, _, o)| o == 1 && matches!(mol.atoms[nb].z, 1 | 225 | 226) && adj[nb].len() == 1)
                        .map(|&(nb, bi, _)| (nb, bi))
                } else {
                    None
                };
                if zh < 1 && exp_h_bond.is_none() {
                    continue;
                }
                // Avoid breaking a benzene-like aromatic C-C unless heteroatom involved
                if mol.atoms[x].z == 6 && mol.atoms[z].z == 6 {
                    continue;
                }
                let mut cand = mol.clone();
                cand.bonds[bx].order = 1;
                cand.bonds[bz].order = 2;
                if let Some((h_atom, h_bi)) = exp_h_bond {
                    if cand.bonds[h_bi].begin_atom == z {
                        cand.bonds[h_bi].begin_atom = x;
                    } else if cand.bonds[h_bi].end_atom == z {
                        cand.bonds[h_bi].end_atom = x;
                    }
                    let dx = cand.atoms[h_atom].x - cand.atoms[z].x;
                    let dy = cand.atoms[h_atom].y - cand.atoms[z].y;
                    let dz = cand.atoms[h_atom].z_coord - cand.atoms[z].z_coord;
                    cand.atoms[h_atom].x = cand.atoms[x].x + dx;
                    cand.atoms[h_atom].y = cand.atoms[x].y + dy;
                    cand.atoms[h_atom].z_coord = cand.atoms[x].z_coord + dz;
                }
                if let Some(h) = cand.atoms[z].explicit_num_hydrogens {
                    cand.atoms[z].explicit_num_hydrogens = Some((h - 1).max(0));
                }
                if let Some(h) = cand.atoms[x].explicit_num_hydrogens {
                    cand.atoms[x].explicit_num_hydrogens = Some(h + 1);
                }
                let sig = bond_signature(&cand);
                if seen.insert(sig) {
                    if results.len() >= max_count.max(1) {
                        return results;
                    }
                    let desc = match (mol.atoms[x].z, mol.atoms[z].z) {
                        (8, 6) => "Enol tautomer",
                        (6, 8) => "Keto tautomer",
                        (8, 7) => "Imidic acid / Lactim tautomer",
                        (7, 8) => "Amide / Lactam tautomer",
                        (7, 6) => "Enamine tautomer",
                        (6, 7) => "Imine tautomer",
                        _ => "1,3-Prototropic tautomer",
                    };
                    results.push((desc.to_string(), cand));
                }
            }
        }
    }
    results
}

// ============================================================================
// 3. Stereoisomer Enumerator (2^n Tetrahedral Centers)
// ============================================================================

/// Atom at the narrow (stereo-defining) end of a wedge/hash/bold/hollow-wedge bond.
fn wedge_root(b: &crate::ChemBond) -> Option<usize> {
    match b.display {
        BondDisplay::WedgeBegin
        | BondDisplay::WedgedHashBegin
        | BondDisplay::HollowWedgeBegin
        | BondDisplay::Bold
        | BondDisplay::Hash => Some(b.begin_atom),
        BondDisplay::WedgeEnd | BondDisplay::WedgedHashEnd | BondDisplay::HollowWedgeEnd => {
            Some(b.end_atom)
        }
        _ => None,
    }
}

fn is_stereo_bond_at(b: &crate::ChemBond, ai: usize) -> bool {
    match b.display {
        BondDisplay::WedgeBegin
        | BondDisplay::WedgedHashBegin
        | BondDisplay::HollowWedgeBegin => b.begin_atom == ai,
        BondDisplay::WedgeEnd | BondDisplay::WedgedHashEnd | BondDisplay::HollowWedgeEnd => {
            b.end_atom == ai
        }
        BondDisplay::Bold | BondDisplay::Hash => b.begin_atom == ai || b.end_atom == ai,
        _ => false,
    }
}

fn flip_stereo_display(display: BondDisplay) -> BondDisplay {
    match display {
        BondDisplay::WedgeBegin | BondDisplay::HollowWedgeBegin => BondDisplay::WedgedHashBegin,
        BondDisplay::WedgedHashBegin => BondDisplay::WedgeBegin,
        BondDisplay::WedgeEnd | BondDisplay::HollowWedgeEnd => BondDisplay::WedgedHashEnd,
        BondDisplay::WedgedHashEnd => BondDisplay::WedgeEnd,
        BondDisplay::Bold => BondDisplay::Hash,
        BondDisplay::Hash => BondDisplay::Bold,
        other => other,
    }
}

fn v3_sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn v3_add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn v3_scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn v3_dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn v3_cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn v3_unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = v3_dot(a, a).sqrt();
    if n > 1e-8 {
        Some([a[0] / n, a[1] / n, a[2] / n])
    } else {
        None
    }
}

fn v3_perp(u: [f64; 3]) -> [f64; 3] {
    let r = if u[2].abs() < 0.85 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    v3_unit(v3_cross(u, r)).unwrap_or([1.0, 0.0, 0.0])
}

/// Returns `Some(branch_atoms)` if `(center, nb)` is a non-ring substituent edge,
/// or `None` if `nb` lies on a ring containing `center`.
fn non_ring_branch(
    adj: &[Vec<(usize, usize, i32)>],
    center: usize,
    nb: usize,
) -> Option<Vec<usize>> {
    let mut visited = vec![false; adj.len()];
    visited[nb] = true;
    let mut stack = vec![nb];
    let mut branch = vec![nb];
    while let Some(u) = stack.pop() {
        for &(v, _, _) in &adj[u] {
            if u == nb && v == center {
                continue;
            }
            if v == center {
                return None;
            }
            if !visited[v] {
                visited[v] = true;
                stack.push(v);
                branch.push(v);
            }
        }
    }
    Some(branch)
}

fn rotate_180_around_axis(
    mol: &mut ChemMolecule,
    atoms: &[usize],
    origin: [f64; 3],
    axis: [f64; 3],
) {
    for &idx in atoms {
        let p = [mol.atoms[idx].x, mol.atoms[idx].y, mol.atoms[idx].z_coord];
        let rel = v3_sub(p, origin);
        let proj = v3_dot(rel, axis);
        let rot = v3_sub(v3_scale(axis, 2.0 * proj), rel);
        let np = v3_add(origin, rot);
        mol.atoms[idx].x = np[0];
        mol.atoms[idx].y = np[1];
        mol.atoms[idx].z_coord = np[2];
    }
}

fn invert_3d_stereocenter(
    mol: &mut ChemMolecule,
    ai: usize,
    adj: &[Vec<(usize, usize, i32)>],
    all_centers: &BTreeSet<usize>,
    single_center_mol: bool,
) {
    let nbrs: Vec<usize> = adj[ai].iter().map(|&(nb, _, _)| nb).collect();
    let deg = nbrs.len();
    if deg < 3 {
        return;
    }
    let pos_of = |m: &ChemMolecule, idx: usize| [m.atoms[idx].x, m.atoms[idx].y, m.atoms[idx].z_coord];
    let c = pos_of(mol, ai);

    let mut non_ring: Vec<(usize, Vec<usize>, bool)> = Vec::new();
    let mut ring_nbrs: Vec<usize> = Vec::new();
    for &nb in &nbrs {
        if let Some(branch) = non_ring_branch(adj, ai, nb) {
            let has_other_center = branch.iter().any(|idx| all_centers.contains(idx));
            non_ring.push((nb, branch, has_other_center));
        } else {
            ring_nbrs.push(nb);
        }
    }
    non_ring.sort_by_key(|(_, b, has_c)| (*has_c, b.len()));

    if non_ring.len() >= 2 {
        let (nb0, ref br0, _) = non_ring[0];
        let (nb1, ref br1, _) = non_ring[1];
        let Some(u0) = v3_unit(v3_sub(pos_of(mol, nb0), c)) else {
            return;
        };
        let Some(u1) = v3_unit(v3_sub(pos_of(mol, nb1), c)) else {
            return;
        };
        // Proper 180° rotation around bisector swaps u0 <-> u1 without inverting any centers inside br0/br1
        let axis = v3_unit(v3_add(u0, u1)).unwrap_or_else(|| v3_perp(u0));
        rotate_180_around_axis(mol, br0, c, axis);
        rotate_180_around_axis(mol, br1, c, axis);
    } else if non_ring.len() == 1 {
        let (nb0, ref br0, _) = non_ring[0];
        if deg == 3 && ring_nbrs.len() >= 2 {
            let u1 = v3_sub(pos_of(mol, ring_nbrs[0]), c);
            let u2 = v3_sub(pos_of(mol, ring_nbrs[1]), c);
            let Some(n_hat) = v3_unit(v3_cross(u1, u2)) else {
                return;
            };
            let Some(u0) = v3_unit(v3_sub(pos_of(mol, nb0), c)) else {
                return;
            };
            let u_par = v3_sub(u0, v3_scale(n_hat, v3_dot(u0, n_hat)));
            let axis = v3_unit(u_par)
                .or_else(|| v3_unit(u1))
                .unwrap_or_else(|| v3_perp(n_hat));
            rotate_180_around_axis(mol, br0, c, axis);
        } else if deg >= 4 && ring_nbrs.len() >= 3 {
            let r1 = pos_of(mol, ring_nbrs[0]);
            let r2 = pos_of(mol, ring_nbrs[1]);
            let r3 = pos_of(mol, ring_nbrs[2]);
            let Some(n_hat) = v3_unit(v3_cross(v3_sub(r2, r1), v3_sub(r3, r1))) else {
                return;
            };
            let h = v3_dot(v3_sub(c, r1), n_hat);
            let c_new = v3_sub(c, v3_scale(n_hat, 2.0 * h));
            let Some(u0) = v3_unit(v3_sub(pos_of(mol, nb0), c)) else {
                return;
            };
            let u_par = v3_sub(u0, v3_scale(n_hat, v3_dot(u0, n_hat)));
            let axis = v3_unit(u_par)
                .or_else(|| v3_unit(v3_sub(r2, r1)))
                .unwrap_or_else(|| v3_perp(n_hat));
            rotate_180_around_axis(mol, br0, c, axis);
            let shift = v3_sub(c_new, c);
            for &idx in br0 {
                mol.atoms[idx].x += shift[0];
                mol.atoms[idx].y += shift[1];
                mol.atoms[idx].z_coord += shift[2];
            }
            mol.atoms[ai].x = c_new[0];
            mol.atoms[ai].y = c_new[1];
            mol.atoms[ai].z_coord = c_new[2];
        }
    } else if deg == 3 && ring_nbrs.len() >= 3 {
        let r1 = pos_of(mol, ring_nbrs[0]);
        let r2 = pos_of(mol, ring_nbrs[1]);
        let r3 = pos_of(mol, ring_nbrs[2]);
        if let Some(n_hat) = v3_unit(v3_cross(v3_sub(r2, r1), v3_sub(r3, r1))) {
            let h = v3_dot(v3_sub(c, r1), n_hat);
            let c_new = v3_sub(c, v3_scale(n_hat, 2.0 * h));
            mol.atoms[ai].x = c_new[0];
            mol.atoms[ai].y = c_new[1];
            mol.atoms[ai].z_coord = c_new[2];
        }
    } else if single_center_mol {
        for a in &mut mol.atoms {
            a.z_coord = -a.z_coord;
        }
    }
}

/// Enumerates tetrahedral stereoisomers by inverting stereo bonds (2D) or 3D substituent geometry
/// at perceived stereocenters (capped at `max_count`, typically 8–16).
pub fn enumerate_stereoisomers(mol: &ChemMolecule, max_count: usize) -> Vec<(String, ChemMolecule)> {
    let stereo = perceive_stereochemistry(mol);
    let n = mol.atoms.len();
    let adj = build_adj(mol);

    let mut center_list: Vec<usize> = Vec::new();
    for (&ai, &code) in &stereo.atom_stereo {
        if code >= 2 && ai < n && !center_list.contains(&ai) {
            center_list.push(ai);
        }
    }
    // Fallback (2D): also include any explicitly stereo-marked bond's root not yet in `center_list`
    if !mol.has_3d_coords {
        for b in &mol.bonds {
            if let Some(root) = wedge_root(b) {
                if root < n && !center_list.contains(&root) {
                    center_list.push(root);
                }
            }
        }
    }

    let center_set: BTreeSet<usize> = center_list.iter().copied().collect();
    // For each center: (atom_idx, all stereo bonds rooted at atom_idx, optional fallback single bond)
    let mut center_entries: Vec<(usize, Vec<usize>, Option<usize>)> = Vec::new();
    for &ai in &center_list {
        let stereo_bonds: Vec<usize> = adj[ai]
            .iter()
            .filter(|&&(nb, bi, _)| {
                let b = &mol.bonds[bi];
                if !is_stereo_bond_at(b, ai) {
                    return false;
                }
                // Avoid double-flipping a Bold/Hash bond shared directly between two stereocenters
                if matches!(b.display, BondDisplay::Bold | BondDisplay::Hash)
                    && center_set.contains(&nb)
                {
                    b.begin_atom == ai
                } else {
                    true
                }
            })
            .map(|&(_, bi, _)| bi)
            .collect();
        let fallback_bond = if stereo_bonds.is_empty() {
            adj[ai]
                .iter()
                .find(|&&(_, bi, o)| o == 1 && wedge_root(&mol.bonds[bi]).is_none())
                .or_else(|| adj[ai].iter().find(|&&(_, _, o)| o == 1))
                .map(|&(_, bi, _)| bi)
        } else {
            None
        };
        if mol.has_3d_coords || !stereo_bonds.is_empty() || fallback_bond.is_some() {
            center_entries.push((ai, stereo_bonds, fallback_bond));
        }
    }

    if center_entries.is_empty() {
        return vec![("Achiral / No stereocenters detected".to_string(), mol.clone())];
    }

    let k = center_entries.len().min(4); // up to 16 stereoisomers
    let total = (1usize << k).min(max_count.max(1));
    let active_centers: BTreeSet<usize> = center_entries.iter().take(k).map(|&(ai, _, _)| ai).collect();
    let mut out = Vec::with_capacity(total);
    for mask in 0..total {
        let mut iso = mol.clone();
        let mut tags = Vec::new();
        for bit in 0..k {
            let (ai, ref stereo_bonds, fallback_bond) = center_entries[bit];
            let flip = ((mask >> bit) & 1) == 1;
            if mol.has_3d_coords {
                if flip {
                    invert_3d_stereocenter(&mut iso, ai, &adj, &active_centers, k == 1);
                    for &bi in stereo_bonds {
                        iso.bonds[bi].display = flip_stereo_display(iso.bonds[bi].display);
                    }
                }
            } else if !stereo_bonds.is_empty() {
                if flip {
                    for &bi in stereo_bonds {
                        iso.bonds[bi].display = flip_stereo_display(iso.bonds[bi].display);
                    }
                }
            } else if let Some(bi) = fallback_bond {
                let b = &mut iso.bonds[bi];
                if b.begin_atom == ai {
                    b.display = if !flip {
                        BondDisplay::WedgeBegin
                    } else {
                        BondDisplay::WedgedHashBegin
                    };
                } else {
                    b.display = if !flip {
                        BondDisplay::WedgeEnd
                    } else {
                        BondDisplay::WedgedHashEnd
                    };
                }
            }
            tags.push(format!("C{}:{}", ai + 1, if !flip { "▲" } else { "┄" }));
        }
        let st = perceive_stereochemistry(&iso);
        let rs_tags: Vec<String> = center_entries
            .iter()
            .take(k)
            .filter_map(|&(ai, _, _)| match st.atom_stereo.get(&ai).copied() {
                Some(2) => Some(format!("{}(R)", ai + 1)),
                Some(3) => Some(format!("{}(S)", ai + 1)),
                Some(4) => Some(format!("{}(r)", ai + 1)),
                Some(5) => Some(format!("{}(s)", ai + 1)),
                _ => None,
            })
            .collect();
        let label = if !rs_tags.is_empty() {
            format!("Isomer {}: {}", mask + 1, rs_tags.join(", "))
        } else {
            format!("Isomer {}: {}", mask + 1, tags.join(" "))
        };
        out.push((label, iso));
    }
    out
}

// ============================================================================
// 4. Resonance Structure Generator & Curved-Arrow Electron Pusher
// ============================================================================

#[derive(Debug, Clone, PartialEq)]
pub struct ResonanceContributor {
    pub description: String,
    pub weight_score: i32,
    pub molecule: ChemMolecule,
}

/// Enumerates valid resonance contributors (polarized carbonyl/imine/nitro forms, lone-pair donation
/// into adjacent π-bonds, carboxylate delocalization, and alternate Kekulé aromatic rings).
pub fn enumerate_resonance_structures(mol: &ChemMolecule, max_count: usize) -> Vec<ResonanceContributor> {
    let n = mol.atoms.len();
    let adj = build_adj(mol);
    let val = CcVal::compute(mol);
    let mut seen = BTreeSet::new();
    seen.insert(bond_signature(mol));

    let score_mol = |m: &ChemMolecule| -> i32 {
        let chg_pen: i32 = m.atoms.iter().map(|a| a.charge.abs() * 15).sum();
        let neg_on_en: i32 = m
            .atoms
            .iter()
            .map(|a| if a.charge < 0 && matches!(a.z, 7 | 8 | 9 | 16) { 6 } else { 0 })
            .sum();
        100 - chg_pen + neg_on_en
    };

    let mut out = vec![ResonanceContributor {
        description: "Major / Input contributor".to_string(),
        weight_score: score_mol(mol),
        molecule: mol.clone(),
    }];

    // 1. Polarized heteronuclear double bond: X=Y -> X(+)-Y(-) (e.g., C=O -> C(+)-O(-))
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.order == 2 && b.begin_atom < n && b.end_atom < n {
            let (u, v) = (b.begin_atom, b.end_atom);
            let pairs = [(u, v), (v, u)];
            for (donor, acc) in pairs {
                if mol.atoms[donor].z == 6 && matches!(mol.atoms[acc].z, 7 | 8 | 16) {
                    let mut cand = mol.clone();
                    cand.bonds[bi].order = 1;
                    cand.atoms[donor].charge += 1;
                    cand.atoms[acc].charge -= 1;
                    if seen.insert(bond_signature(&cand)) {
                        out.push(ResonanceContributor {
                            description: format!("Polarized π-bond (atom #{}⁺ — #{}⁻)", donor + 1, acc + 1),
                            weight_score: score_mol(&cand),
                            molecule: cand,
                        });
                    }
                }
            }
        }
    }

    // 2. Allylic / Amide / Carboxylate 3-atom delocalization: D(-/lp)-Y=A -> D(+/0)=Y-A(-)
    for y in 0..n {
        for &(acc, ba, oa) in &adj[y] {
            if oa != 2 {
                continue;
            }
            for &(don, bd, od) in &adj[y] {
                if don == acc || od != 1 {
                    continue;
                }
                let don_no_mult = adj[don].iter().all(|&(_, _, o)| o == 1);
                let don_z = mol.atoms[don].z;
                let don_chg = mol.atoms[don].charge;
                let don_total_bonds = val.sbo[don] + i32::from(val.implicit_h_counts[don]);
                let don_has_anion_lp = if don_chg < 0 {
                    let (val_e, max_bo) = match don_z {
                        6 => (4, 4),
                        7 => (5, 4),
                        8 => (6, 3),
                        9 => (7, 2),
                        15 => (5, 5),
                        16 => (6, 6),
                        17 | 35 | 53 => (7, 2),
                        _ => (0, 0),
                    };
                    let non_bonding_e =
                        val_e - don_chg - don_total_bonds - mol.atoms[don].radical_electrons();
                    max_bo > 0 && don_total_bonds < max_bo && non_bonding_e >= 2
                } else {
                    false
                };
                let can_donate = don_has_anion_lp
                    || (matches!(don_z, 7 | 8 | 16) && don_chg == 0 && don_no_mult);
                if can_donate {
                    let mut cand = mol.clone();
                    cand.bonds[bd].order = 2;
                    cand.bonds[ba].order = 1;
                    cand.atoms[don].charge += 1;
                    cand.atoms[acc].charge -= 1;
                    if seen.insert(bond_signature(&cand)) {
                        let desc = if mol.atoms[don].charge < 0 {
                            format!("Anionic delocalization (#{} → #{})", don + 1, acc + 1)
                        } else {
                            format!("Lone-pair conjugation (#{} → #{})", don + 1, acc + 1)
                        };
                        out.push(ResonanceContributor {
                            description: desc,
                            weight_score: score_mol(&cand),
                            molecule: cand,
                        });
                    }
                }
            }
        }
    }

    // 3. Alternate Kekulé aromatic ring resonance form (constrained valid re-kekulization so fused rings & heterocycles stay valence-valid)
    let arom = CcAromaticityInfo::perceive(mol);
    let arom_dbl_bonds: Vec<usize> = mol
        .bonds
        .iter()
        .enumerate()
        .filter(|&(bi, b)| arom.is_bond_aromatic(bi) && b.order == 2)
        .map(|(bi, _)| bi)
        .collect();
    if arom_dbl_bonds.len() >= 3 {
        let mut base_dek = mol.clone();
        crate::dekekulize_aromatic_bonds(&mut base_dek);
        for &ban_bi in &arom_dbl_bonds {
            let mut kek = base_dek.clone();
            // Forbid one previously-double aromatic bond from being double while keeping order == 6
            // so aromatic valence perception remains intact during constrained re-kekulization.
            if crate::kekulize_aromatic_bonds_excluding(&mut kek, Some(ban_bi))
                && seen.insert(bond_signature(&kek))
            {
                out.push(ResonanceContributor {
                    description: "Alternate Kekulé aromatic contributor".to_string(),
                    weight_score: score_mol(&kek),
                    molecule: kek,
                });
                break;
            }
        }
    }

    out.sort_by(|a, b| b.weight_score.cmp(&a.weight_score));
    out.truncate(max_count.max(1));
    out
}

/// Applies a curved electron-pushing arrow (`from_atom -> to_atom`) and returns the resulting
/// mechanistic intermediate / resonance form with updated bond orders and formal charges!
pub fn apply_electron_push_arrow(
    mol: &ChemMolecule,
    from_atom: usize,
    to_atom: usize,
) -> Result<(ChemMolecule, String), String> {
    let n = mol.atoms.len();
    if from_atom >= n || to_atom >= n || from_atom == to_atom {
        return Err("Select two distinct atoms for an electron-pushing arrow".to_string());
    }
    let mut out = mol.clone();
    // Case A: Direct bond between from_atom and to_atom
    if let Some(bi) = out.bonds.iter().position(|b| {
        (b.begin_atom == from_atom && b.end_atom == to_atom)
            || (b.begin_atom == to_atom && b.end_atom == from_atom)
    }) {
        let ord = out.bonds[bi].order;
        if !(1..=4).contains(&ord) {
            // 5 = dative, 6 = aromatic, 7+ = H-bond/any: decrementing/incrementing would yield a different bond type
            return Err(format!("Cannot push electrons along a bond of type code {ord}; draw it as a single/double/triple bond"));
        }
        if ord >= 2 {
            // Heterolytic π-bond shift onto to_atom: A=B -> A(+)-B(-)
            out.bonds[bi].order -= 1;
            out.atoms[from_atom].charge += 1;
            out.atoms[to_atom].charge -= 1;
            return Ok((
                out,
                format!("Pushed π-electrons from #{} onto #{} (bond order {}, formal charges updated)", from_atom + 1, to_atom + 1, mol.bonds[bi].order - 1),
            ));
        } else {
            // Lone pair from `from_atom` forms a π-bond with `to_atom`: A-B -> A(+)=B(-)
            // If `to_atom` has an adjacent π-bond, push that π-bond out to maintain octet!
            if matches!(out.atoms[from_atom].z, 1 | 225 | 226)
                || matches!(out.atoms[to_atom].z, 1 | 225 | 226)
            {
                return Err("Cannot form a multiple bond to hydrogen".to_string());
            }
            out.bonds[bi].order += 1;
            out.atoms[from_atom].charge += 1;
            let adj_pi = out.bonds.iter().enumerate().find(|&(k, b)| {
                k != bi && (2..=4).contains(&b.order) && (b.begin_atom == to_atom || b.end_atom == to_atom)
            }).map(|(k, b)| (k, if b.begin_atom == to_atom { b.end_atom } else { b.begin_atom }));
            if let Some((pi_idx, sink)) = adj_pi {
                if sink < n {
                    out.bonds[pi_idx].order -= 1;
                    out.atoms[sink].charge -= 1;
                    return Ok((
                        out,
                        format!("Conjugated push: lone pair #{} → π(#{}-#{}) → atom #{}⁻", from_atom + 1, from_atom + 1, to_atom + 1, sink + 1),
                    ));
                }
            }
            out.atoms[to_atom].charge -= 1;
            return Ok((
                out,
                format!("Formed π-bond between #{} and #{} from lone pair", from_atom + 1, to_atom + 1),
            ));
        }
    }

    // Case B: Nucleophilic attack between two non-bonded atoms (`from_atom` attacks `to_atom`)
    let next_id = out.bonds.iter().map(|b| b.id).max().unwrap_or(100).saturating_add(1);
    out.add_bond(next_id, from_atom, to_atom, 1, BondDisplay::Solid);
    out.atoms[from_atom].charge += 1;
    // If electrophile `to_atom` has a π-bond (e.g. C=O), break it onto its partner!
    let adj_pi = out.bonds.iter().enumerate().find(|&(k, b)| {
        k + 1 < out.bonds.len() && (2..=4).contains(&b.order) && (b.begin_atom == to_atom || b.end_atom == to_atom)
    }).map(|(k, b)| (k, if b.begin_atom == to_atom { b.end_atom } else { b.begin_atom }));
    if let Some((pi_idx, sink)) = adj_pi {
        if sink < n {
            out.bonds[pi_idx].order -= 1;
            out.atoms[sink].charge -= 1;
            return Ok((
                out,
                format!("Nucleophilic addition: #{} attacked #{}, π-electrons shifted to #{}⁻", from_atom + 1, to_atom + 1, sink + 1),
            ));
        }
    }
    out.atoms[to_atom].charge -= 1;
    Ok((
        out,
        format!("Formed σ-bond via electron push #{} → #{}", from_atom + 1, to_atom + 1),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ChemAtom;

    #[test]
    fn test_glycine_zwitterion_ph_and_pi() {
        // Glycine: H2N-CH2-C(=O)-OH
        let mut gly = ChemMolecule::new();
        gly.add_atom(ChemAtom::new(1, 7)); // N
        gly.add_atom(ChemAtom::new(2, 6)); // CH2
        gly.add_atom(ChemAtom::new(3, 6)); // C=O
        gly.add_atom(ChemAtom::new(4, 8)); // =O
        gly.add_atom(ChemAtom::new(5, 8)); // -OH
        gly.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        gly.add_bond(11, 1, 2, 1, BondDisplay::Solid);
        gly.add_bond(12, 2, 3, 2, BondDisplay::Solid);
        gly.add_bond(13, 2, 4, 1, BondDisplay::Solid);

        let phys = compute_microspecies_at_ph(&gly, 7.4);
        assert_eq!(phys.molecule.atoms[0].charge, 1, "Amine protonated at pH 7.4");
        assert_eq!(phys.molecule.atoms[4].charge, -1, "Carboxylate deprotonated at pH 7.4");
        assert_eq!(phys.formal_charge_sum, 0);
        let pi = phys.isoelectric_point.expect("amphoteric pI");
        assert!((pi - 7.0).abs() < 1.2, "Expected Glycine pI ~6-7, got {pi:.2}");
    }

    #[test]
    fn test_drawn_zwitterion_ammonium_is_titratable() {
        // Glycine drawn as zwitterion: H3N(+)-CH2-C(=O)-O(-)
        let mut gly = ChemMolecule::new();
        let mut n = ChemAtom::new(1, 7);
        n.charge = 1;
        gly.add_atom(n);
        gly.add_atom(ChemAtom::new(2, 6));
        gly.add_atom(ChemAtom::new(3, 6));
        gly.add_atom(ChemAtom::new(4, 8));
        let mut o = ChemAtom::new(5, 8);
        o.charge = -1;
        gly.add_atom(o);
        gly.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        gly.add_bond(11, 1, 2, 1, BondDisplay::Solid);
        gly.add_bond(12, 2, 3, 2, BondDisplay::Solid);
        gly.add_bond(13, 2, 4, 1, BondDisplay::Solid);
        let r = compute_microspecies_at_ph(&gly, 12.0);
        assert_eq!(r.molecule.atoms[0].charge, 0, "ammonium deprotonates at pH 12");
        let pi = r.isoelectric_point.expect("pI");
        assert!((pi - 7.0).abs() < 1.2, "got {pi:.2}");
    }

    #[test]
    fn test_counts_respect_max_and_push_rejects_aromatic() {
        let mut ace = ChemMolecule::new();
        ace.add_atom(ChemAtom::new(1, 6));
        ace.add_atom(ChemAtom::new(2, 6));
        ace.add_atom(ChemAtom::new(3, 8));
        ace.add_atom(ChemAtom::new(4, 6));
        ace.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        ace.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        ace.add_bond(12, 1, 3, 1, BondDisplay::Solid);
        assert_eq!(enumerate_tautomers(&ace, 1).len(), 1);
        let mut arom = ace.clone();
        arom.bonds[1].order = 6;
        assert!(apply_electron_push_arrow(&arom, 1, 2).is_err());
    }

    #[test]
    fn test_tautomer_resonance_and_electron_push() {
        // Acetone: CH3-C(=O)-CH3
        let mut ace = ChemMolecule::new();
        ace.add_atom(ChemAtom::new(1, 6));
        ace.add_atom(ChemAtom::new(2, 6));
        ace.add_atom(ChemAtom::new(3, 8));
        ace.add_atom(ChemAtom::new(4, 6));
        ace.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        ace.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        ace.add_bond(12, 1, 3, 1, BondDisplay::Solid);

        let tauts = enumerate_tautomers(&ace, 6);
        assert!(tauts.len() >= 2, "Acetone must enumerate its enol tautomer");
        let res = enumerate_resonance_structures(&ace, 6);
        assert!(res.len() >= 2, "Acetone must enumerate C(+)-O(-) resonance contributor");
        let (pushed, msg) = apply_electron_push_arrow(&ace, 1, 2).expect("push C=O");
        assert_eq!(pushed.bonds[1].order, 1);
        assert_eq!(pushed.atoms[1].charge, 1);
        assert_eq!(pushed.atoms[2].charge, -1);
        assert!(msg.contains("π-electrons"));
    }

    #[test]
    fn test_ionizable_sites_sulfonamide_azide_quaternary_aniline_and_guanidine() {
        // 1. Tertiary sulfonamide Me-S(=O)(=O)-N(Me)2 must NOT be detected as Aliphatic Amine
        let mut tert_sulf = ChemMolecule::new();
        for (id, z) in [(1, 6), (2, 16), (3, 8), (4, 8), (5, 7), (6, 6), (7, 6)] {
            tert_sulf.add_atom(ChemAtom::new(id, z));
        }
        tert_sulf.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        tert_sulf.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        tert_sulf.add_bond(12, 1, 3, 2, BondDisplay::Solid);
        tert_sulf.add_bond(13, 1, 4, 1, BondDisplay::Solid);
        tert_sulf.add_bond(14, 4, 5, 1, BondDisplay::Solid);
        tert_sulf.add_bond(15, 4, 6, 1, BondDisplay::Solid);
        assert!(detect_ionizable_sites(&tert_sulf).is_empty(), "Tertiary sulfonamide is non-ionizable");

        // 2. Anionic sulfonamide Me-S(=O)(=O)-[N-]-Me is detected as acidic Sulfonamide, not Amine
        let mut an_sulf = ChemMolecule::new();
        for (id, z) in [(1, 6), (2, 16), (3, 8), (4, 8), (5, 7), (6, 6)] {
            let mut a = ChemAtom::new(id, z);
            if id == 5 {
                a.charge = -1;
            }
            an_sulf.add_atom(a);
        }
        an_sulf.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        an_sulf.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        an_sulf.add_bond(12, 1, 3, 2, BondDisplay::Solid);
        an_sulf.add_bond(13, 1, 4, 1, BondDisplay::Solid);
        an_sulf.add_bond(14, 4, 5, 1, BondDisplay::Solid);
        let an_sites = detect_ionizable_sites(&an_sulf);
        assert_eq!(an_sites.len(), 1);
        assert_eq!(an_sites[0].label, "Sulfonamide");
        assert!(an_sites[0].is_acid);

        // 3. Organic azide Me-N=[N+]=[N-] has no ionizable amine sites
        let mut azide = ChemMolecule::new();
        azide.add_atom(ChemAtom::new(1, 6));
        azide.add_atom(ChemAtom::new(2, 7));
        let mut n2 = ChemAtom::new(3, 7);
        n2.charge = 1;
        azide.add_atom(n2);
        let mut n3 = ChemAtom::new(4, 7);
        n3.charge = -1;
        azide.add_atom(n3);
        azide.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        azide.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        azide.add_bond(12, 2, 3, 2, BondDisplay::Solid);
        assert!(detect_ionizable_sites(&azide).is_empty(), "Azide must be excluded");

        // 4. Quaternary anilinium Ph-[N+](Me)3 must keep +1 charge at high pH
        let mut q_anil = ChemMolecule::new();
        for i in 0..6 {
            q_anil.add_atom(ChemAtom::new(i + 1, 6));
        }
        let mut qn = ChemAtom::new(7, 7);
        qn.charge = 1;
        q_anil.add_atom(qn);
        for i in 0..3 {
            q_anil.add_atom(ChemAtom::new(8 + i, 6));
        }
        for i in 0..6 {
            let ord = if i % 2 == 0 { 2 } else { 1 };
            q_anil.add_bond(10 + i as u32, i, (i + 1) % 6, ord, BondDisplay::Solid);
        }
        q_anil.add_bond(20, 0, 6, 1, BondDisplay::Solid);
        q_anil.add_bond(21, 6, 7, 1, BondDisplay::Solid);
        q_anil.add_bond(22, 6, 8, 1, BondDisplay::Solid);
        q_anil.add_bond(23, 6, 9, 1, BondDisplay::Solid);
        assert!(detect_ionizable_sites(&q_anil).is_empty(), "Quaternary anilinium is not titratable");
        let q_res = compute_microspecies_at_ph(&q_anil, 12.0);
        assert_eq!(q_res.molecule.atoms[6].charge, 1);
        assert_eq!(q_res.formal_charge_sum, 1);

        // 5. Drawn protonated guanidine Me-NH-C(=[NH2+])-NH2 must select the [NH2+] site and not double-charge
        let mut guan = ChemMolecule::new();
        guan.add_atom(ChemAtom::new(1, 6)); // Me
        guan.add_atom(ChemAtom::new(2, 7)); // -NH- (idx 1)
        guan.add_atom(ChemAtom::new(3, 6)); // C (idx 2)
        let mut nh2p = ChemAtom::new(4, 7);
        nh2p.charge = 1;
        guan.add_atom(nh2p); // =[NH2+] (idx 3)
        guan.add_atom(ChemAtom::new(5, 7)); // -NH2 (idx 4)
        guan.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        guan.add_bond(11, 1, 2, 1, BondDisplay::Solid);
        guan.add_bond(12, 2, 3, 2, BondDisplay::Solid);
        guan.add_bond(13, 2, 4, 1, BondDisplay::Solid);
        let g7 = compute_microspecies_at_ph(&guan, 7.4);
        assert_eq!(g7.sites.len(), 1);
        assert_eq!(g7.sites[0].atom_idx, 3);
        assert_eq!(g7.formal_charge_sum, 1);
        let g14 = compute_microspecies_at_ph(&guan, 14.0);
        assert_eq!(g14.formal_charge_sum, 0);

        // 6. Explicit H removal on deprotonation and explicit_num_hydrogens adjustment
        let mut acoh = ChemMolecule::new();
        acoh.add_atom(ChemAtom::new(1, 6)); // CH3
        acoh.add_atom(ChemAtom::new(2, 6)); // C=O
        acoh.add_atom(ChemAtom::new(3, 8)); // =O
        let mut oh = ChemAtom::new(4, 8);
        oh.explicit_num_hydrogens = Some(1);
        acoh.add_atom(oh); // -O-H
        acoh.add_atom(ChemAtom::new(5, 1)); // explicit H
        acoh.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        acoh.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        acoh.add_bond(12, 1, 3, 1, BondDisplay::Solid);
        acoh.add_bond(13, 3, 4, 1, BondDisplay::Solid);
        let ac_phys = compute_microspecies_at_ph(&acoh, 7.4);
        assert_eq!(ac_phys.molecule.atoms.len(), 4, "Explicit acidic H should be removed on deprotonation");
        assert_eq!(ac_phys.molecule.atoms[3].charge, -1);
        assert_eq!(ac_phys.molecule.atoms[3].explicit_num_hydrogens, Some(0));
    }

    #[test]
    fn test_tautomers_explicit_h_and_skip_degenerate() {
        // Carboxylic acid: R-C(=O)-OH must NOT generate a degenerate O=C-OH <-> HO-C=O swap
        let mut acoh = ChemMolecule::new();
        acoh.add_atom(ChemAtom::new(1, 6));
        acoh.add_atom(ChemAtom::new(2, 6));
        acoh.add_atom(ChemAtom::new(3, 8));
        acoh.add_atom(ChemAtom::new(4, 8));
        acoh.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        acoh.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        acoh.add_bond(12, 1, 3, 1, BondDisplay::Solid);
        let ac_tauts = enumerate_tautomers(&acoh, 8);
        // Should only contain input + ketene-diol enol from CH3, NOT an O<->O identity swap
        assert!(
            !ac_tauts.iter().any(|(desc, _)| desc == "1,3-Prototropic tautomer"),
            "Must skip degenerate carboxylic O<->O identity swap: {:?}",
            ac_tauts.iter().map(|(d, _)| d).collect::<Vec<_>>()
        );

        // Acetone with explicit H atoms on alpha-carbon (implicit_h == 0) must still shift an explicit H
        let mut ace = ChemMolecule::new();
        let mut c0 = ChemAtom::new(1, 6);
        c0.explicit_num_hydrogens = Some(3);
        ace.add_atom(c0); // CH3 with 3 explicit H
        ace.add_atom(ChemAtom::new(2, 6)); // C=O
        let mut o2 = ChemAtom::new(3, 8);
        o2.explicit_num_hydrogens = Some(0);
        ace.add_atom(o2); // =O
        ace.add_atom(ChemAtom::new(4, 6)); // C(CH3) without H
        ace.atoms[3].explicit_num_hydrogens = Some(0);
        ace.add_atom(ChemAtom::new(5, 1)); // explicit H1
        ace.add_atom(ChemAtom::new(6, 1)); // explicit H2
        ace.add_atom(ChemAtom::new(7, 1)); // explicit H3
        ace.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        ace.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        ace.add_bond(12, 1, 3, 1, BondDisplay::Solid);
        ace.add_bond(13, 0, 4, 1, BondDisplay::Solid);
        ace.add_bond(14, 0, 5, 1, BondDisplay::Solid);
        ace.add_bond(15, 0, 6, 1, BondDisplay::Solid);
        let tauts = enumerate_tautomers(&ace, 6);
        assert_eq!(tauts.len(), 2, "Explicit-H alpha-carbon must produce enol tautomer");
        let enol = &tauts[1].1;
        assert_eq!(enol.atoms[0].explicit_num_hydrogens, Some(2));
        assert_eq!(enol.atoms[2].explicit_num_hydrogens, Some(1));
        assert!(
            enol.bonds.iter().any(|b| (b.begin_atom == 2 && b.end_atom >= 4) || (b.end_atom == 2 && b.begin_atom >= 4)),
            "Explicit H bond must have shifted to oxygen"
        );
    }

    #[test]
    fn test_stereoisomers_2d_multi_wedge_hollow_bold_and_3d_inversion() {
        // 1. 2D chiral CHBrClF with BOTH HollowWedgeBegin (Br) and WedgedHashBegin (H) rooted at C
        let mut m2d = ChemMolecule::new();
        let mut c = ChemAtom::new(1, 6); c.x = 0.0; c.y = 0.0;
        let mut br = ChemAtom::new(2, 35); br.x = 14.0; br.y = 0.0;
        let mut cl = ChemAtom::new(3, 17); cl.x = -7.0; cl.y = 12.0;
        let mut f = ChemAtom::new(4, 9); f.x = -7.0; f.y = -12.0;
        let mut h = ChemAtom::new(5, 1); h.x = 10.0; h.y = -10.0;
        m2d.add_atom(c); m2d.add_atom(br); m2d.add_atom(cl); m2d.add_atom(f); m2d.add_atom(h);
        m2d.add_bond(10, 0, 1, 1, BondDisplay::HollowWedgeBegin);
        m2d.add_bond(11, 0, 2, 1, BondDisplay::Solid);
        m2d.add_bond(12, 0, 3, 1, BondDisplay::Solid);
        m2d.add_bond(13, 0, 4, 1, BondDisplay::WedgedHashBegin);

        let isos_2d = enumerate_stereoisomers(&m2d, 4);
        assert_eq!(isos_2d.len(), 2);
        let c0 = perceive_stereochemistry(&isos_2d[0].1).atom_stereo.get(&0).copied();
        let c1 = perceive_stereochemistry(&isos_2d[1].1).atom_stereo.get(&0).copied();
        assert!(matches!((c0, c1), (Some(2), Some(3)) | (Some(3), Some(2))), "Got ({c0:?}, {c1:?})");
        assert_eq!(isos_2d[1].1.bonds[0].display, BondDisplay::WedgedHashBegin);
        assert_eq!(isos_2d[1].1.bonds[3].display, BondDisplay::WedgeBegin);

        // 2. 2D chiral CHBrClF with Bold stereo bond
        let mut m_bold = m2d.clone();
        m_bold.bonds[0].display = BondDisplay::Bold;
        m_bold.bonds[3].display = BondDisplay::Solid;
        let isos_bold = enumerate_stereoisomers(&m_bold, 4);
        assert_eq!(isos_bold.len(), 2);
        assert_eq!(isos_bold[1].1.bonds[0].display, BondDisplay::Hash);
        let b0 = perceive_stereochemistry(&isos_bold[0].1).atom_stereo.get(&0).copied();
        let b1 = perceive_stereochemistry(&isos_bold[1].1).atom_stereo.get(&0).copied();
        assert!(matches!((b0, b1), (Some(2), Some(3)) | (Some(3), Some(2))), "Got ({b0:?}, {b1:?})");

        // 3. 3D chiral CHBrClF must invert 3D coordinates to genuine opposite R/S
        let mut m3d = ChemMolecule::new();
        m3d.has_3d_coords = true;
        let mut c = ChemAtom::new(1, 6); c.x = 0.0; c.y = 0.0; c.z_coord = 0.0;
        let mut br = ChemAtom::new(2, 35); br.x = 10.0; br.y = 10.0; br.z_coord = 10.0;
        let mut cl = ChemAtom::new(3, 17); cl.x = 10.0; cl.y = -10.0; cl.z_coord = -10.0;
        let mut f = ChemAtom::new(4, 9); f.x = -10.0; f.y = 10.0; f.z_coord = -10.0;
        let mut h = ChemAtom::new(5, 1); h.x = -10.0; h.y = -10.0; h.z_coord = 10.0;
        m3d.add_atom(c); m3d.add_atom(br); m3d.add_atom(cl); m3d.add_atom(f); m3d.add_atom(h);
        m3d.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        m3d.add_bond(11, 0, 2, 1, BondDisplay::Solid);
        m3d.add_bond(12, 0, 3, 1, BondDisplay::Solid);
        m3d.add_bond(13, 0, 4, 1, BondDisplay::Solid);

        let isos_3d = enumerate_stereoisomers(&m3d, 4);
        assert_eq!(isos_3d.len(), 2);
        let r0 = perceive_stereochemistry(&isos_3d[0].1).atom_stereo.get(&0).copied();
        let r1 = perceive_stereochemistry(&isos_3d[1].1).atom_stereo.get(&0).copied();
        assert!(matches!((r0, r1), (Some(2), Some(3)) | (Some(3), Some(2))), "3D inversion failed: ({r0:?}, {r1:?})");
    }

    #[test]
    fn test_resonance_borate_anion_and_electron_push_hydrogen_guard() {
        // Saturated borate anion [BH3-]-CH=CH2 has no lone pair on B and must NOT form B=C
        let mut bor = ChemMolecule::new();
        let mut b = ChemAtom::new(1, 5);
        b.charge = -1;
        bor.add_atom(b);
        bor.add_atom(ChemAtom::new(2, 6));
        bor.add_atom(ChemAtom::new(3, 6));
        bor.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        bor.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        let res = enumerate_resonance_structures(&bor, 6);
        assert!(
            res.iter().all(|c| c.molecule.bonds[0].order == 1),
            "Saturated [BH3-] must not donate a non-existent lone pair into B=C"
        );

        // Pushing electrons along an O-H single bond must be rejected
        let mut oh = ChemMolecule::new();
        oh.add_atom(ChemAtom::new(1, 8));
        oh.add_atom(ChemAtom::new(2, 1));
        oh.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        assert!(apply_electron_push_arrow(&oh, 0, 1).is_err());
    }
}
