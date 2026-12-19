//! Medicinal Chemistry & ADMET Scorecard, PAINS/Brenk Structural Alerts,
//! and High-Resolution Mass Spectrometry (HRMS) Isotope Envelope Simulator.
//!
//! Pure-Rust clean-room implementation using IUPAC `chiralcraft_tables::ISOTOPES`.

use std::collections::BTreeMap;

use crate::{
    compute_analysis_report, estimate_chemical_properties, get_element_isotopes,
    CcAromaticityInfo, CcVal, ChemMolecule,
};

// ============================================================================
// 1. Medicinal Chemistry Scorecard & PAINS / Brenk Structural Alerts
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlertSeverity {
    Warning,
    High,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StructuralAlert {
    pub name: &'static str,
    pub category: &'static str,
    pub severity: AlertSeverity,
    pub atom_indices: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MedChemReport {
    pub mw: f64,
    pub exact_mass: f64,
    pub log_p: f64,
    pub tpsa: f64,
    pub hbd: usize,
    pub hba: usize,
    pub rotatable_bonds: usize,
    pub heavy_atoms: usize,
    pub aromatic_rings: usize,
    pub fsp3: f64,
    pub lipinski_violations: usize,
    pub lipinski_pass: bool,
    pub veber_pass: bool,
    pub ghose_pass: bool,
    pub cns_mpo: f64,
    pub qed: f64,
    pub sa_score: f64,
    pub alerts: Vec<StructuralAlert>,
}

#[inline]
fn is_h_atom(z: i32) -> bool {
    matches!(z, 1 | 225 | 226)
}

#[inline]
fn is_heavy_atom(z: i32) -> bool {
    z > 0 && !is_h_atom(z)
}

/// Counts heavy-atom adjacency and simple ring membership via DFS.
fn build_adj(mol: &ChemMolecule) -> Vec<Vec<(usize, i32)>> {
    let n = mol.atoms.len();
    let mut adj = vec![Vec::new(); n];
    for b in &mol.bonds {
        if b.begin_atom < n && b.end_atom < n {
            adj[b.begin_atom].push((b.end_atom, b.order));
            adj[b.end_atom].push((b.begin_atom, b.order));
        }
    }
    adj
}

fn is_bond_in_ring(mol: &ChemMolecule, adj: &[Vec<(usize, i32)>], u: usize, v: usize) -> bool {
    let n = mol.atoms.len();
    let mut vis = vec![false; n];
    let mut stack = vec![u];
    vis[u] = true;
    while let Some(cur) = stack.pop() {
        for &(nb, _) in &adj[cur] {
            if (cur == u && nb == v) || (cur == v && nb == u) {
                continue;
            }
            if nb == v {
                return true;
            }
            if !vis[nb] {
                vis[nb] = true;
                stack.push(nb);
            }
        }
    }
    false
}

/// Detects PAINS & Brenk reactive/toxicophore functional groups and returns exact atom indices
/// so the canvas can highlight offending motifs live!
pub fn detect_structural_alerts(mol: &ChemMolecule) -> Vec<StructuralAlert> {
    let n = mol.atoms.len();
    let adj = build_adj(mol);
    let val = CcVal::compute(mol);
    let arom = CcAromaticityInfo::perceive(mol);
    let mut alerts = Vec::new();
    let tot_h = |idx: usize| -> usize {
        val.implicit_h_counts.get(idx).copied().unwrap_or(0) as usize
            + adj[idx].iter().filter(|&&(nb, _)| is_h_atom(mol.atoms[nb].z)).count()
    };

    // 1. Nitro / Nitroaromatic (-NO2)
    for i in 0..n {
        if mol.atoms[i].z == 7 {
            let oxy_nbrs: Vec<usize> = adj[i]
                .iter()
                .filter(|&&(nb, _)| {
                    mol.atoms[nb].z == 8
                        && adj[nb].iter().filter(|&&(k, _)| is_heavy_atom(mol.atoms[k].z)).count() == 1
                        && tot_h(nb) == 0
                })
                .map(|&(nb, _)| nb)
                .collect();
            if oxy_nbrs.len() >= 2 {
                let is_arom = adj[i].iter().any(|&(nb, _)| arom.is_atom_aromatic(nb));
                let mut atoms = vec![i];
                atoms.extend(oxy_nbrs);
                alerts.push(StructuralAlert {
                    name: if is_arom { "Nitroaromatic (mutagenicity alert)" } else { "Aliphatic Nitro Group" },
                    category: "Brenk",
                    severity: if is_arom { AlertSeverity::High } else { AlertSeverity::Warning },
                    atom_indices: atoms,
                });
            }
        }
    }

    // 2. Acyl Halide (R-C(=O)-X) & Aldehyde (R-CH=O)
    for i in 0..n {
        if mol.atoms[i].z == 6 {
            let co_oxy = adj[i].iter().find(|&&(nb, ord)| mol.atoms[nb].z == 8 && ord == 2).map(|&(nb, _)| nb);
            if let Some(o_idx) = co_oxy {
                if let Some(&(hal_idx, _)) = adj[i].iter().find(|&&(nb, _)| matches!(mol.atoms[nb].z, 9 | 17 | 35 | 53)) {
                    alerts.push(StructuralAlert {
                        name: "Acyl Halide (highly reactive electrophile)",
                        category: "Brenk",
                        severity: AlertSeverity::High,
                        atom_indices: vec![i, o_idx, hal_idx],
                    });
                } else {
                    let heavy_deg = adj[i].iter().filter(|&&(nb, _)| is_heavy_atom(mol.atoms[nb].z)).count();
                    let imp_h = val.implicit_h_counts.get(i).copied().unwrap_or(0);
                    let exp_h = adj[i].iter().filter(|&&(nb, _)| is_h_atom(mol.atoms[nb].z)).count();
                    let has_single_hetero = adj[i]
                        .iter()
                        .any(|&(nb, ord)| nb != o_idx && ord == 1 && matches!(mol.atoms[nb].z, 7 | 8 | 16));
                    if heavy_deg <= 2 && !has_single_hetero && (imp_h as usize + exp_h) >= 1 {
                        alerts.push(StructuralAlert {
                            name: "Aldehyde (reactive Schiff-base electrophile)",
                            category: "Brenk",
                            severity: AlertSeverity::Warning,
                            atom_indices: vec![i, o_idx],
                        });
                    }
                }
            }
        }
    }

    // 3. Michael Acceptor (C=C-C=O or C=C-C#N)
    for b in &mol.bonds {
        if b.order == 2 && b.begin_atom < n && b.end_atom < n {
            let (u, v) = (b.begin_atom, b.end_atom);
            if mol.atoms[u].z == 6 && mol.atoms[v].z == 6 && !arom.is_atom_aromatic(u) && !arom.is_atom_aromatic(v) {
                for &end in &[u, v] {
                    for &(nb, ord) in &adj[end] {
                        if nb == u || nb == v || ord != 1 || mol.atoms[nb].z != 6 {
                            continue;
                        }
                        if let Some(&(o_idx, _)) = adj[nb].iter().find(|&&(k, ko)| mol.atoms[k].z == 8 && ko == 2) {
                            alerts.push(StructuralAlert {
                                name: "Michael Acceptor (α,β-unsaturated carbonyl)",
                                category: "PAINS",
                                severity: AlertSeverity::High,
                                atom_indices: vec![u, v, nb, o_idx],
                            });
                        } else if let Some(&(n_idx, _)) = adj[nb].iter().find(|&&(k, ko)| mol.atoms[k].z == 7 && ko == 3) {
                            alerts.push(StructuralAlert {
                                name: "Michael Acceptor (α,β-unsaturated nitrile)",
                                category: "PAINS",
                                severity: AlertSeverity::Warning,
                                atom_indices: vec![u, v, nb, n_idx],
                            });
                        }
                    }
                }
            }
        }
    }

    // 4. Epoxide / Aziridine / Strained 3-membered heterocycle
    for i in 0..n {
        if matches!(mol.atoms[i].z, 7 | 8) {
            let nbrs: Vec<usize> = adj[i].iter().map(|&(nb, _)| nb).filter(|&nb| mol.atoms[nb].z == 6).collect();
            'tri: for a in 0..nbrs.len() {
                for b in (a + 1)..nbrs.len() {
                    let (u, v) = (nbrs[a], nbrs[b]);
                    if adj[u].iter().any(|&(k, _)| k == v) {
                        alerts.push(StructuralAlert {
                            name: if mol.atoms[i].z == 8 { "Epoxide (alkylating electrophile)" } else { "Aziridine (alkylating electrophile)" },
                            category: "Brenk",
                            severity: AlertSeverity::High,
                            atom_indices: vec![i, u, v],
                        });
                        break 'tri;
                    }
                }
            }
        }
    }

    // 5. Peroxide (O-O), Hydrazine/Azo (N-N / N=N), Disulfide (S-S)
    for b in &mol.bonds {
        if b.begin_atom >= n || b.end_atom >= n || b.begin_atom == b.end_atom {
            continue;
        }
        let (u, v) = (b.begin_atom, b.end_atom);
        let (zu, zv) = (mol.atoms[u].z, mol.atoms[v].z);
        if zu == 8 && zv == 8 {
            alerts.push(StructuralAlert {
                name: "Peroxide (O–O oxidative instability)",
                category: "Brenk",
                severity: AlertSeverity::High,
                atom_indices: vec![u, v],
            });
        } else if zu == 7 && zv == 7 && !arom.is_atom_aromatic(u) && !arom.is_atom_aromatic(v) {
            alerts.push(StructuralAlert {
                name: if b.order >= 2 { "Azo Group (PAINS / chromophore)" } else { "Hydrazine / Hydrazide (reactive N–N)" },
                category: if b.order >= 2 { "PAINS" } else { "Brenk" },
                severity: AlertSeverity::Warning,
                atom_indices: vec![u, v],
            });
        } else if zu == 16 && zv == 16 {
            alerts.push(StructuralAlert {
                name: "Disulfide (S–S redox-labile alert)",
                category: "Brenk",
                severity: AlertSeverity::Warning,
                atom_indices: vec![u, v],
            });
        }
    }

    // 6. Primary Aniline (Ar-NH2) & Catechol (ortho-dihydroxybenzene)
    let mut arom_oh_carbons: Vec<(usize, usize)> = Vec::new();
    for i in 0..n {
        let z = mol.atoms[i].z;
        let heavy_deg = adj[i].iter().filter(|&&(nb, _)| is_heavy_atom(mol.atoms[nb].z)).count();
        let total_h = tot_h(i);
        if z == 7 && heavy_deg == 1 && total_h >= 2 {
            if let Some(&(nb, _)) = adj[i]
                .iter()
                .find(|&&(k, ord)| ord == 1 && mol.atoms[k].z == 6 && arom.is_atom_aromatic(k))
            {
                alerts.push(StructuralAlert {
                    name: "Primary Aniline (metabolic aniline alert)",
                    category: "Brenk",
                    severity: AlertSeverity::Warning,
                    atom_indices: vec![i, nb],
                });
            }
        } else if z == 8 && heavy_deg == 1 && total_h >= 1 {
            if let Some(&(nb, _)) = adj[i]
                .iter()
                .find(|&&(k, ord)| ord == 1 && mol.atoms[k].z == 6 && arom.is_atom_aromatic(k))
            {
                arom_oh_carbons.push((nb, i));
            }
        } else if z == 16 && heavy_deg == 1 && total_h >= 1 {
            alerts.push(StructuralAlert {
                name: "Free Thiol (-SH redox / covalent alert)",
                category: "Brenk",
                severity: AlertSeverity::Warning,
                atom_indices: vec![i],
            });
        }
    }
    for a in 0..arom_oh_carbons.len() {
        for b in (a + 1)..arom_oh_carbons.len() {
            let (ca, oa) = arom_oh_carbons[a];
            let (cb, ob) = arom_oh_carbons[b];
            if adj[ca].iter().any(|&(k, _)| k == cb) {
                alerts.push(StructuralAlert {
                    name: "Catechol (PAINS redox / metal chelator)",
                    category: "PAINS",
                    severity: AlertSeverity::High,
                    atom_indices: vec![ca, oa, cb, ob],
                });
            }
        }
    }

    // 7. Sulfonyl Halide (-SO2-Cl)
    for i in 0..n {
        if mol.atoms[i].z == 16 {
            let oxys: Vec<usize> = adj[i].iter().filter(|&&(k, o)| mol.atoms[k].z == 8 && o == 2).map(|&(k, _)| k).collect();
            if oxys.len() >= 2 {
                if let Some(&(hal, _)) = adj[i].iter().find(|&&(k, _)| matches!(mol.atoms[k].z, 9 | 17 | 35)) {
                    let mut atoms = vec![i, hal];
                    atoms.extend(oxys);
                    alerts.push(StructuralAlert {
                        name: "Sulfonyl Halide (reactive electrophile)",
                        category: "Brenk",
                        severity: AlertSeverity::High,
                        atom_indices: atoms,
                    });
                }
            }
        }
    }

    alerts
}

/// Estimates the strongest basic nitrogen pKa in `mol` for Pfizer Wager CNS MPO (`d_pka`).
/// Distinguishes guanidines/amidines (~12.5), aliphatic amines (~9.8–10.5), imidazoles (~7.0),
/// pyridines (~5.2), and anilines (~4.6), while excluding amides, sulfonamides, nitro,
/// nitriles, pyrrole-like aromatic nitrogens, and permanently charged quaternary ammoniums.
fn most_basic_pka(
    mol: &ChemMolecule,
    adj: &[Vec<(usize, i32)>],
    val: &CcVal,
    arom: &CcAromaticityInfo,
) -> Option<f64> {
    let n = mol.atoms.len();
    let mut best: Option<f64> = None;
    for i in 0..n {
        let atom = &mol.atoms[i];
        if atom.z != 7 {
            continue;
        }
        let heavy_deg = adj[i].iter().filter(|&&(nb, _)| is_heavy_atom(mol.atoms[nb].z)).count();
        let th = val.implicit_h_counts.get(i).copied().unwrap_or(0) as usize
            + adj[i].iter().filter(|&&(nb, _)| is_h_atom(mol.atoms[nb].z)).count();
        let is_arom = arom.is_atom_aromatic(i);
        let has_double = adj[i].iter().any(|&(_, o)| o == 2);
        let has_triple = adj[i].iter().any(|&(_, o)| o == 3);

        // Exclude nitriles, isonitriles, and permanently quaternized nitrogens
        if has_triple || (atom.charge > 0 && th == 0) || (!is_arom && !has_double && heavy_deg >= 4) {
            continue;
        }
        // Exclude nitro, nitroso, and N-oxide nitrogens
        let is_nitro_like = adj[i].iter().any(|&(nb, ord)| {
            mol.atoms[nb].z == 8
                && (ord >= 2
                    || (mol.atoms[nb].charge < 0
                        && adj[nb]
                            .iter()
                            .filter(|&&(k, _)| is_heavy_atom(mol.atoms[k].z))
                            .count()
                            == 1))
        });
        if is_nitro_like {
            continue;
        }
        // Exclude sulfonamide nitrogens (bonded to S(=O)(=O))
        let is_sulfonamide = adj[i].iter().any(|&(nb, _)| {
            mol.atoms[nb].z == 16
                && adj[nb]
                    .iter()
                    .filter(|&&(o, o_ord)| mol.atoms[o].z == 8 && o_ord == 2)
                    .count()
                    >= 2
        });
        if is_sulfonamide {
            continue;
        }

        let pk: Option<f64> = if is_arom {
            // Pyridine/imidazole-type imine N (:n: or protonated :[nH+]:); exclude pyrrole/indole [nH] & :n(-):
            if heavy_deg == 2 && ((th == 0 && atom.charge == 0) || (th == 1 && atom.charge > 0)) {
                let is_imidazole = adj[i].iter().any(|&(c, _)| {
                    mol.atoms[c].z == 6
                        && arom.is_atom_aromatic(c)
                        && adj[c].iter().any(|&(n2, _)| {
                            n2 != i
                                && mol.atoms[n2].z == 7
                                && arom.is_atom_aromatic(n2)
                                && adj[n2].iter().any(|&(x, _)| {
                                    x != c
                                        && arom.is_atom_aromatic(x)
                                        && adj[x].iter().any(|&(y, _)| {
                                            y != n2
                                                && y != c
                                                && arom.is_atom_aromatic(y)
                                                && adj[y].iter().any(|&(z, _)| z == i)
                                        })
                                })
                        })
                });
                Some(if is_imidazole { 7.0 } else { 5.2 })
            } else {
                None
            }
        } else {
            // Exclude amides / ureas / carbamates / imides (single-bonded to C=O or C=S)
            let is_amide = adj[i].iter().any(|&(nb, ord)| {
                ord == 1
                    && mol.atoms[nb].z == 6
                    && adj[nb]
                        .iter()
                        .any(|&(o, o_ord)| o_ord == 2 && matches!(mol.atoms[o].z, 8 | 16))
            });
            if is_amide {
                None
            } else {
                // Guanidine / amidine: non-aromatic C(=N)-N without C=O/C=S
                let is_guanidine_or_amidine = adj[i].iter().any(|&(c, ord)| {
                    (ord == 1 || ord == 2)
                        && mol.atoms[c].z == 6
                        && !arom.is_atom_aromatic(c)
                        && !adj[c]
                            .iter()
                            .any(|&(o, o_ord)| o_ord == 2 && matches!(mol.atoms[o].z, 8 | 16))
                        && adj[c].iter().any(|&(k, k_ord)| k_ord == 2 && mol.atoms[k].z == 7)
                        && adj[c].iter().filter(|&&(k, _)| mol.atoms[k].z == 7).count() >= 2
                });
                if is_guanidine_or_amidine {
                    Some(12.5)
                } else if has_double {
                    // Simple imine (C=N, excluding oximes =N-OH)
                    let is_imine = adj[i].iter().any(|&(c, ord)| ord == 2 && mol.atoms[c].z == 6)
                        && !adj[i].iter().any(|&(k, _)| mol.atoms[k].z == 8);
                    if is_imine { Some(7.0) } else { None }
                } else if adj[i].iter().any(|&(nb, _)| arom.is_atom_aromatic(nb)) {
                    // Aniline (Ar-NH2 / Ar-NHR / Ar-NR2)
                    Some(4.6)
                } else {
                    // Aliphatic amine: primary/secondary ~10.5, tertiary ~9.8
                    Some(if heavy_deg == 3 { 9.8 } else { 10.5 })
                }
            }
        };

        if let Some(v) = pk {
            best = Some(best.map_or(v, |prev| prev.max(v)));
        }
    }
    best
}

/// Computes full Medicinal Chemistry & ADMET Scorecard (Lipinski, Veber, Ghose, CNS MPO, QED, Fsp³, SA, PAINS).
pub fn compute_medchem_report(mol: &ChemMolecule) -> MedChemReport {
    let rep = compute_analysis_report(mol);
    let props = estimate_chemical_properties(mol);
    let val = CcVal::compute(mol);
    let arom = CcAromaticityInfo::perceive(mol);
    let adj = build_adj(mol);
    let n = mol.atoms.len();

    let heavy_atoms = mol.atoms.iter().filter(|a| is_heavy_atom(a.z)).count();
    let mut hbd = 0usize;
    let mut hba = 0usize;
    let mut total_c = 0usize;
    let mut sp3_c = 0usize;

    for (i, a) in mol.atoms.iter().enumerate() {
        if matches!(a.z, 7 | 8) {
            hba += 1;
            let imp_h = val.implicit_h_counts.get(i).copied().unwrap_or(0).max(0) as usize;
            let exp_h = adj[i].iter().filter(|&&(nb, _)| is_h_atom(mol.atoms[nb].z)).count();
            if imp_h + exp_h > 0 {
                hbd += 1;
            }
        }
        if a.z == 6 {
            total_c += 1;
            let has_mult = adj[i].iter().any(|&(_, ord)| ord >= 2);
            if !has_mult && !arom.is_atom_aromatic(i) {
                sp3_c += 1;
            }
        }
    }

    let mut rotatable_bonds = 0usize;
    for b in &mol.bonds {
        if b.order == 1 && b.begin_atom < n && b.end_atom < n {
            let (u, v) = (b.begin_atom, b.end_atom);
            let du = adj[u].iter().filter(|&&(k, _)| is_heavy_atom(mol.atoms[k].z)).count();
            let dv = adj[v].iter().filter(|&&(k, _)| is_heavy_atom(mol.atoms[k].z)).count();
            if is_heavy_atom(mol.atoms[u].z)
                && is_heavy_atom(mol.atoms[v].z)
                && du > 1
                && dv > 1
                && !is_bond_in_ring(mol, &adj, u, v)
            {
                // Exclude amide C-N bonds from rotatable count
                let is_amide = (mol.atoms[u].z == 6 && mol.atoms[v].z == 7 && adj[u].iter().any(|&(k, o)| mol.atoms[k].z == 8 && o == 2))
                    || (mol.atoms[v].z == 6 && mol.atoms[u].z == 7 && adj[v].iter().any(|&(k, o)| mol.atoms[k].z == 8 && o == 2));
                if !is_amide {
                    rotatable_bonds += 1;
                }
            }
        }
    }

    let arom_atoms = (0..n).filter(|&i| arom.is_atom_aromatic(i)).count();
    let aromatic_rings = if arom_atoms == 0 {
        0
    } else {
        // Exact Euler formula on the aromatic bond subgraph: E_arom - V_arom + C_arom
        let mut arom_adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut e_arom = 0usize;
        for (bi, b) in mol.bonds.iter().enumerate() {
            if arom.is_bond_aromatic(bi) && b.begin_atom < n && b.end_atom < n && b.begin_atom != b.end_atom {
                arom_adj[b.begin_atom].push(b.end_atom);
                arom_adj[b.end_atom].push(b.begin_atom);
                e_arom += 1;
            }
        }
        let mut vis = vec![false; n];
        let mut c_arom = 0usize;
        let mut v_arom = 0usize;
        for i in 0..n {
            if !arom_adj[i].is_empty() {
                v_arom += 1;
                if !vis[i] {
                    c_arom += 1;
                    let mut st = vec![i];
                    vis[i] = true;
                    while let Some(u) = st.pop() {
                        for &v in &arom_adj[u] {
                            if !vis[v] {
                                vis[v] = true;
                                st.push(v);
                            }
                        }
                    }
                }
            }
        }
        (e_arom + c_arom).saturating_sub(v_arom)
    };
    let fsp3 = if total_c > 0 { (sp3_c as f64) / (total_c as f64) } else { 0.0 };

    let mw = rep.mol_weight;
    let log_p = props.log_p;
    let tpsa = props.tpsa;

    let mut lipinski_violations = 0usize;
    if mw > 500.0 { lipinski_violations += 1; }
    if log_p > 5.0 { lipinski_violations += 1; }
    if hbd > 5 { lipinski_violations += 1; }
    if hba > 10 { lipinski_violations += 1; }
    let lipinski_pass = lipinski_violations <= 1;
    let veber_pass = rotatable_bonds <= 10 && tpsa <= 140.0;
    // Ghose (1999) atom-count window counts ALL atoms, hydrogens included.
    let total_atoms = mol.atoms.len() + val.implicit_h_counts.iter().map(|&h| h as usize).sum::<usize>();
    let ghose_pass = (160.0..=480.0).contains(&mw)
        && (-0.4..=5.6).contains(&log_p)
        && (20..=70).contains(&total_atoms)
        && (40.0..=130.0).contains(&props.molar_refractivity);

    // Pfizer Wager CNS MPO (0.0 to 6.0): 6 desirability ramps
    let ramp_down = |x: f64, lo: f64, hi: f64| -> f64 {
        if x <= lo { 1.0 } else if x >= hi { 0.0 } else { (hi - x) / (hi - lo) }
    };
    let d_logp = ramp_down(log_p, 3.0, 5.0);
    let d_logd = ramp_down(log_p - 0.3, 2.0, 4.0);
    let d_mw = ramp_down(mw, 360.0, 500.0);
    let d_tpsa = if tpsa <= 20.0 {
        0.0
    } else if tpsa <= 40.0 {
        (tpsa - 20.0) / 20.0
    } else if tpsa <= 90.0 {
        1.0
    } else {
        ramp_down(tpsa, 90.0, 120.0)
    };
    let d_hbd = ramp_down(hbd as f64, 0.5, 3.5);
    let d_pka = most_basic_pka(mol, &adj, &val, &arom)
        .map(|p| ramp_down(p, 8.0, 10.0))
        .unwrap_or(1.0);
    let cns_mpo = (d_logp + d_logd + d_mw + d_tpsa + d_hbd + d_pka).clamp(0.0, 6.0);

    let alerts = detect_structural_alerts(mol);

    // QED (Quantitative Estimate of Drug-likeness, 0.0..=1.0) smooth desirability score
    let bell = |x: f64, ideal: f64, spread: f64| -> f64 {
        (-((x - ideal) / spread).powi(2)).exp().clamp(0.05, 1.0)
    };
    let q_mw = bell(mw, 330.0, 190.0);
    let q_lp = bell(log_p, 2.5, 2.4);
    let q_psa = bell(tpsa, 65.0, 65.0);
    let q_hbd = bell(hbd as f64, 1.5, 2.8);
    let q_hba = bell(hba as f64, 4.0, 4.5);
    let q_rot = bell(rotatable_bonds as f64, 3.5, 5.0);
    let q_al = (0.65_f64).powi(alerts.len() as i32);
    let qed = (q_mw.powf(0.20)
        * q_lp.powf(0.20)
        * q_psa.powf(0.15)
        * q_hbd.powf(0.15)
        * q_hba.powf(0.10)
        * q_rot.powf(0.10)
        * q_al.powf(0.10))
    .clamp(0.0, 1.0);

    // Synthetic Accessibility (SA) heuristic (1.0 = trivial, 10.0 = very complex)
    let stereo_centers = mol
        .bonds
        .iter()
        .filter(|b| {
            matches!(
                b.display,
                crate::BondDisplay::WedgeBegin
                    | crate::BondDisplay::WedgeEnd
                    | crate::BondDisplay::WedgedHashBegin
                    | crate::BondDisplay::WedgedHashEnd
                    | crate::BondDisplay::HollowWedgeBegin
                    | crate::BondDisplay::HollowWedgeEnd
            )
        })
        .count();
    let heavy_bonds = mol
        .bonds
        .iter()
        .filter(|b| {
            b.begin_atom < n
                && b.end_atom < n
                && b.begin_atom != b.end_atom
                && is_heavy_atom(mol.atoms[b.begin_atom].z)
                && is_heavy_atom(mol.atoms[b.end_atom].z)
        })
        .count();
    let mut vis_h = vec![false; n];
    let mut c_heavy = 0usize;
    for i in 0..n {
        if !is_heavy_atom(mol.atoms[i].z) || vis_h[i] {
            continue;
        }
        c_heavy += 1;
        let mut st = vec![i];
        vis_h[i] = true;
        while let Some(u) = st.pop() {
            for &(v, _) in &adj[u] {
                if is_heavy_atom(mol.atoms[v].z) && !vis_h[v] {
                    vis_h[v] = true;
                    st.push(v);
                }
            }
        }
    }
    let ring_complexity = (heavy_bonds as isize - heavy_atoms as isize + c_heavy as isize).max(0) as f64;
    // Heavy-atom degree only: explicit H/D/T must not inflate complexity vs the implicit-H drawing.
    let bridgehead_like = (0..n)
        .filter(|&i| {
            is_heavy_atom(mol.atoms[i].z)
                && adj[i].iter().filter(|&&(k, _)| is_heavy_atom(mol.atoms[k].z)).count() >= 4
        })
        .count() as f64;
    let sa_score = (1.4
        + (heavy_atoms as f64) * 0.055
        + ring_complexity * 0.42
        + (stereo_centers as f64) * 0.35
        + bridgehead_like * 0.45)
        .clamp(1.0, 10.0);

    MedChemReport {
        mw,
        exact_mass: rep.exact_mass,
        log_p,
        tpsa,
        hbd,
        hba,
        rotatable_bonds,
        heavy_atoms,
        aromatic_rings,
        fsp3,
        lipinski_violations,
        lipinski_pass,
        veber_pass,
        ghose_pass,
        cns_mpo,
        qed,
        sa_score,
        alerts,
    }
}

// ============================================================================
// 2. HRMS Isotope Envelope Simulator & Adduct Calculator
// ============================================================================

#[derive(Debug, Clone, PartialEq)]
pub struct IsotopePeak {
    pub mz: f64,
    pub rel_intensity: f64, // 0.0 ..= 100.0
}

#[derive(Debug, Clone, PartialEq)]
pub struct AdductEntry {
    pub name: &'static str,
    pub charge: i32,
    pub mz: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct HrmsSimulation {
    pub formula: String,
    pub neutral_exact_mass: f64,
    pub selected_adduct: String,
    pub charge: i32,
    pub peaks: Vec<IsotopePeak>,
    pub adducts: Vec<AdductEntry>,
}

impl HrmsSimulation {
    /// Evaluates a smooth HRMS Gaussian profile curve `(mz, intensity 0..100)` at resolving power `r`.
    pub fn simulate_profile(&self, resolving_power: f64, samples: usize) -> Vec<(f64, f64)> {
        if self.peaks.is_empty() || samples < 2 {
            return Vec::new();
        }
        let min_mz = self.peaks.iter().map(|p| p.mz).fold(f64::INFINITY, f64::min) - 0.6;
        let max_mz = self.peaks.iter().map(|p| p.mz).fold(f64::NEG_INFINITY, f64::max) + 0.6;
        let span = (max_mz - min_mz).max(1.0);
        let r = if resolving_power.is_finite() {
            resolving_power.clamp(1_000.0, 250_000.0)
        } else {
            30_000.0
        };
        let mut out = Vec::with_capacity(samples);
        for k in 0..samples {
            let x = min_mz + span * (k as f64) / ((samples - 1) as f64);
            let mut y = 0.0;
            for pk in &self.peaks {
                let fwhm = (pk.mz / r).max(0.015);
                let sigma = fwhm / 2.35482;
                let z = (x - pk.mz) / sigma;
                if z.abs() < 6.0 {
                    y += pk.rel_intensity * (-0.5 * z * z).exp();
                }
            }
            out.push((x, y.min(100.0)));
        }
        out
    }

    /// Computes exact ppm mass error between an observed $m/z$ and the theoretical base/monoisotopic peak.
    pub fn ppm_error(&self, observed_mz: f64) -> Option<f64> {
        let base = self
            .peaks
            .iter()
            .max_by(|a, b| a.rel_intensity.partial_cmp(&b.rel_intensity).unwrap_or(std::cmp::Ordering::Equal))?;
        if base.mz <= 0.0 || !observed_mz.is_finite() {
            return None;
        }
        Some((observed_mz - base.mz) / base.mz * 1_000_000.0)
    }
}

/// Computes standard ESI/MALDI/APCI adduct $m/z$ values for a neutral exact mass `m`.
pub fn compute_adducts(m: f64) -> Vec<AdductEntry> {
    const H_PLUS: f64 = 1.007276466812;
    const NA_PLUS: f64 = 22.989218;
    const K_PLUS: f64 = 38.963158;
    const NH4_PLUS: f64 = 18.033823;
    const ACN_H: f64 = 42.033823;
    const CL_MINUS: f64 = 34.969402;
    const HCOO_MINUS: f64 = 44.998201;
    const ACO_MINUS: f64 = 59.013851;
    vec![
        AdductEntry { name: "[M+H]+", charge: 1, mz: m + H_PLUS },
        AdductEntry { name: "[M+Na]+", charge: 1, mz: m + NA_PLUS },
        AdductEntry { name: "[M+K]+", charge: 1, mz: m + K_PLUS },
        AdductEntry { name: "[M+NH4]+", charge: 1, mz: m + NH4_PLUS },
        AdductEntry { name: "[M+CH3CN+H]+", charge: 1, mz: m + ACN_H },
        AdductEntry { name: "[M+2H]2+", charge: 2, mz: (m + 2.0 * H_PLUS) * 0.5 },
        AdductEntry { name: "[2M+H]+", charge: 1, mz: 2.0 * m + H_PLUS },
        AdductEntry { name: "[2M+Na]+", charge: 1, mz: 2.0 * m + NA_PLUS },
        AdductEntry { name: "[M-H]-", charge: -1, mz: (m - H_PLUS).max(0.0) },
        AdductEntry { name: "[M+Cl]-", charge: -1, mz: m + CL_MINUS },
        AdductEntry { name: "[M+HCOO]-", charge: -1, mz: m + HCOO_MINUS },
        AdductEntry { name: "[M+CH3COO]-", charge: -1, mz: m + ACO_MINUS },
    ]
}

fn convolve_isotopes(dist: Vec<(f64, f64)>, elem_iso: &[(f64, f64)], count: usize) -> Vec<(f64, f64)> {
    let mut cur = dist;
    for _ in 0..count {
        // Group by 0.005 Da mass bin to keep fine structure while staying ultra-fast
        let mut bins: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
        for &(m1, p1) in &cur {
            if p1 < 1e-6 {
                continue;
            }
            for &(m2, p2) in elem_iso {
                let p = p1 * p2;
                if p < 1e-6 {
                    continue;
                }
                let m = m1 + m2;
                let key = (m * 200.0).round() as i64;
                let entry = bins.entry(key).or_insert((0.0, 0.0));
                entry.0 += m * p;
                entry.1 += p;
            }
        }
        let mut next: Vec<(f64, f64)> = bins
            .into_values()
            .filter(|&(_, p)| p > 1e-6)
            .map(|(mp, p)| (mp / p, p))
            .collect();
        // Keep top 48 peaks to guarantee O(1) bounded memory even for huge peptides
        if next.len() > 48 {
            next.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
            next.truncate(48);
            next.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        }
        cur = next;
    }
    cur
}

/// Simulates the exact HRMS isotopic distribution for `mol` under the chosen adduct name (e.g. `"[M+H]+"`).
pub fn simulate_hrms(mol: &ChemMolecule, adduct_name: &str) -> HrmsSimulation {
    const ELECTRON_MASS: f64 = 0.000548579909;
    if mol.atoms.is_empty() {
        return HrmsSimulation {
            formula: String::new(),
            neutral_exact_mass: 0.0,
            selected_adduct: adduct_name.to_string(),
            charge: 1,
            peaks: Vec::new(),
            adducts: Vec::new(),
        };
    }
    let rep = compute_analysis_report(mol);
    let val = CcVal::compute(mol);
    let mut elem_counts: BTreeMap<i32, usize> = BTreeMap::new();
    let mut fixed_mass_offset = 0.0_f64;

    for (i, a) in mol.atoms.iter().enumerate() {
        if (1..=118).contains(&a.z) {
            if a.isotope != 0 {
                let iso_m = crate::get_isotope(a.z, a.isotope)
                    .map(|iso| iso.mass())
                    .unwrap_or_else(|| crate::get_element_exact_mass(a.z).val);
                fixed_mass_offset += iso_m;
            } else {
                *elem_counts.entry(a.z).or_insert(0) += 1;
            }
            let ih = val.implicit_h_counts.get(i).copied().unwrap_or(0) as usize;
            if ih > 0 {
                *elem_counts.entry(1).or_insert(0) += ih;
            }
        } else if a.z == 225 {
            fixed_mass_offset += crate::get_isotope(1, 2).map(|iso| iso.mass()).unwrap_or(2.014101778);
        } else if a.z == 226 {
            fixed_mass_offset += crate::get_isotope(1, 3).map(|iso| iso.mass()).unwrap_or(3.01604928);
        }
    }

    let adducts = compute_adducts(rep.exact_mass);
    let chosen = adducts
        .iter()
        .find(|a| a.name == adduct_name)
        .cloned()
        .unwrap_or(AdductEntry {
            name: "[M+H]+",
            charge: 1,
            mz: rep.exact_mass + 1.007276466812,
        });

    let mult = if chosen.name.starts_with("[2M") { 2 } else { 1 };
    if mult == 2 {
        for v in elem_counts.values_mut() {
            *v *= 2;
        }
        fixed_mass_offset *= 2.0;
    }

    // Add/remove exact adduct atoms so every element (Cl, K, C, N, O, H) contributes true isotopic fine structure & exact mass
    match chosen.name {
        "[M+H]+" | "[2M+H]+" => *elem_counts.entry(1).or_insert(0) += 1,
        "[M+Na]+" | "[2M+Na]+" => *elem_counts.entry(11).or_insert(0) += 1,
        "[M+K]+" => *elem_counts.entry(19).or_insert(0) += 1,
        "[M+NH4]+" => {
            *elem_counts.entry(7).or_insert(0) += 1;
            *elem_counts.entry(1).or_insert(0) += 4;
        }
        "[M+CH3CN+H]+" => {
            *elem_counts.entry(6).or_insert(0) += 2;
            *elem_counts.entry(7).or_insert(0) += 1;
            *elem_counts.entry(1).or_insert(0) += 4;
        }
        "[M+2H]2+" => *elem_counts.entry(1).or_insert(0) += 2,
        "[M-H]-" => {
            if let Some(h) = elem_counts.get_mut(&1) {
                if *h > 0 {
                    *h -= 1;
                } else {
                    fixed_mass_offset -= 1.007825032;
                }
            } else {
                fixed_mass_offset -= 1.007825032;
            }
        }
        "[M+Cl]-" => *elem_counts.entry(17).or_insert(0) += 1,
        "[M+HCOO]-" => {
            *elem_counts.entry(6).or_insert(0) += 1;
            *elem_counts.entry(1).or_insert(0) += 1;
            *elem_counts.entry(8).or_insert(0) += 2;
        }
        "[M+CH3COO]-" => {
            *elem_counts.entry(6).or_insert(0) += 2;
            *elem_counts.entry(1).or_insert(0) += 3;
            *elem_counts.entry(8).or_insert(0) += 2;
        }
        _ => {}
    }

    let electron_adj = -(chosen.charge as f64) * ELECTRON_MASS;
    let mut dist = vec![(fixed_mass_offset + electron_adj, 1.0_f64)];
    for (z, cnt) in elem_counts {
        if cnt == 0 {
            continue;
        }
        let raw_iso: Vec<(f64, f64)> = get_element_isotopes(z)
            .iter()
            .filter(|iso| iso.abundance() > 0.0005)
            .map(|iso| (iso.mass(), iso.abundance()))
            .collect();
        if raw_iso.is_empty() {
            let m = crate::get_element_exact_mass(z).val;
            if m > 0.0 {
                for entry in &mut dist {
                    entry.0 += m * (cnt as f64);
                }
            }
            continue;
        }
        let sum_ab: f64 = raw_iso.iter().map(|&(_, a)| a).sum();
        let norm_iso: Vec<(f64, f64)> = raw_iso.into_iter().map(|(m, a)| (m, a / sum_ab.max(1e-9))).collect();
        let next = convolve_isotopes(dist.clone(), &norm_iso, cnt);
        if !next.is_empty() {
            dist = next;
        }
    }

    let z_abs = chosen.charge.unsigned_abs().max(1) as f64;
    let max_p = dist.iter().map(|&(_, p)| p).fold(0.0_f64, f64::max).max(1e-9);

    let mut peaks: Vec<IsotopePeak> = dist
        .into_iter()
        .map(|(m, p)| IsotopePeak {
            mz: (m / z_abs).max(0.0),
            rel_intensity: (p / max_p) * 100.0,
        })
        .filter(|pk| pk.rel_intensity >= 0.25)
        .collect();
    peaks.sort_by(|a, b| a.mz.partial_cmp(&b.mz).unwrap_or(std::cmp::Ordering::Equal));

    HrmsSimulation {
        formula: rep.formula,
        neutral_exact_mass: rep.exact_mass,
        selected_adduct: chosen.name.to_string(),
        charge: chosen.charge,
        peaks,
        adducts,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondDisplay, ChemAtom};

    fn make_bromobenzene() -> ChemMolecule {
        let mut m = ChemMolecule::new();
        for i in 0..6 {
            m.add_atom(ChemAtom::new((i + 1) as u32, 6));
        }
        m.add_atom(ChemAtom::new(7, 35)); // Br
        for i in 0..6 {
            m.add_bond((10 + i) as u32, i, (i + 1) % 6, if i % 2 == 0 { 2 } else { 1 }, BondDisplay::Solid);
        }
        m.add_bond(20, 0, 6, 1, BondDisplay::Solid);
        m
    }

    #[test]
    fn test_medchem_and_hrms_bromine_doublet() {
        let brb = make_bromobenzene();
        let mc = compute_medchem_report(&brb);
        assert!(mc.lipinski_pass);
        assert!(mc.cns_mpo >= 0.0 && mc.cns_mpo <= 6.0);
        assert!(mc.qed > 0.0 && mc.qed <= 1.0);
        assert!(mc.sa_score >= 1.0 && mc.sa_score <= 10.0);

        // Bromobenzene MUST show the classic ~1:1 M / M+2 bromine isotope doublet!
        let hrms = simulate_hrms(&brb, "[M+H]+");
        assert!(hrms.peaks.len() >= 2);
        let m2 = hrms
            .peaks
            .iter()
            .find(|p| (p.mz - (hrms.peaks[0].mz + 1.998)).abs() < 0.03)
            .expect("Br M+2 isotope peak");
        assert!(m2.rel_intensity > 85.0, "Br M+2 should be ~97%, got {}", m2.rel_intensity);
        assert!(hrms.simulate_profile(30_000.0, 120).len() == 120);
    }

    #[test]
    fn test_pains_brenk_alerts_detect_epoxide_and_nitro() {
        let mut epox = ChemMolecule::new();
        epox.add_atom(ChemAtom::new(1, 6));
        epox.add_atom(ChemAtom::new(2, 6));
        epox.add_atom(ChemAtom::new(3, 8));
        epox.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        epox.add_bond(11, 1, 2, 1, BondDisplay::Solid);
        epox.add_bond(12, 2, 0, 1, BondDisplay::Solid);
        let alerts = detect_structural_alerts(&epox);
        assert!(alerts.iter().any(|a| a.name.contains("Epoxide")));
    }

    #[test]
    fn test_ghose_counts_hydrogens_and_sa_ignores_explicit_h() {
        // Bromobenzene C6H5Br: 7 heavy + 5 H = 12 atoms < 20 -> Ghose fails on atom count.
        let brb = make_bromobenzene();
        assert!(!compute_medchem_report(&brb).ghose_pass);
        // Methane drawn implicit vs explicit: SA must not change.
        let mut ch4 = ChemMolecule::new();
        ch4.add_atom(ChemAtom::new(1, 6));
        let mut ch4h = ch4.clone();
        for k in 0..4 {
            let h = ch4h.add_atom(ChemAtom::new(2 + k, 1));
            ch4h.add_bond(10 + k, 0, h, 1, BondDisplay::Solid);
        }
        let a = compute_medchem_report(&ch4).sa_score;
        let b = compute_medchem_report(&ch4h).sa_score;
        assert!((a - b).abs() < 1e-9, "SA {a} vs {b}");
    }

    #[test]
    fn test_most_basic_pka_and_cns_mpo_excludes_acids_and_nonbasic_n() {
        let make = |atoms: &[i32], bonds: &[(usize, usize, i32)]| {
            let mut m = ChemMolecule::new();
            for (i, &z) in atoms.iter().enumerate() {
                m.add_atom(ChemAtom::new(i as u32 + 1, z));
            }
            for (i, &(a, b, o)) in bonds.iter().enumerate() {
                m.add_bond(i as u32 + 1, a, b, o, BondDisplay::Solid);
            }
            m
        };
        let basic_pka = |m: &ChemMolecule| {
            let adj = build_adj(m);
            let val = CcVal::compute(m);
            let arom = CcAromaticityInfo::perceive(m);
            most_basic_pka(m, &adj, &val, &arom)
        };

        // Phenol (acidic pKa ~9.95, no basic N): most_basic_pka is None -> CNS MPO gets full d_pka = 1.0
        let phenol = make(
            &[6, 6, 6, 6, 6, 6, 8],
            &[(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1), (0, 6, 1)],
        );
        assert_eq!(basic_pka(&phenol), None);
        assert!(compute_medchem_report(&phenol).cns_mpo > 4.5);

        // Glycine (H2N-CH2-COOH): basic amine pKa ~10.5 must NOT be masked by -COOH
        let glycine = make(
            &[7, 6, 6, 8, 8],
            &[(0, 1, 1), (1, 2, 1), (2, 3, 2), (2, 4, 1)],
        );
        assert_eq!(basic_pka(&glycine), Some(10.5));

        // Guanidine (~12.5), pyridine (~5.2), imidazole (~7.0), aniline (~4.6), triethylamine (~9.8)
        let guanidine = make(&[7, 6, 7, 7], &[(0, 1, 1), (1, 2, 2), (1, 3, 1)]);
        assert_eq!(basic_pka(&guanidine), Some(12.5));

        let pyridine = make(
            &[6, 6, 6, 6, 6, 7],
            &[(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1)],
        );
        assert_eq!(basic_pka(&pyridine), Some(5.2));

        let imidazole = make(
            &[6, 6, 7, 6, 7],
            &[(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 0, 1)],
        );
        assert_eq!(basic_pka(&imidazole), Some(7.0));

        let aniline = make(
            &[6, 6, 6, 6, 6, 6, 7],
            &[(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1), (0, 6, 1)],
        );
        assert_eq!(basic_pka(&aniline), Some(4.6));

        let triethylamine = make(&[7, 6, 6, 6], &[(0, 1, 1), (0, 2, 1), (0, 3, 1)]);
        assert_eq!(basic_pka(&triethylamine), Some(9.8));

        // Non-basic N excluded: acetamide, sulfonamide, nitrile, nitro, quaternary ammonium
        let acetamide = make(&[6, 6, 8, 7], &[(0, 1, 1), (1, 2, 2), (1, 3, 1)]);
        assert_eq!(basic_pka(&acetamide), None);

        let sulfonamide = make(&[6, 16, 8, 8, 7], &[(0, 1, 1), (1, 2, 2), (1, 3, 2), (1, 4, 1)]);
        assert_eq!(basic_pka(&sulfonamide), None);

        let nitrile = make(&[6, 6, 7], &[(0, 1, 1), (1, 2, 3)]);
        assert_eq!(basic_pka(&nitrile), None);

        let mut quat = make(&[7, 6, 6, 6, 6], &[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)]);
        quat.atoms[0].charge = 1;
        assert_eq!(basic_pka(&quat), None);
    }

    #[test]
    fn test_alerts_nitrous_acid_catechol_and_disconnected_sa_ring_complexity() {
        let make = |atoms: &[i32], bonds: &[(usize, usize, i32)]| {
            let mut m = ChemMolecule::new();
            for (i, &z) in atoms.iter().enumerate() {
                m.add_atom(ChemAtom::new(i as u32 + 1, z));
            }
            for (i, &(a, b, o)) in bonds.iter().enumerate() {
                m.add_bond(i as u32 + 1, a, b, o, BondDisplay::Solid);
            }
            m
        };

        // Nitrous acid (HO-N=O) must NOT fire Aliphatic Nitro Group
        let hno2 = make(&[8, 7, 8], &[(0, 1, 1), (1, 2, 2)]);
        assert!(
            !detect_structural_alerts(&hno2).iter().any(|a| a.name.contains("Nitro")),
            "HO-N=O must not trigger nitro alert"
        );

        // True catechol (ortho-dihydroxybenzene) fires Catechol; ortho-carbonyl C=O does not
        let catechol = make(
            &[6, 6, 6, 6, 6, 6, 8, 8],
            &[(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1), (0, 6, 1), (1, 7, 1)],
        );
        assert!(detect_structural_alerts(&catechol).iter().any(|a| a.name.contains("Catechol")));

        let mut dione = make(
            &[6, 6, 6, 6, 6, 6, 8, 8],
            &[(0, 1, 1), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1), (0, 6, 2), (1, 7, 2)],
        );
        // Even if the ring bonds were marked aromatic (order 6), C=O (order 2, 0 H) must not fire Catechol
        for b in &mut dione.bonds[..6] {
            b.order = 6;
        }
        assert!(!detect_structural_alerts(&dione).iter().any(|a| a.name.contains("Catechol")));

        // Disconnected counterion (benzene + Na+) must preserve benzene's ring_complexity = 1
        let benzene = make(
            &[6, 6, 6, 6, 6, 6],
            &[(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1)],
        );
        let mut benzene_salt = benzene.clone();
        let mut na = ChemAtom::new(7, 11);
        na.charge = 1;
        benzene_salt.add_atom(na);
        let sa_benz = compute_medchem_report(&benzene).sa_score;
        let sa_salt = compute_medchem_report(&benzene_salt).sa_score;
        assert!(sa_salt > sa_benz, "adding Na+ must not wipe out benzene ring complexity ({sa_salt} vs {sa_benz})");
    }

    #[test]
    fn test_deuterium_tritium_medchem_hbd_rotatable_and_sa() {
        let make = |atoms: &[i32], bonds: &[(usize, usize, i32)]| {
            let mut m = ChemMolecule::new();
            for (i, &z) in atoms.iter().enumerate() {
                m.add_atom(ChemAtom::new(i as u32 + 1, z));
            }
            for (i, &(a, b, o)) in bonds.iter().enumerate() {
                m.add_bond(i as u32 + 1, a, b, o, BondDisplay::Solid);
            }
            m
        };

        // CD3OD: O-D must count as 1 HBD, C-O must NOT be rotatable, heavy_atoms == 2
        let cd3od = make(
            &[6, 8, 225, 225, 225, 225],
            &[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1), (1, 5, 1)],
        );
        let rep_cd3od = compute_medchem_report(&cd3od);
        assert_eq!(rep_cd3od.heavy_atoms, 2);
        assert_eq!(rep_cd3od.hbd, 1, "O-D must count as an H-bond donor");
        assert_eq!(rep_cd3od.rotatable_bonds, 0, "CD3-OD must not be rotatable");

        // CD3-CD3: C-C must NOT be rotatable and SA must match CH3-CH3
        let cd3_cd3 = make(
            &[6, 6, 225, 225, 225, 225, 225, 225],
            &[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1), (1, 5, 1), (1, 6, 1), (1, 7, 1)],
        );
        let ch3_ch3 = make(&[6, 6], &[(0, 1, 1)]);
        let rep_d_eth = compute_medchem_report(&cd3_cd3);
        let rep_h_eth = compute_medchem_report(&ch3_ch3);
        assert_eq!(rep_d_eth.heavy_atoms, 2);
        assert_eq!(rep_d_eth.rotatable_bonds, 0);
        assert!((rep_d_eth.sa_score - rep_h_eth.sa_score).abs() < 1e-9);

        // CD4 and CT4: C bonded to 4 D/T must NOT count as bridgehead_like in SA score
        let cd4 = make(&[6, 225, 225, 225, 225], &[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)]);
        let ct4 = make(&[6, 226, 226, 226, 226], &[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)]);
        let ch4 = make(&[6], &[]);
        let rep_cd4 = compute_medchem_report(&cd4);
        let rep_ct4 = compute_medchem_report(&ct4);
        let rep_ch4 = compute_medchem_report(&ch4);
        assert_eq!(rep_cd4.heavy_atoms, 1);
        assert_eq!(rep_cd4.rotatable_bonds, 0);
        assert!((rep_cd4.sa_score - rep_ch4.sa_score).abs() < 1e-9);
        assert!((rep_ct4.sa_score - rep_ch4.sa_score).abs() < 1e-9);
    }
}
