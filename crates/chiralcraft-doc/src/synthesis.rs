//! Markush R-Group Library Enumerator & SAR Table Generator,
//! Offline Retrosynthetic Disconnection Advisor,
//! and Publication TOC Graphic / Reaction Scheme Composer.

use std::collections::{BTreeMap, VecDeque};

use chiralcraft_chem::{
    compute_analysis_report, compute_medchem_report, BondDisplay, CcAromaticityInfo, CcVal,
    ChemAtom, ChemMolecule, MedChemReport,
};
use chiralcraft_formats::{molecule_to_smiles, molecules_to_sdf, smiles_to_molecule, SdfRecord};

use crate::{
    clean_up_structure_preserving_stereo, CaptionNode, DocumentScene, LabelJustification,
    SceneArrow, SceneGraphic,
};

// ============================================================================
// 1. Markush / R-Group Library Enumerator & SAR Grid
// ============================================================================

#[derive(Debug, Clone)]
pub struct EnumeratedAnalog {
    pub id: String,
    pub r1_label: String,
    pub r2_label: String,
    pub smiles: String,
    pub formula: String,
    pub medchem: MedChemReport,
    pub molecule: ChemMolecule,
}

fn substituent_to_smiles(tok: &str) -> Option<String> {
    let t = tok.trim();
    if t.is_empty() {
        return None;
    }
    let mapped = match t {
        "H" => return Some(String::new()),
        "Me" | "CH3" => "C",
        "Et" | "CH2CH3" => "CC",
        "Pr" | "nPr" => "CCC",
        "iPr" => "C(C)C",
        "Bu" | "nBu" => "CCCC",
        "tBu" => "C(C)(C)C",
        "F" => "F",
        "Cl" => "Cl",
        "Br" => "Br",
        "I" => "I",
        "OH" | "HO" => "O",
        "OMe" | "MeO" => "OC",
        "OEt" | "EtO" => "OCC",
        "OiPr" | "iPrO" => "OC(C)C",
        "OtBu" | "tBuO" => "OC(C)(C)C",
        "OPh" | "PhO" => "Oc1ccccc1",
        "OBn" | "BnO" => "OCc1ccccc1",
        "OAc" | "AcO" => "OC(=O)C",
        "OTf" | "TfO" => "OS(=O)(=O)C(F)(F)F",
        "OMs" | "MsO" => "OS(=O)(=O)C",
        "OTs" | "TsO" => "OS(=O)(=O)c1ccc(C)cc1",
        "CF3" | "F3C" => "C(F)(F)F",
        "CHF2" | "CF2H" => "C(F)F",
        "CCl3" | "Cl3C" => "C(Cl)(Cl)Cl",
        "OCF3" | "F3CO" => "OC(F)(F)F",
        "CN" | "NC" => "C#N",
        "NO2" | "O2N" => "[N+](=O)[O-]",
        "NH2" | "H2N" => "N",
        "NHMe" | "MeHN" => "NC",
        "NHEt" | "EtHN" => "NCC",
        "NMe2" | "Me2N" => "N(C)C",
        "NEt2" | "Et2N" => "N(CC)CC",
        "NHAc" | "AcHN" => "NC(=O)C",
        "NHBoc" | "BocHN" => "NC(=O)OC(C)(C)C",
        "SH" | "HS" => "S",
        "SMe" | "MeS" => "SC",
        "SEt" | "EtS" => "SCC",
        "SPh" | "PhS" => "Sc1ccccc1",
        "Ac" => "C(=O)C",
        "CHO" | "OHC" => "C=O",
        "COOH" | "CO2H" | "HO2C" | "HOOC" => "C(=O)O",
        "CO2Me" | "COOMe" | "MeO2C" => "C(=O)OC",
        "CO2Et" | "COOEt" | "EtO2C" => "C(=O)OCC",
        "CO2tBu" | "COOtBu" | "tBuO2C" => "C(=O)OC(C)(C)C",
        "CONH2" | "H2NOC" => "C(=O)N",
        "SO2Me" | "Ms" => "S(=O)(=O)C",
        "SO2NH2" => "S(=O)(=O)N",
        "SO3H" => "S(=O)(=O)O",
        "CH2OH" => "CO",
        "CH2NH2" => "CN",
        "TMS" | "SiMe3" => "[Si](C)(C)C",
        "Ph" => "c1ccccc1",
        "Bn" => "Cc1ccccc1",
        "Py" | "Pyridyl" => "c1ccncc1",
        "Cy" => "C1CCCCC1",
        "Morph" | "Morpholino" => "N1CCOCC1",
        "Pip" | "Piperidino" => "N1CCCCC1",
        other => other,
    };
    Some(mapped.to_string())
}

fn replace_r_site(mol: &mut ChemMolecule, r_idx: usize, sub_smiles: &str) -> bool {
    if r_idx >= mol.atoms.len() {
        return false;
    }
    if sub_smiles.is_empty() {
        // Replace R with implicit H: remove R atom and its bonds
        mol.bonds.retain(|b| b.begin_atom != r_idx && b.end_atom != r_idx);
        mol.atoms.remove(r_idx);
        for b in &mut mol.bonds {
            if b.begin_atom > r_idx { b.begin_atom -= 1; }
            if b.end_atom > r_idx { b.end_atom -= 1; }
        }
        return true;
    }
    let Ok(sub) = smiles_to_molecule(sub_smiles) else {
        return false;
    };
    if sub.atoms.is_empty() {
        return false;
    }
    // Replace R atom with atom 0 of substituent, then append remaining substituent atoms & bonds
    {
        // R placeholders are often query/unspecified pseudo-atoms; clear every R-specific flag so the
        // substituent's first atom is perceived as a real atom (implicit H, valence) afterwards.
        let (s0, r) = (&sub.atoms[0], &mut mol.atoms[r_idx]);
        r.z = s0.z;
        r.charge = s0.charge;
        r.isotope = s0.isotope;
        r.radical = s0.radical;
        r.valence_override = s0.valence_override;
        r.explicit_num_hydrogens = s0.explicit_num_hydrogens;
        r.is_query = false;
        r.is_unspecified_label = false;
        r.label = None;
    }

    let mut map = vec![0usize; sub.atoms.len()];
    map[0] = r_idx;
    let mut next_aid = mol.atoms.iter().map(|a| a.id).max().unwrap_or(1) + 1;
    let mut next_bid = mol.bonds.iter().map(|b| b.id).max().unwrap_or(100) + 1;
    for si in 1..sub.atoms.len() {
        let mut a = sub.atoms[si].clone();
        a.id = next_aid;
        next_aid += 1;
        a.x = mol.atoms[r_idx].x + (si as f64) * 8.0;
        a.y = mol.atoms[r_idx].y + ((si % 2) as f64) * 6.0;
        map[si] = mol.atoms.len();
        mol.add_atom(a);
    }
    for b in &sub.bonds {
        if b.begin_atom < sub.atoms.len() && b.end_atom < sub.atoms.len() {
            mol.add_bond(next_bid, map[b.begin_atom], map[b.end_atom], b.order, b.display);
            next_bid += 1;
        }
    }
    true
}

fn find_r_atoms(mol: &ChemMolecule, tag: &str) -> Vec<usize> {
    let tag_u = tag.to_ascii_uppercase();
    mol.atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| {
            a.label
                .as_deref()
                .map(|l| {
                    let lu = l.trim().to_ascii_uppercase();
                    lu == tag_u || (tag_u == "R1" && lu == "R")
                })
                .unwrap_or(false)
        })
        .map(|(i, _)| i)
        .collect()
}

/// Enumerates a Markush / R-group library from `scaffold` containing `R1` (or `R`) and optional `R2` labels.
/// If no `R1` atom exists in `scaffold`, attaches `R1` to the last atom automatically so users can enumerate any drawn core!
pub fn enumerate_rgroup_library(
    scaffold: &ChemMolecule,
    r1_csv: &str,
    r2_csv: &str,
    bond_len_pt: f64,
) -> Vec<EnumeratedAnalog> {
    let r1_list: Vec<String> = r1_csv
        .split(|c: char| c == ',' || c == ';' || c == '\n')
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect();
    let r2_list_raw: Vec<String> = r2_csv
        .split(|c: char| c == ',' || c == ';' || c == '\n')
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect();
    if scaffold.atoms.is_empty() || r1_list.is_empty() {
        return Vec::new();
    }

    let mut base = scaffold.clone();
    let has_r1 = !find_r_atoms(&base, "R1").is_empty();
    let has_r2 = !find_r_atoms(&base, "R2").is_empty();
    if !has_r1 {
        // Choose the first atom with an open valence (preferring Carbon with implicit H > 0)
        // so auto-R1 never creates a hypervalent attachment on saturated or terminal atoms.
        let val = CcVal::compute(&base);
        let attach_idx = base
            .atoms
            .iter()
            .enumerate()
            .find(|(i, a)| a.z == 6 && val.implicit_h_counts.get(*i).copied().unwrap_or(0) > 0)
            .or_else(|| {
                base.atoms
                    .iter()
                    .enumerate()
                    .find(|(i, _)| val.implicit_h_counts.get(*i).copied().unwrap_or(0) > 0)
            })
            .map(|(i, _)| i);
        let Some(attach_idx) = attach_idx else {
            return Vec::new();
        };
        let aid = base.atoms.iter().map(|a| a.id).max().unwrap_or(1) + 1;
        let bid = base.bonds.iter().map(|b| b.id).max().unwrap_or(100) + 1;
        let mut r_atom = ChemAtom::new(aid, 6);
        r_atom.x = base.atoms[attach_idx].x + bond_len_pt;
        r_atom.y = base.atoms[attach_idx].y;
        r_atom.label = Some("R1".to_string());
        let ri = base.atoms.len();
        base.add_atom(r_atom);
        base.add_bond(bid, attach_idx, ri, 1, BondDisplay::Solid);
    }

    let r2_iter: Vec<String> = if has_r2 && !r2_list_raw.is_empty() {
        r2_list_raw
    } else {
        vec!["—".to_string()]
    };

    let mut out = Vec::new();
    let mut seq = 1usize;
    for r1 in &r1_list {
        let Some(r1_smi) = substituent_to_smiles(r1) else { continue };
        for r2 in &r2_iter {
            let mut m = base.clone();
            // Replace R2 sites in descending index order first, then R1 sites
            if has_r2 && r2 != "—" {
                let Some(r2_smi) = substituent_to_smiles(r2) else { continue };
                let mut idxs = find_r_atoms(&m, "R2");
                idxs.sort_unstable_by(|a, b| b.cmp(a));
                let mut r2_ok = true;
                for idx in idxs {
                    if !replace_r_site(&mut m, idx, &r2_smi) {
                        r2_ok = false;
                        break;
                    }
                }
                if !r2_ok {
                    continue;
                }
            }
            let mut r1_idxs = find_r_atoms(&m, "R1");
            r1_idxs.sort_unstable_by(|a, b| b.cmp(a));
            let mut r1_ok = !r1_idxs.is_empty();
            for idx in r1_idxs {
                if !replace_r_site(&mut m, idx, &r1_smi) {
                    r1_ok = false;
                    break;
                }
            }
            if !r1_ok {
                continue;
            }
            clean_up_structure_preserving_stereo(&mut m, &[], bond_len_pt);
            let rep = compute_analysis_report(&m);
            let medchem = compute_medchem_report(&m);
            let smiles = molecule_to_smiles(&m);
            out.push(EnumeratedAnalog {
                id: format!("AN-{seq:03}"),
                r1_label: r1.clone(),
                r2_label: r2.clone(),
                smiles,
                formula: rep.formula,
                medchem,
                molecule: m,
            });
            seq += 1;
            if out.len() >= 64 {
                return out;
            }
        }
    }
    out
}

pub fn export_sar_csv(analogs: &[EnumeratedAnalog]) -> String {
    let mut s = String::from("ID,R1,R2,Formula,SMILES,MW,LogP,tPSA,HBD,HBA,Fsp3,CNS_MPO,QED,SA,Lipinski,PAINS_Alerts\n");
    for a in analogs {
        s.push_str(&format!(
            "{},{},{},{},\"{}\",{:.2},{:.2},{:.2},{},{},{:.2},{:.2},{:.2},{:.2},{},{}\n",
            a.id,
            a.r1_label,
            a.r2_label,
            a.formula,
            a.smiles,
            a.medchem.mw,
            a.medchem.log_p,
            a.medchem.tpsa,
            a.medchem.hbd,
            a.medchem.hba,
            a.medchem.fsp3,
            a.medchem.cns_mpo,
            a.medchem.qed,
            a.medchem.sa_score,
            if a.medchem.lipinski_pass { "PASS" } else { "FAIL" },
            a.medchem.alerts.len()
        ));
    }
    s
}

pub fn export_sar_sdf(analogs: &[EnumeratedAnalog]) -> String {
    let recs: Vec<SdfRecord> = analogs
        .iter()
        .map(|a| {
            let mut props = BTreeMap::new();
            props.insert("R1".into(), a.r1_label.clone());
            props.insert("R2".into(), a.r2_label.clone());
            props.insert("MW".into(), format!("{:.2}", a.medchem.mw));
            props.insert("LogP".into(), format!("{:.2}", a.medchem.log_p));
            props.insert("tPSA".into(), format!("{:.2}", a.medchem.tpsa));
            props.insert("CNS_MPO".into(), format!("{:.2}", a.medchem.cns_mpo));
            props.insert("QED".into(), format!("{:.2}", a.medchem.qed));
            props.insert("PAINS_Alerts".into(), a.medchem.alerts.len().to_string());
            SdfRecord {
                title: a.id.clone(),
                molecule: a.molecule.clone(),
                properties: props,
            }
        })
        .collect();
    molecules_to_sdf(&recs)
}

// ============================================================================
// 2. Offline Retrosynthetic Disconnection Advisor
// ============================================================================

#[derive(Debug, Clone)]
pub struct RetrosyntheticHit {
    pub reaction_name: &'static str,
    pub bond_idx: usize,
    pub atom_u: usize,
    pub atom_v: usize,
    pub reagents: &'static str,
    pub score: u8,
    pub synthon_a: ChemMolecule,
    pub synthon_b: ChemMolecule,
    pub synthons_summary: String,
}

fn split_molecule_at_bond(
    mol: &ChemMolecule,
    cut_bi: usize,
    cap_u: Option<(i32, i32)>,
    cap_v: Option<(i32, i32)>,
    bond_len: f64,
) -> Option<(ChemMolecule, ChemMolecule)> {
    let n = mol.atoms.len();
    let bcut = mol.bonds.get(cut_bi)?;
    let (u0, v0) = (bcut.begin_atom, bcut.end_atom);
    if u0 >= n || v0 >= n || u0 == v0 {
        return None;
    }

    // BFS from u0 without traversing cut_bi; if v0 is reachable, bond is in a ring (skip simple 2-piece split)
    let mut adj = vec![Vec::new(); n];
    for (bi, b) in mol.bonds.iter().enumerate() {
        if bi != cut_bi && b.begin_atom < n && b.end_atom < n {
            adj[b.begin_atom].push(b.end_atom);
            adj[b.end_atom].push(b.begin_atom);
        }
    }
    let mut side_a = vec![false; n];
    let mut q = VecDeque::new();
    side_a[u0] = true;
    q.push_back(u0);
    while let Some(cur) = q.pop_front() {
        for &nb in &adj[cur] {
            if !side_a[nb] {
                side_a[nb] = true;
                q.push_back(nb);
            }
        }
    }
    if side_a[v0] {
        return None; // Ring bond; keep acyclic strategic disconnections crisp
    }

    // BFS from v0 separately so disconnected counterions (e.g. [Na+]) are not dumped into synthon_b.
    let mut side_b = vec![false; n];
    side_b[v0] = true;
    q.push_back(v0);
    while let Some(cur) = q.pop_front() {
        for &nb in &adj[cur] {
            if !side_b[nb] {
                side_b[nb] = true;
                q.push_back(nb);
            }
        }
    }

    let max_existing_id = mol
        .atoms
        .iter()
        .map(|a| a.id)
        .chain(mol.bonds.iter().map(|b| b.id))
        .max()
        .unwrap_or(0);

    let build_half = |side: &[bool], attach_orig: usize, other_orig: usize, cap_spec: Option<(i32, i32)>| -> ChemMolecule {
        let mut out = ChemMolecule::new();
        let mut map = vec![usize::MAX; n];
        for (i, a) in mol.atoms.iter().enumerate() {
            if side[i] {
                map[i] = out.atoms.len();
                out.add_atom(a.clone());
            }
        }
        let mut next_bid = max_existing_id.saturating_add(1).max(1);
        for (bi, b) in mol.bonds.iter().enumerate() {
            if bi == cut_bi || b.begin_atom >= n || b.end_atom >= n {
                continue;
            }
            if side[b.begin_atom] && side[b.end_atom] {
                out.add_bond(next_bid, map[b.begin_atom], map[b.end_atom], b.order, b.display);
                next_bid = next_bid.saturating_add(1);
            }
        }
        if let Some((cz, cap_order)) = cap_spec {
            let att = map[attach_orig];
            if att < out.atoms.len() {
                let mut alloc_id = || {
                    let id = next_bid;
                    next_bid = next_bid.saturating_add(1);
                    id
                };
                let mut ca = ChemAtom::new(alloc_id(), cz);
                // Place cap atom along the severed bond vector (toward `other_orig`) so it never collides with existing substituents
                let dx = mol.atoms[other_orig].x - mol.atoms[attach_orig].x;
                let dy = mol.atoms[other_orig].y - mol.atoms[attach_orig].y;
                let d = dx.hypot(dy);
                let (ux, uy) = if d > 1e-6 { (dx / d, dy / d) } else { (1.0, 0.0) };
                ca.x = out.atoms[att].x + bond_len * ux;
                ca.y = out.atoms[att].y + bond_len * uy;
                let ci = out.atoms.len();
                out.add_atom(ca);
                out.add_bond(alloc_id(), att, ci, cap_order, BondDisplay::Solid);
                if cz == 5 {
                    // Explicit boronic acid -B(OH)2 atoms so formula is C6H7BO2 and valence is valid!
                    let bx = out.atoms[ci].x;
                    let by = out.atoms[ci].y;
                    let ang0 = uy.atan2(ux);
                    for d_ang in [std::f64::consts::FRAC_PI_3, -std::f64::consts::FRAC_PI_3] {
                        let mut oh = ChemAtom::new(alloc_id(), 8);
                        oh.x = bx + bond_len * (ang0 + d_ang).cos();
                        oh.y = by + bond_len * (ang0 + d_ang).sin();
                        let oi = out.add_atom(oh);
                        out.add_bond(alloc_id(), ci, oi, 1, BondDisplay::Solid);
                    }
                }
            }
        }
        clean_up_structure_preserving_stereo(&mut out, &[], bond_len);
        out
    };

    let ma = build_half(&side_a, u0, v0, cap_u);
    let mb = build_half(&side_b, v0, u0, cap_v);
    if ma.atoms.is_empty() || mb.atoms.is_empty() {
        return None;
    }
    Some((ma, mb))
}

/// Suggests classic strategic retrosynthetic disconnections for `mol` (Amide, Ester, Suzuki,
/// Buchwald-Hartwig, Sulfonamide, Williamson Ether, Reductive Amination, Friedel-Crafts, Wittig).
pub fn suggest_disconnections(mol: &ChemMolecule, bond_len: f64) -> Vec<RetrosyntheticHit> {
    let n = mol.atoms.len();
    let arom = CcAromaticityInfo::perceive(mol);
    let mut adj = vec![Vec::new(); n];
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.begin_atom < n && b.end_atom < n && b.begin_atom != b.end_atom {
            adj[b.begin_atom].push((b.end_atom, bi, b.order));
            adj[b.end_atom].push((b.begin_atom, bi, b.order));
        }
    }
    let has_carbonyl = |idx: usize| -> bool {
        mol.atoms[idx].z == 6 && adj[idx].iter().any(|&(k, _, o)| mol.atoms[k].z == 8 && o == 2)
    };
    let has_sulfonyl = |idx: usize| -> bool {
        mol.atoms[idx].z == 16
            && adj[idx].iter().filter(|&&(k, _, o)| mol.atoms[k].z == 8 && o == 2).count() >= 2
    };
    let heavy_deg = |idx: usize| -> usize {
        adj[idx].iter().filter(|&&(k, _, _)| mol.atoms[k].z > 1).count()
    };
    // Sum of bond orders to heavy neighbours (only used on non-aromatic atoms).
    let heavy_valence = |idx: usize| -> i32 {
        adj[idx]
            .iter()
            .filter(|&&(k, _, _)| mol.atoms[k].z > 1)
            .map(|&(_, _, o)| o.max(1))
            .sum()
    };

    // Neutral amine nitrogen guard: rejects nitro, nitroso, azo, azide, imine, amide,
    // sulfonamide, and quaternary ammonium nitrogens.
    let is_neutral_amine_n = |idx: usize| -> bool {
        let a = &mol.atoms[idx];
        a.z == 7
            && a.charge == 0
            && heavy_valence(idx) <= 3
            && !adj[idx].iter().any(|&(k, _, o)| {
                o >= 2 || has_carbonyl(k) || has_sulfonyl(k)
            })
    };
    // True ether oxygen guard: rejects alcohols, esters, and sulfonate esters.
    let is_true_ether_o = |idx: usize| -> bool {
        mol.atoms[idx].z == 8
            && mol.atoms[idx].charge == 0
            && heavy_deg(idx) >= 2
            && !adj[idx].iter().any(|&(k, _, _)| has_carbonyl(k) || has_sulfonyl(k))
    };

    let mut hits = Vec::new();
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.begin_atom >= n || b.end_atom >= n || b.begin_atom == b.end_atom {
            continue;
        }
        let (u, v) = (b.begin_atom, b.end_atom);
        let (zu, zv) = (mol.atoms[u].z, mol.atoms[v].z);

        let rule: Option<(&'static str, &'static str, u8, Option<(i32, i32)>, Option<(i32, i32)>)> = if b.order == 1 {
            if has_carbonyl(u) && zv == 7 {
                Some(("Amide Coupling (HATU / EDC)", "HATU, DIPEA, DMF, rt", 98, Some((8, 1)), None))
            } else if has_carbonyl(v) && zu == 7 {
                Some(("Amide Coupling (HATU / EDC)", "HATU, DIPEA, DMF, rt", 98, None, Some((8, 1))))
            } else if has_carbonyl(u) && zv == 8 && heavy_deg(v) >= 2 {
                // Ester O must carry a second heavy atom; C(=O)-OH is a free acid, not an ester.
                Some(("Esterification (EDC / DMAP)", "EDC·HCl, DMAP, DCM, rt", 94, Some((8, 1)), None))
            } else if has_carbonyl(v) && zu == 8 && heavy_deg(u) >= 2 {
                Some(("Esterification (EDC / DMAP)", "EDC·HCl, DMAP, DCM, rt", 94, None, Some((8, 1))))
            } else if has_sulfonyl(u) && zv == 7 {
                Some(("Sulfonamide Coupling", "Et3N or Pyridine, DCM, 0 °C → rt", 95, Some((17, 1)), None))
            } else if has_sulfonyl(v) && zu == 7 {
                Some(("Sulfonamide Coupling", "Et3N or Pyridine, DCM, 0 °C → rt", 95, None, Some((17, 1))))
            } else if zu == 6 && zv == 6 && arom.is_atom_aromatic(u) && arom.is_atom_aromatic(v) {
                Some(("Suzuki–Miyaura Biaryl Cross-Coupling", "Pd(PPh3)4 (5 mol%), K2CO3, THF/H2O, 80 °C", 96, Some((35, 1)), Some((5, 1))))
            } else if zu == 6 && arom.is_atom_aromatic(u) && is_neutral_amine_n(v) && !has_carbonyl(u) {
                Some(("Buchwald–Hartwig C–N Amination", "Pd2(dba)3, BrettPhos, NaOtBu, dioxane, 100 °C", 90, Some((35, 1)), None))
            } else if zv == 6 && arom.is_atom_aromatic(v) && is_neutral_amine_n(u) && !has_carbonyl(v) {
                Some(("Buchwald–Hartwig C–N Amination", "Pd2(dba)3, BrettPhos, NaOtBu, dioxane, 100 °C", 90, None, Some((35, 1))))
            } else if is_true_ether_o(u) && zv == 6 && !has_carbonyl(v) && !arom.is_atom_aromatic(v) {
                // Only true ethers (O with two heavy neighbours and no carbonyl/sulfonyl neighbor).
                Some(("Williamson Ether Synthesis", "NaH or K2CO3, DMF, 60 °C", 85, None, Some((35, 1))))
            } else if is_true_ether_o(v) && zu == 6 && !has_carbonyl(u) && !arom.is_atom_aromatic(u) {
                Some(("Williamson Ether Synthesis", "NaH or K2CO3, DMF, 60 °C", 85, Some((35, 1)), None))
            } else if is_neutral_amine_n(u) && zv == 6 && !has_carbonyl(v) && !arom.is_atom_aromatic(v) && heavy_valence(v) <= 3 {
                // After cutting C–N the carbon gains C=O (2 valences): remaining heavy valence must be ≤ 2.
                Some(("Reductive Amination", "NaBH(OAc)3, AcOH, DCE, rt", 82, None, Some((8, 2))))
            } else if is_neutral_amine_n(v) && zu == 6 && !has_carbonyl(u) && !arom.is_atom_aromatic(u) && heavy_valence(u) <= 3 {
                Some(("Reductive Amination", "NaBH(OAc)3, AcOH, DCE, rt", 82, Some((8, 2)), None))
            } else if has_carbonyl(u) && zv == 6 && arom.is_atom_aromatic(v) {
                Some(("Friedel–Crafts Acylation", "AlCl3, DCM, 0 °C → rt", 80, Some((17, 1)), None))
            } else if has_carbonyl(v) && zu == 6 && arom.is_atom_aromatic(u) {
                Some(("Friedel–Crafts Acylation", "AlCl3, DCM, 0 °C → rt", 80, None, Some((17, 1))))
            } else {
                None
            }
        } else if b.order == 2 && zu == 6 && zv == 6 && !arom.is_atom_aromatic(u) && !arom.is_atom_aromatic(v) {
            Some(("Wittig Olefination / Cross-Metathesis", "Grubbs II (3 mol%), DCM, 40 °C  or  Ph3P=CHR", 78, Some((8, 2)), Some((8, 2))))
        } else {
            None
        };

        if let Some((name, reagents, score, cap_u, cap_v)) = rule {
            if let Some((sa, sb)) = split_molecule_at_bond(mol, bi, cap_u, cap_v, bond_len) {
                let fa = compute_analysis_report(&sa).formula;
                let fb = compute_analysis_report(&sb).formula;
                hits.push(RetrosyntheticHit {
                    reaction_name: name,
                    bond_idx: bi,
                    atom_u: u,
                    atom_v: v,
                    reagents,
                    score,
                    synthon_a: sa,
                    synthon_b: sb,
                    synthons_summary: format!("{fa}  +  {fb}"),
                });
            }
        }
    }
    hits.sort_by(|a, b| b.score.cmp(&a.score));
    hits
}

/// Stamps `Target  ⇒  Synthon A  +  Synthon B` with suggested forward conditions onto `scene`.
pub fn stamp_retrosynthesis_scheme(
    scene: &mut DocumentScene,
    next_id: &mut u32,
    target: &ChemMolecule,
    hit: &RetrosyntheticHit,
    origin_x: f64,
    origin_y: f64,
) {
    let shift_center = |m: &mut ChemMolecule, cx: f64, cy: f64| {
        if m.atoms.is_empty() { return; }
        let (mut x1, mut y1, mut x2, mut y2) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for a in &m.atoms {
            x1 = x1.min(a.x); y1 = y1.min(a.y); x2 = x2.max(a.x); y2 = y2.max(a.y);
        }
        let dx = cx - 0.5 * (x1 + x2);
        let dy = cy - 0.5 * (y1 + y2);
        for a in &mut m.atoms {
            a.x += dx;
            a.y += dy;
        }
    };

    let bbox_w = |m: &ChemMolecule| -> f64 {
        if m.atoms.is_empty() {
            return 28.0;
        }
        let mut x1 = f64::INFINITY;
        let mut x2 = f64::NEG_INFINITY;
        for a in &m.atoms {
            x1 = x1.min(a.x);
            x2 = x2.max(a.x);
        }
        (x2 - x1).max(20.0) + 18.0
    };

    let mut t = target.clone();
    let mut sa = hit.synthon_a.clone();
    let mut sb = hit.synthon_b.clone();
    let tw = bbox_w(&t);
    let saw = bbox_w(&sa);
    let sbw = bbox_w(&sb);
    let label_chars = hit.reaction_name.chars().count().max(hit.reagents.chars().count());
    let arrow_span = ((label_chars as f64) * 5.2 + 16.0).clamp(62.0, 155.0);

    let t_cx = origin_x;
    let arrow_tail = t_cx + tw * 0.5 + 16.0;
    let arrow_head = arrow_tail + arrow_span;
    let arrow_mid = 0.5 * (arrow_tail + arrow_head);
    let sa_cx = arrow_head + 18.0 + saw * 0.5;
    let plus_x = sa_cx + saw * 0.5 + 18.0;
    let sb_cx = plus_x + 18.0 + sbw * 0.5;

    shift_center(&mut t, t_cx, origin_y);
    shift_center(&mut sa, sa_cx, origin_y);
    shift_center(&mut sb, sb_cx, origin_y);

    let reassign_ids = |m: &mut ChemMolecule, nid: &mut u32| {
        for a in &mut m.atoms {
            a.id = *nid;
            *nid = nid.saturating_add(1);
        }
        for b in &mut m.bonds {
            b.id = *nid;
            *nid = nid.saturating_add(1);
        }
    };
    reassign_ids(&mut t, next_id);
    reassign_ids(&mut sa, next_id);
    reassign_ids(&mut sb, next_id);

    scene.molecules.push(t);
    scene.molecules.push(sa);
    scene.molecules.push(sb);

    let aid = *next_id; *next_id += 1;
    scene.arrows.push(SceneArrow {
        id: aid,
        tail: (arrow_tail, origin_y),
        head: (arrow_head, origin_y),
        arrowhead_head: "Retrosynthetic".to_string(),
        arrowhead_tail: None,
        no_go: None,
        dipole: false,
    });
    let cid_plus = *next_id; *next_id += 1;
    scene.captions.push(CaptionNode {
        id: cid_plus,
        text: "+".to_string(),
        x: plus_x,
        y: origin_y,
        element: None,
        generic_nickname: None,
        warning: None,
        justification: LabelJustification::Center,
    });
    let cid_top = *next_id; *next_id += 1;
    scene.captions.push(CaptionNode {
        id: cid_top,
        text: hit.reaction_name.to_string(),
        x: arrow_mid,
        y: origin_y - 20.0,
        element: None,
        generic_nickname: None,
        warning: None,
        justification: LabelJustification::Center,
    });
    let cid_bot = *next_id; *next_id += 1;
    scene.captions.push(CaptionNode {
        id: cid_bot,
        text: hit.reagents.to_string(),
        x: arrow_mid,
        y: origin_y + 20.0,
        element: None,
        generic_nickname: None,
        warning: None,
        justification: LabelJustification::Center,
    });
}

// ============================================================================
// 3. Publication TOC Graphic Presets, Arrow Condition Stamper & Serpentine Wrapper
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TocPreset {
    pub name: &'static str,
    pub width_cm: f64,
    pub height_cm: f64,
}

impl TocPreset {
    pub fn presets() -> &'static [TocPreset] {
        &[
            TocPreset { name: "ACS / JACS TOC (8.25 × 4.45 cm)", width_cm: 8.25, height_cm: 4.45 },
            TocPreset { name: "Nature Research (9.0 × 9.0 cm)", width_cm: 9.0, height_cm: 9.0 },
            TocPreset { name: "RSC TOC (8.0 × 4.0 cm)", width_cm: 8.0, height_cm: 4.0 },
            TocPreset { name: "Angewandte Chemie (11.0 × 4.0 cm)", width_cm: 11.0, height_cm: 4.0 },
            TocPreset { name: "Widescreen Slide 16:9 (16.0 × 9.0 cm)", width_cm: 16.0, height_cm: 9.0 },
        ]
    }

    pub fn size_pt(&self) -> (f64, f64) {
        (self.width_cm * 28.3465, self.height_cm * 28.3465)
    }
}

/// Inserts an exact journal-dimensioned TOC Graphic frame onto `scene` and returns its `(x1, y1, x2, y2)` bbox.
pub fn insert_toc_frame(
    scene: &mut DocumentScene,
    next_id: &mut u32,
    preset: TocPreset,
    origin_x: f64,
    origin_y: f64,
) -> (f64, f64, f64, f64) {
    let (w, h) = preset.size_pt();
    let bbox = (origin_x, origin_y, origin_x + w, origin_y + h);
    let gid = *next_id; *next_id += 1;
    scene.graphics.push(SceneGraphic {
        id: gid,
        graphic_type: "Rectangle".to_string(),
        sub_type: Some("Plain".to_string()),
        bbox,
    });
    let cid = *next_id; *next_id += 1;
    scene.captions.push(CaptionNode {
        id: cid,
        text: preset.name.to_string(),
        x: origin_x + 4.0,
        y: origin_y - 10.0,
        element: None,
        generic_nickname: None,
        warning: None,
        justification: LabelJustification::Left,
    });
    bbox
}

/// Returns how many molecules have atoms extending outside `toc_bbox`.
pub fn count_molecules_overflowing_frame(scene: &DocumentScene, bbox: (f64, f64, f64, f64)) -> usize {
    let (x1, y1, x2, y2) = bbox;
    scene
        .molecules
        .iter()
        .filter(|m| {
            m.atoms
                .iter()
                .any(|a| a.x < x1 || a.x > x2 || a.y < y1 || a.y > y2)
        })
        .count()
}

/// Stamps clean, centered above-arrow (reagents) and below-arrow (solvent, temp, time, yield) captions.
pub fn stamp_arrow_conditions(
    scene: &mut DocumentScene,
    next_id: &mut u32,
    arrow_idx: usize,
    above_text: &str,
    below_text: &str,
) -> bool {
    let Some(arr) = scene.arrows.get(arrow_idx).cloned() else {
        return false;
    };
    let mx = 0.5 * (arr.tail.0 + arr.head.0);
    let my = 0.5 * (arr.tail.1 + arr.head.1);
    if !above_text.trim().is_empty() {
        let cid = *next_id; *next_id += 1;
        scene.captions.push(CaptionNode {
            id: cid,
            text: above_text.trim().to_string(),
            x: mx,
            y: my - 13.0,
            element: None,
            generic_nickname: None,
            warning: None,
            justification: LabelJustification::Center,
        });
    }
    if !below_text.trim().is_empty() {
        let cid = *next_id; *next_id += 1;
        scene.captions.push(CaptionNode {
            id: cid,
            text: below_text.trim().to_string(),
            x: mx,
            y: my + 14.0,
            element: None,
            generic_nickname: None,
            warning: None,
            justification: LabelJustification::Center,
        });
    }
    true
}

/// Wraps all molecules in `scene` into a tidy multi-row publication reaction scheme (`per_row` steps per row)
/// with auto-generated connecting reaction arrows!
pub fn wrap_serpentine_reaction_scheme(
    scene: &mut DocumentScene,
    next_id: &mut u32,
    per_row: usize,
) -> usize {
    let n = scene.molecules.len();
    if n < 2 {
        return 0;
    }
    let cols = per_row.max(2);
    let mut max_w = 0.0_f64;
    let mut max_h = 0.0_f64;
    for m in &scene.molecules {
        if m.atoms.is_empty() {
            continue;
        }
        let (mut x1, mut y1, mut x2, mut y2) =
            (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for a in &m.atoms {
            x1 = x1.min(a.x);
            y1 = y1.min(a.y);
            x2 = x2.max(a.x);
            y2 = y2.max(a.y);
        }
        max_w = max_w.max(x2 - x1);
        max_h = max_h.max(y2 - y1);
    }
    let col_step = (max_w + 76.0).max(148.0);
    let row_step = (max_h + 62.0).max(115.0);
    let start_x = (max_w * 0.5 + 45.0).max(95.0);
    let start_y = (max_h * 0.5 + 45.0).max(110.0);

    let mut centers = Vec::with_capacity(n);
    for i in 0..n {
        let row = i / cols;
        let col_in_row = i % cols;
        // Serpentine: even rows left-to-right, odd rows right-to-left!
        let col = if row % 2 == 0 { col_in_row } else { (cols - 1).saturating_sub(col_in_row) };
        let tx = start_x + (col as f64) * col_step;
        let ty = start_y + (row as f64) * row_step;
        let mut shift: Option<(f64, f64)> = None;
        if !scene.molecules[i].atoms.is_empty() {
            let m = &mut scene.molecules[i];
            let (mut x1, mut y1, mut x2, mut y2) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
            for a in &m.atoms {
                x1 = x1.min(a.x); y1 = y1.min(a.y); x2 = x2.max(a.x); y2 = y2.max(a.y);
            }
            let dx = tx - 0.5 * (x1 + x2);
            let dy = ty - 0.5 * (y1 + y2);
            for a in &mut m.atoms {
                a.x += dx;
                a.y += dy;
            }
            shift = Some((dx, dy));
            let r = 0.5 * (x2 - x1).hypot(y2 - y1).max(24.0);
            centers.push((tx, ty, r));
        } else {
            centers.push((tx, ty, 20.0));
        }
        if let Some((dx, dy)) = shift {
            for c in &mut scene.aromatic_circles {
                if c.molecule_idx == Some(i) {
                    c.center_x += dx;
                    c.center_y += dy;
                }
            }
        }
    }

    scene.arrows.clear();
    for k in 0..(centers.len() - 1) {
        let (x1, y1, r1) = centers[k];
        let (x2, y2, r2) = centers[k + 1];
        let dvx = x2 - x1;
        let dvy = y2 - y1;
        let dist = dvx.hypot(dvy).max(1.0);
        let ux = dvx / dist;
        let uy = dvy / dist;
        let p1 = (r1 + 8.0).min(dist * 0.35);
        let p2 = (r2 + 8.0).min(dist * 0.35);
        let aid = *next_id; *next_id += 1;
        scene.arrows.push(SceneArrow {
            id: aid,
            tail: (x1 + ux * p1, y1 + uy * p1),
            head: (x2 - ux * p2, y2 - uy * p2),
            arrowhead_head: "Full".to_string(),
            arrowhead_tail: None,
            no_go: None,
            dipole: false,
        });
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_markush_retrosynthesis_and_toc_tools() {
        // 1. Markush R-group enumeration on benzoic scaffold
        let mut core = smiles_to_molecule("c1ccccc1C").unwrap();
        core.atoms[6].label = Some("R1".to_string());
        let analogs = enumerate_rgroup_library(&core, "H, Me, F, OMe, CF3", "", 14.40);
        assert_eq!(analogs.len(), 5);
        let csv = export_sar_csv(&analogs);
        assert!(csv.contains("CNS_MPO") && csv.contains("AN-005"));
        let sdf = export_sar_sdf(&analogs);
        assert!(sdf.contains("$$$$"));

        // 2. Retrosynthesis advisor detects Amide Coupling on acetanilide (CC(=O)Nc1ccccc1)
        let acetanilide = smiles_to_molecule("CC(=O)Nc1ccccc1").unwrap();
        let hits = suggest_disconnections(&acetanilide, 14.40);
        assert!(
            hits.iter().any(|h| h.reaction_name.contains("Amide")),
            "Expected Amide disconnection for acetanilide, got: {:?}",
            hits.iter().map(|h| h.reaction_name).collect::<Vec<_>>()
        );

        // 3. TOC Frame + Serpentine scheme wrapper
        let mut scene = DocumentScene::default();
        let mut nid = 100u32;
        let bbox = insert_toc_frame(&mut scene, &mut nid, TocPreset::presets()[0], 20.0, 20.0);
        assert_eq!(scene.graphics.len(), 1);
        assert!((bbox.2 - bbox.0 - 8.25 * 28.3465).abs() < 0.1);
        for _ in 0..4 {
            scene.molecules.push(smiles_to_molecule("c1ccccc1").unwrap());
        }
        assert_eq!(wrap_serpentine_reaction_scheme(&mut scene, &mut nid, 2), 4);
        assert_eq!(scene.arrows.len(), 3);
    }

    #[test]
    fn test_no_bogus_ester_williamson_or_overvalent_reductive_amination() {
        // Free acid / alcohol must not be "disconnected" as ester or ether.
        let acid = smiles_to_molecule("CCC(=O)O").unwrap();
        assert!(!suggest_disconnections(&acid, 14.4).iter().any(|h| h.reaction_name.contains("Ester")));
        let alcohol = smiles_to_molecule("CCCO").unwrap();
        assert!(!suggest_disconnections(&alcohol, 14.4).iter().any(|h| h.reaction_name.contains("Williamson")));
        // Real ester / ether still found.
        let ester = smiles_to_molecule("CC(=O)OCC").unwrap();
        assert!(suggest_disconnections(&ester, 14.4).iter().any(|h| h.reaction_name.contains("Ester")));
        let ether = smiles_to_molecule("CCOCC").unwrap();
        assert!(suggest_disconnections(&ether, 14.4).iter().any(|h| h.reaction_name.contains("Williamson")));
        // Enamine vinyl carbon: C=C + C + N; adding C=O would give a 5-valent carbon.
        let enamine = smiles_to_molecule("CC(=C)N(C)C").unwrap();
        let hits = suggest_disconnections(&enamine, 14.4);
        assert!(!hits.iter().any(|h| h.reaction_name.contains("Reductive") && (h.atom_u == 1 || h.atom_v == 1)));
    }

    #[test]
    fn test_rgroup_replacement_clears_query_flags() {
        let mut core = smiles_to_molecule("c1ccccc1C").unwrap();
        core.atoms[6].label = Some("R1".to_string());
        core.atoms[6].is_query = true;
        core.atoms[6].is_unspecified_label = true;
        core.atoms[6].explicit_num_hydrogens = Some(0);
        let analogs = enumerate_rgroup_library(&core, "Me", "", 14.4);
        assert_eq!(analogs.len(), 1);
        let a = &analogs[0].molecule.atoms[6];
        assert!(!a.is_query && !a.is_unspecified_label && a.label.is_none());
        assert_eq!(a.explicit_num_hydrogens, None);
    }

    #[test]
    fn test_markush_skips_invalid_substituent_and_picks_open_valence_auto_r1() {
        let mut core = smiles_to_molecule("c1ccccc1C").unwrap();
        core.atoms[6].label = Some("R1".to_string());
        let analogs = enumerate_rgroup_library(&core, "OBn, ???INVALID, CO2Et, OTf", "", 14.4);
        assert_eq!(analogs.len(), 3, "invalid substituent token must be skipped");
        assert!(analogs.iter().all(|a| !a.r1_label.contains("INVALID")));

        // Scaffold whose atom 0 is a fully substituted CF3 carbon (0 implicit H); auto-R1 must pick an aromatic CH.
        let cf3_benzene = smiles_to_molecule("C(F)(F)(F)c1ccccc1").unwrap();
        let auto_analogs = enumerate_rgroup_library(&cf3_benzene, "Me", "", 14.4);
        assert_eq!(auto_analogs.len(), 1);
        let val = CcVal::compute(&auto_analogs[0].molecule);
        assert_eq!(val.sbo[0], 4, "auto-R1 must not attach to saturated CF3 carbon atom 0");
        assert!(
            (0..auto_analogs[0].molecule.atoms.len()).all(|i| val.sbo[i] <= val.expected_valence[i]),
            "auto-R1 must not create any overvalent atom"
        );
    }

    #[test]
    fn test_disconnection_guards_nitro_quaternary_and_ester_sulfonate() {
        let nitrobenzene = smiles_to_molecule("[O-][N+](=O)c1ccccc1").unwrap();
        assert!(
            !suggest_disconnections(&nitrobenzene, 14.4)
                .iter()
                .any(|h| h.reaction_name.contains("Buchwald")),
            "nitrobenzene must not match Buchwald-Hartwig"
        );
        let nitromethane = smiles_to_molecule("C[N+](=O)[O-]").unwrap();
        assert!(
            !suggest_disconnections(&nitromethane, 14.4)
                .iter()
                .any(|h| h.reaction_name.contains("Reductive")),
            "nitromethane must not match Reductive Amination"
        );
        let quat = smiles_to_molecule("C[N+](C)(C)C").unwrap();
        assert!(
            !suggest_disconnections(&quat, 14.4)
                .iter()
                .any(|h| h.reaction_name.contains("Reductive")),
            "quaternary ammonium must not match Reductive Amination"
        );
        let ethyl_acetate = smiles_to_molecule("CC(=O)OCC").unwrap();
        assert!(
            !suggest_disconnections(&ethyl_acetate, 14.4)
                .iter()
                .any(|h| h.reaction_name.contains("Williamson")),
            "ester C-O must not match Williamson Ether Synthesis"
        );
        let ethyl_mesylate = smiles_to_molecule("CS(=O)(=O)OCC").unwrap();
        assert!(
            !suggest_disconnections(&ethyl_mesylate, 14.4)
                .iter()
                .any(|h| h.reaction_name.contains("Williamson")),
            "sulfonate ester C-O must not match Williamson Ether Synthesis"
        );
    }

    #[test]
    fn test_retrosynthesis_salt_exclusion_and_unique_stamped_ids() {
        let salt = smiles_to_molecule("CC(=O)Nc1ccccc1.[Na+]").unwrap();
        let hits = suggest_disconnections(&salt, 14.4);
        let amide = hits
            .iter()
            .find(|h| h.reaction_name.contains("Amide"))
            .expect("amide hit on salt");
        assert!(
            !amide.synthon_a.atoms.iter().any(|a| a.z == 11)
                && !amide.synthon_b.atoms.iter().any(|a| a.z == 11),
            "disconnected Na+ counterion must not be dumped into either synthon"
        );

        let mut scene = DocumentScene::default();
        let mut nid = 1000u32;
        stamp_retrosynthesis_scheme(&mut scene, &mut nid, &salt, amide, 100.0, 100.0);
        let mut ids = std::collections::HashSet::new();
        for m in &scene.molecules {
            for a in &m.atoms {
                assert!(ids.insert(a.id), "duplicate atom id {}", a.id);
            }
            for b in &m.bonds {
                assert!(ids.insert(b.id), "duplicate bond id {}", b.id);
            }
        }
        for arr in &scene.arrows {
            assert!(ids.insert(arr.id), "duplicate arrow id {}", arr.id);
        }
        for cap in &scene.captions {
            assert!(ids.insert(cap.id), "duplicate caption id {}", cap.id);
        }
    }
}
