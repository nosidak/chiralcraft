//! Organometallic & Coordination Chemistry Engine (18-Electron Rule / Green CBC)
//! and Polymer / Materials Repeat-Unit Calculator + BigSMILES Generator.

use crate::{get_element, BondDisplay, CcAromaticityInfo, CcVal, ChemMolecule};

// ============================================================================
// 1. Organometallic & Coordination Chemistry (18-Electron Rule & Green CBC)
// ============================================================================

#[derive(Debug, Clone, PartialEq)]
pub struct MetalComplexReport {
    pub metal_atom_idx: usize,
    pub metal_symbol: String,
    pub group_number: i32,
    pub oxidation_state: i32,
    pub d_electrons: i32,
    pub ligand_electrons: i32,
    pub total_valence_electrons: i32,
    pub coordination_number: usize,
    pub x_ligands: usize,
    pub l_ligands: usize,
    pub predicted_geometry: &'static str,
    pub rule_status: &'static str,
    pub ligand_details: Vec<String>,
}

/// Returns IUPAC d-block group number (`3..=12`) if `z` is a transition metal.
pub fn transition_metal_group(z: i32) -> Option<i32> {
    match z {
        21..=30 => Some(z - 18), // Sc(3) .. Zn(12)
        39..=48 => Some(z - 36), // Y(3) .. Cd(12)
        57 => Some(3),           // La
        72..=80 => Some(z - 68), // Hf(4) .. Hg(12)
        _ => None,
    }
}

/// Analyzes every transition metal center in `mol` using Green's Covalent Bond Classification (L/X)
/// to report formal oxidation state, d^n count, 18e- / 16e- electron count, and coordination geometry.
pub fn analyze_organometallic_complexes(mol: &ChemMolecule) -> Vec<MetalComplexReport> {
    let n = mol.atoms.len();
    let val = CcVal::compute(mol);
    let mut adj: Vec<Vec<(usize, i32, BondDisplay)>> = vec![Vec::new(); n];
    for b in &mol.bonds {
        if b.begin_atom < n && b.end_atom < n {
            adj[b.begin_atom].push((b.end_atom, b.order, b.display));
            adj[b.end_atom].push((b.begin_atom, b.order, b.display));
        }
    }

    let mut reports = Vec::new();
    for (mi, atom) in mol.atoms.iter().enumerate() {
        let Some(group) = transition_metal_group(atom.z) else {
            continue;
        };
        let sym = get_element(atom.z).map(|e| e.symbol).unwrap_or("M").to_string();
        let mut x_cnt = 0usize;
        let mut l_cnt = 0usize;
        let mut extra_e = 0i32;
        let mut details = Vec::new();

        // Multi-hapto ligands drawn explicitly (e.g. η5-Cp as five M–C bonds, η2-alkene as two):
        // mutually bonded unlabeled carbons on the metal form one η^k ligand (L_{k/2} or L_{(k-1)/2}X).
        let hapto_cand: Vec<usize> = {
            let mut v: Vec<usize> = adj[mi]
                .iter()
                .filter(|&&(k, o, d)| {
                    mol.atoms[k].z == 6 && mol.atoms[k].label.is_none() && o == 1 && d != BondDisplay::Dative
                })
                .map(|&(k, _, _)| k)
                .collect();
            v.sort_unstable();
            v.dedup();
            v
        };
        let mut in_hapto = vec![false; n];
        let mut hapto_ligands = 0usize;
        let mut seen = vec![false; n];
        for &s in &hapto_cand {
            if seen[s] {
                continue;
            }
            let mut comp = vec![s];
            seen[s] = true;
            let mut q = 0;
            while q < comp.len() {
                let u = comp[q];
                q += 1;
                for &(w, _, _) in &adj[u] {
                    if !seen[w] && hapto_cand.binary_search(&w).is_ok() {
                        seen[w] = true;
                        comp.push(w);
                    }
                }
            }
            let k = comp.len();
            if k >= 2 {
                hapto_ligands += 1;
                for &c in &comp {
                    in_hapto[c] = true;
                }
                l_cnt += k / 2;
                x_cnt += k % 2;
                let kind = if k % 2 == 1 { format!("L{}X", k / 2) } else { format!("L{}", k / 2) };
                details.push(format!("η{k}-C{k} ({kind}, {}e-)", 2 * (k / 2) + 2 * (k % 2)));
            }
        }

        for &(lig, order, disp) in &adj[mi] {
            if in_hapto[lig] {
                continue;
            }
            let la = &mol.atoms[lig];
            let lsym = la
                .label
                .as_deref()
                .unwrap_or_else(|| get_element(la.z).map(|e| e.symbol).unwrap_or("L"));
            let l_deg = adj[lig].len();
            let lbl_low = lsym.to_ascii_lowercase();

            // Check multi-hapto label hints (Cp, Cp*, COD, bpy, phen)
            if lbl_low == "cp" || lbl_low == "cp*" || lbl_low.contains("η5") {
                // η5-Cp is L2X (6e- donor, +1 oxidation state)
                l_cnt += 2;
                x_cnt += 1;
                details.push(format!("{lsym} (η5, L2X, 6e-)"));
                continue;
            }
            if lbl_low == "cod" || lbl_low == "nbd" || lbl_low == "bpy" || lbl_low == "dppe" || lbl_low == "dppf" {
                l_cnt += 2;
                details.push(format!("{lsym} (κ2/η4 bidentate, L2, 4e-)"));
                continue;
            }

            if disp == BondDisplay::Dative || order == 5 {
                l_cnt += 1;
                details.push(format!("{lsym} (dative L-type, 2e-)"));
            } else if transition_metal_group(la.z).is_some() {
                // Metal-metal bond (single/double/triple/quadruple) contributes `order` e- to each metal
                let mm = order.clamp(1, 4);
                extra_e += mm;
                details.push(format!("M–{lsym} (metal-metal bond order {mm}, {mm}e-)"));
            } else if order == 2 {
                // Fischer/Schrock carbene or oxo/imido: M=O / M=S (deg 1) or M=NR (deg <= 2) -> X2 (4e-), M=CR2 -> L (2e-)
                if (matches!(la.z, 8 | 16) && l_deg == 1) || (la.z == 7 && l_deg <= 2) {
                    x_cnt += 2;
                    details.push(format!("={lsym} (X2 oxo/imido, 4e-)"));
                } else {
                    l_cnt += 1;
                    details.push(format!("={lsym} (carbene L-type, 2e-)"));
                }
            } else if order >= 3 {
                x_cnt += 3;
                details.push(format!("≡{lsym} (X3 carbyne/nitrido, 6e-)"));
            } else {
                // Single bond Green CBC (Covalent Bond Classification) rules:
                // - Halogens (F, Cl, Br, I), H, alkyl/aryl C (excluding CO), alkoxide/hydroxide O,
                //   thiolate S, and amido/phosphido N/P (-NR2, -PR2, -NHR) -> X-type.
                // - Carbonyl C=O, nitrile/imine/pyridine N (bond order >= 2 to non-metal),
                //   neutral pnictogen donors (N/P with total coordination l_deg + imp_h >= 4, e.g.
                //   M-PR3, M-NR3, M-NH3, M-NH2R, M-NHR2, or unspecified shorthand M-N/M-P with charge == 0),
                //   neutral chalcogen donors (O/S with sbo + imp_h >= 3, e.g. M-OR2, M-OH2, M-[OH2],
                //   M-O=CR2, or shorthand M-O/M-S on dicationic+ metal with charge >= 2) -> L-type.
                let imp_h = val.implicit_h(lig) as usize;
                let is_co = la.z == 6 && l_deg == 2 && adj[lig].iter().any(|&(k, o, _)| mol.atoms[k].z == 8 && o >= 2);
                let is_nitrile_or_imine_n = la.z == 7
                    && adj[lig].iter().any(|&(k, o, _)| k != mi && o >= 2);
                let is_pnictogen_l = matches!(la.z, 7 | 15)
                    && (l_deg + imp_h >= 4
                        || (l_deg == 1 && la.charge == 0 && la.explicit_num_hydrogens.is_none()));
                let is_chalcogen_l = matches!(la.z, 8 | 16)
                    && ((val.sbo[lig].max(0) as usize) + imp_h >= 3
                        || (l_deg == 1
                            && la.charge == 0
                            && la.explicit_num_hydrogens.is_none()
                            && atom.charge >= 2));
                let is_l = is_co
                    || is_nitrile_or_imine_n
                    || is_pnictogen_l
                    || is_chalcogen_l
                    || lbl_low == "co"
                    || lbl_low.starts_with("pph")
                    || lbl_low.starts_with("pme")
                    || lbl_low.starts_with("pcy")
                    || lbl_low == "nh3"
                    || lbl_low == "h2o"
                    || lbl_low == "py"
                    || lbl_low == "thf"
                    || lbl_low == "mecn";
                if is_l {
                    l_cnt += 1;
                    details.push(format!("{lsym} (L-type neutral, 2e-)"));
                } else {
                    x_cnt += 1;
                    details.push(format!("{lsym} (X-type anionic, 2e-)"));
                }
            }
        }

        let ox = atom.charge + (x_cnt as i32);
        let d_elec = (group - ox).max(0);
        // Neutral method: total valence e- = group - charge + x_cnt + 2*l_cnt + extra_e (never fabricates e- if ox > group)
        let lig_e = 2 * ((x_cnt + l_cnt) as i32) + extra_e;
        let total_e = (group - atom.charge + (x_cnt as i32) + 2 * (l_cnt as i32) + extra_e).max(0);
        let cn = adj[mi].iter().filter(|&&(k, _, _)| !in_hapto[k]).count() + hapto_ligands;

        let geometry = match cn {
            0 => "Unbound Metal Atom",
            1 => "Monocoordinate",
            2 => "Linear (d¹⁰ / 14e- typical)",
            3 => "Trigonal Planar",
            4 => {
                if d_elec == 8 && matches!(atom.z, 45 | 46 | 77 | 78 | 79 | 28) {
                    "Square Planar (d⁸ 16e- classic)"
                } else {
                    "Tetrahedral"
                }
            }
            5 => "Trigonal Bipyramidal / Square Pyramidal",
            6 => "Octahedral",
            _ => "High-Coordination Polyhedron",
        };

        let status = if total_e == 18 {
            "18e- Closed-Shell (Saturated)"
        } else if total_e == 16 && d_elec == 8 {
            "16e- Square-Planar Stable (d⁸)"
        } else if total_e < 18 {
            "Coordinatively Unsaturated (<18e-)"
        } else {
            "Hypervalent / >18e- Complex"
        };

        reports.push(MetalComplexReport {
            metal_atom_idx: mi,
            metal_symbol: sym,
            group_number: group,
            oxidation_state: ox,
            d_electrons: d_elec,
            ligand_electrons: lig_e,
            total_valence_electrons: total_e,
            coordination_number: cn,
            x_ligands: x_cnt,
            l_ligands: l_cnt,
            predicted_geometry: geometry,
            rule_status: status,
            ligand_details: details,
        });
    }
    reports
}

// ============================================================================
// 2. Polymer & Materials Repeat-Unit Calculator + BigSMILES
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CopolymerTopology {
    Homopolymer,
    Random,
    Block,
    Alternating,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PolymerReport {
    pub repeat_formula: String,
    pub repeat_mw: f64,
    pub effective_unit_mw: f64,
    pub end_group_mw: f64,
    pub dp: f64,
    pub mn: f64,
    pub mw: f64,
    pub pdi: f64,
    pub weight_frac_a: f64,
    pub big_smiles: String,
}

/// Computes polymer number-average ($M_n$), weight-average ($M_w$), copolymer weight fraction,
/// and standard **BigSMILES** notation from the drawn repeat unit.
pub fn compute_polymer_metrics(
    repeat_unit: &ChemMolecule,
    repeat_smiles: &str,
    dp: f64,
    pdi: f64,
    end_group_mw: f64,
    comonomer_mw: f64,
    mol_frac_a: f64,
    topology: CopolymerTopology,
) -> PolymerReport {
    let n = repeat_unit.atoms.len();
    let arom = CcAromaticityInfo::perceive(repeat_unit);
    let has_polymerizable_vinyl = repeat_unit.bonds.iter().any(|b| {
        b.order == 2
            && b.begin_atom < n
            && b.end_atom < n
            && repeat_unit.atoms[b.begin_atom].z == 6
            && repeat_unit.atoms[b.end_atom].z == 6
            && !arom.is_atom_aromatic(b.begin_atom)
            && !arom.is_atom_aromatic(b.end_atom)
    });
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for b in &repeat_unit.bonds {
        if b.begin_atom < n && b.end_atom < n && b.begin_atom != b.end_atom {
            adj[b.begin_atom].push(b.end_atom);
            adj[b.end_atom].push(b.begin_atom);
        }
    }
    let has_strained_ring = repeat_unit.bonds.iter().any(|b| {
        if b.begin_atom >= n || b.end_atom >= n || b.begin_atom == b.end_atom {
            return false;
        }
        let (u, v) = (b.begin_atom, b.end_atom);
        for &w in &adj[u] {
            if w == v {
                continue;
            }
            if adj[w].contains(&v) {
                return true; // 3-membered ring (epoxide, aziridine, cyclopropane)
            }
            for &x in &adj[w] {
                if x != u && x != v && adj[x].contains(&v) {
                    return true; // 4-membered ring (oxetane, beta-lactone, cyclobutane)
                }
            }
        }
        false
    });

    let val = CcVal::compute(repeat_unit);
    let h_count: usize = repeat_unit
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| {
            let exp = usize::from(a.z == 1 && a.isotope == 0);
            let imp = if a.z > 0 { val.implicit_h(i) as usize } else { 0 };
            exp + imp
        })
        .sum();

    let mut fp = repeat_unit.compute_formula_properties();
    // Subtract 2 H only when converting a saturated alkane/fragment into a divalent repeat unit
    // (addition monomers with vinyl C=C and strained 3/4-membered ROP cycles already match repeat-unit mass).
    if !has_polymerizable_vinyl && !has_strained_ring && h_count >= 2 {
        fp.increment_atom(1, 0, -2.0);
    }
    let repeat_formula = fp.get_formula();
    let ru_mw = fp.get_molecular_weight().max(12.0);
    // Guard against NaN / Inf inputs so derived polymer metrics are always finite.
    let fa = if mol_frac_a.is_finite() { mol_frac_a.clamp(0.01, 1.0) } else { 1.0 };
    let fb = 1.0 - fa;
    let comon_mw = if comonomer_mw.is_finite() { comonomer_mw.max(12.0) } else { 42.08 };
    let eff_mw = match topology {
        CopolymerTopology::Homopolymer => ru_mw,
        CopolymerTopology::Alternating => 0.5 * ru_mw + 0.5 * comon_mw,
        CopolymerTopology::Random | CopolymerTopology::Block => fa * ru_mw + fb * comon_mw,
    };
    let w_a = match topology {
        CopolymerTopology::Homopolymer => 1.0,
        CopolymerTopology::Alternating => ru_mw / (ru_mw + comon_mw),
        CopolymerTopology::Random | CopolymerTopology::Block => (fa * ru_mw) / eff_mw.max(1e-6),
    };
    let dp_c = if dp.is_finite() { dp.clamp(1.0, 1e9) } else { 1.0 };
    let pdi_c = if pdi.is_finite() { pdi.clamp(1.0, 100.0) } else { 1.0 };
    let eg_mw = if end_group_mw.is_finite() { end_group_mw.clamp(0.0, 1e9) } else { 0.0 };
    let mn = dp_c * eff_mw + eg_mw;
    let mw = mn * pdi_c;

    let clean_smi = if repeat_smiles.trim().is_empty() { "CC" } else { repeat_smiles.trim() };
    let big_smiles = match topology {
        CopolymerTopology::Homopolymer => format!("{{[$]{clean_smi}[$]}}"),
        CopolymerTopology::Random => format!("{{[$]{clean_smi}[$],[$]CC(C)[$]}}"),
        CopolymerTopology::Block => format!("{{[][$]{clean_smi}[$][<]}}{{[>][$]CC(C)[$][]}}"),
        CopolymerTopology::Alternating => format!("{{[<]{clean_smi}[<],[>]CC(C)[>]}}"),
    };

    PolymerReport {
        repeat_formula,
        repeat_mw: ru_mw,
        effective_unit_mw: eff_mw,
        end_group_mw: eg_mw,
        dp: dp_c,
        mn,
        mw,
        pdi: pdi_c,
        weight_frac_a: w_a,
        big_smiles,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ChemAtom;

    #[test]
    fn test_cisplatin_16e_square_planar_and_polymer_metrics() {
        // Cisplatin: cis-[Pt(NH3)2Cl2] -> Pt(II), d8, 16e-, Square Planar!
        let mut cis = ChemMolecule::new();
        cis.add_atom(ChemAtom::new(1, 78)); // Pt (group 10)
        cis.add_atom(ChemAtom::new(2, 17)); // Cl (X)
        cis.add_atom(ChemAtom::new(3, 17)); // Cl (X)
        let mut n1 = ChemAtom::new(4, 7); n1.label = Some("NH3".into());
        let mut n2 = ChemAtom::new(5, 7); n2.label = Some("NH3".into());
        cis.add_atom(n1);
        cis.add_atom(n2);
        cis.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        cis.add_bond(11, 0, 2, 1, BondDisplay::Solid);
        cis.add_bond(12, 0, 3, 1, BondDisplay::Dative);
        cis.add_bond(13, 0, 4, 1, BondDisplay::Dative);

        let reps = analyze_organometallic_complexes(&cis);
        assert_eq!(reps.len(), 1);
        assert_eq!(reps[0].oxidation_state, 2);
        assert_eq!(reps[0].d_electrons, 8);
        assert_eq!(reps[0].total_valence_electrons, 16);
        assert!(reps[0].predicted_geometry.contains("Square Planar"));

        // Polyethylene repeat unit (-CH2-CH2-)
        let mut pe = ChemMolecule::new();
        pe.add_atom(ChemAtom::new(1, 6));
        pe.add_atom(ChemAtom::new(2, 6));
        pe.add_bond(10, 0, 1, 1, BondDisplay::Solid);
        let poly = compute_polymer_metrics(&pe, "CC", 100.0, 1.15, 2.02, 104.15, 1.0, CopolymerTopology::Homopolymer);
        assert!((poly.repeat_mw - 28.05).abs() < 0.2);
        assert!((poly.mn - 2807.0).abs() < 20.0);
        assert!(poly.big_smiles.contains("{[$]CC[$]}"));
        let nan = compute_polymer_metrics(&pe, "CC", 100.0, 1.0, 0.0, 50.0, f64::NAN, CopolymerTopology::Random);
        assert!(nan.mn.is_finite());
    }

    #[test]
    fn test_ferrocene_explicit_eta5_bonds() {
        let mut m = ChemMolecule::new();
        m.add_atom(ChemAtom::new(1, 26)); // Fe
        for ring in 0..2 {
            let base = m.atoms.len();
            for j in 0..5 {
                m.add_atom(ChemAtom::new((base + j + 1) as u32, 6));
            }
            for j in 0..5 {
                let o = if j % 2 == 0 && j < 4 { 2 } else { 1 };
                m.add_bond((100 + ring * 10 + j) as u32, base + j, base + (j + 1) % 5, o, BondDisplay::Solid);
                m.add_bond((200 + ring * 10 + j) as u32, 0, base + j, 1, BondDisplay::Solid);
            }
        }
        let r = &analyze_organometallic_complexes(&m)[0];
        assert_eq!(r.oxidation_state, 2);
        assert_eq!(r.d_electrons, 6);
        assert_eq!(r.total_valence_electrons, 18);
        assert_eq!(r.coordination_number, 2);
    }

    #[test]
    fn test_green_cbc_amido_phosphine_aqua_and_cisplatin_solid_bonds() {
        // 1. Ti(NMe2)4: four amido -NMe2 ligands (l_deg=3, imp_h=0) are X-type -> Ti(IV), d0, 8e-
        let mut ti = ChemMolecule::new();
        ti.add_atom(ChemAtom::new(1, 22)); // Ti (group 4)
        let mut bid = 10u32;
        for _ in 0..4 {
            let n_idx = ti.add_atom(ChemAtom::new(ti.atoms.len() as u32 + 1, 7));
            let c1 = ti.add_atom(ChemAtom::new(ti.atoms.len() as u32 + 1, 6));
            let c2 = ti.add_atom(ChemAtom::new(ti.atoms.len() as u32 + 1, 6));
            ti.add_bond(bid, 0, n_idx, 1, BondDisplay::Solid); bid += 1;
            ti.add_bond(bid, n_idx, c1, 1, BondDisplay::Solid); bid += 1;
            ti.add_bond(bid, n_idx, c2, 1, BondDisplay::Solid); bid += 1;
        }
        let r_ti = &analyze_organometallic_complexes(&ti)[0];
        assert_eq!(r_ti.x_ligands, 4);
        assert_eq!(r_ti.l_ligands, 0);
        assert_eq!(r_ti.oxidation_state, 4);
        assert_eq!(r_ti.d_electrons, 0);
        assert_eq!(r_ti.total_valence_electrons, 8);

        // 2. Pd(PMe3)4 with solid bonds: four phosphines (l_deg=4) are L-type -> Pd(0), d10, 18e-
        let mut pd = ChemMolecule::new();
        pd.add_atom(ChemAtom::new(1, 46)); // Pd (group 10)
        for _ in 0..4 {
            let p_idx = pd.add_atom(ChemAtom::new(pd.atoms.len() as u32 + 1, 15));
            pd.add_bond(bid, 0, p_idx, 1, BondDisplay::Solid); bid += 1;
            for _ in 0..3 {
                let c = pd.add_atom(ChemAtom::new(pd.atoms.len() as u32 + 1, 6));
                pd.add_bond(bid, p_idx, c, 1, BondDisplay::Solid); bid += 1;
            }
        }
        let r_pd = &analyze_organometallic_complexes(&pd)[0];
        assert_eq!(r_pd.x_ligands, 0);
        assert_eq!(r_pd.l_ligands, 4);
        assert_eq!(r_pd.oxidation_state, 0);
        assert_eq!(r_pd.total_valence_electrons, 18);

        // 3. Cisplatin drawn with solid single bonds [Pt](Cl)(Cl)(N)N -> Pt(II), d8, 16e-
        let mut cis_solid = ChemMolecule::new();
        cis_solid.add_atom(ChemAtom::new(1, 78));
        cis_solid.add_atom(ChemAtom::new(2, 17));
        cis_solid.add_atom(ChemAtom::new(3, 17));
        cis_solid.add_atom(ChemAtom::new(4, 7));
        cis_solid.add_atom(ChemAtom::new(5, 7));
        cis_solid.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        cis_solid.add_bond(2, 0, 2, 1, BondDisplay::Solid);
        cis_solid.add_bond(3, 0, 3, 1, BondDisplay::Solid);
        cis_solid.add_bond(4, 0, 4, 1, BondDisplay::Solid);
        let r_cis = &analyze_organometallic_complexes(&cis_solid)[0];
        assert_eq!(r_cis.x_ligands, 2);
        assert_eq!(r_cis.l_ligands, 2);
        assert_eq!(r_cis.oxidation_state, 2);
        assert_eq!(r_cis.total_valence_electrons, 16);

        // 4. [Fe(H2O)6]2+ shorthand ([Fe+2](O)6) -> 6 L-type aqua, Fe(II), d6, 18e-
        let mut fe_aq = ChemMolecule::new();
        let mut fe = ChemAtom::new(1, 26);
        fe.charge = 2;
        fe_aq.add_atom(fe);
        for k in 0..6 {
            let o = fe_aq.add_atom(ChemAtom::new(k + 2, 8));
            fe_aq.add_bond(k + 10, 0, o, 1, BondDisplay::Solid);
        }
        let r_fe = &analyze_organometallic_complexes(&fe_aq)[0];
        assert_eq!(r_fe.l_ligands, 6);
        assert_eq!(r_fe.x_ligands, 0);
        assert_eq!(r_fe.oxidation_state, 2);
        assert_eq!(r_fe.total_valence_electrons, 18);

        // 5. Ti(OMe)4 alkoxide (l_deg=2) -> 4 X-type, Ti(IV), d0, 8e-
        let mut ti_or = ChemMolecule::new();
        ti_or.add_atom(ChemAtom::new(1, 22));
        for _ in 0..4 {
            let o = ti_or.add_atom(ChemAtom::new(ti_or.atoms.len() as u32 + 1, 8));
            let c = ti_or.add_atom(ChemAtom::new(ti_or.atoms.len() as u32 + 1, 6));
            ti_or.add_bond(bid, 0, o, 1, BondDisplay::Solid); bid += 1;
            ti_or.add_bond(bid, o, c, 1, BondDisplay::Solid); bid += 1;
        }
        let r_or = &analyze_organometallic_complexes(&ti_or)[0];
        assert_eq!(r_or.x_ligands, 4);
        assert_eq!(r_or.l_ligands, 0);
        assert_eq!(r_or.oxidation_state, 4);
    }

    #[test]
    fn test_polymer_vinyl_rop_formula_and_block_bigsmiles() {
        // 1. Saturated ethane (CC) subtracts 2 H and updates formula to C2H4
        let mut ethane = ChemMolecule::new();
        ethane.add_atom(ChemAtom::new(1, 6));
        ethane.add_atom(ChemAtom::new(2, 6));
        ethane.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        let rep_sat = compute_polymer_metrics(&ethane, "CC", 10.0, 1.0, 0.0, 42.08, 0.5, CopolymerTopology::Block);
        assert_eq!(rep_sat.repeat_formula, "C2H4");
        assert!((rep_sat.repeat_mw - 28.054).abs() < 0.05);
        assert_eq!(rep_sat.big_smiles, "{[][$]CC[$][<]}{[>][$]CC(C)[$][]}");

        // 2. Ethylene (C=C vinyl monomer) must NOT subtract 2 H
        let mut ethylene = ChemMolecule::new();
        ethylene.add_atom(ChemAtom::new(1, 6));
        ethylene.add_atom(ChemAtom::new(2, 6));
        ethylene.add_bond(1, 0, 1, 2, BondDisplay::Solid);
        let rep_vinyl = compute_polymer_metrics(&ethylene, "CC", 10.0, 1.0, 0.0, 42.08, 0.5, CopolymerTopology::Random);
        assert_eq!(rep_vinyl.repeat_formula, "C2H4");
        assert!((rep_vinyl.repeat_mw - 28.054).abs() < 0.05);
        assert_eq!(rep_vinyl.big_smiles, "{[$]CC[$],[$]CC(C)[$]}");

        // 3. Ethylene oxide (3-membered strained ring-opening monomer) must NOT subtract 2 H
        let mut eo = ChemMolecule::new();
        eo.add_atom(ChemAtom::new(1, 6));
        eo.add_atom(ChemAtom::new(2, 6));
        eo.add_atom(ChemAtom::new(3, 8));
        eo.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        eo.add_bond(2, 1, 2, 1, BondDisplay::Solid);
        eo.add_bond(3, 2, 0, 1, BondDisplay::Solid);
        let rep_eo = compute_polymer_metrics(&eo, "CCO", 10.0, 1.0, 0.0, 42.08, 0.5, CopolymerTopology::Alternating);
        assert_eq!(rep_eo.repeat_formula, "C2H4O");
        assert!((rep_eo.repeat_mw - 44.053).abs() < 0.05);
        assert_eq!(rep_eo.big_smiles, "{[<]CCO[<],[>]CC(C)[>]}");
    }
}
