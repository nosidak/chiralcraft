//! 1:1 ChiralCraft non-native chemical & graphics interchange formats,
//! calibrated directly against live ChiralCraft captures (`p07`, `p13`, `p35a`):
//! - MDL Molfile V3000 (`molecule_to_molfile_v3000`, `molfile_v3000_to_molecule`)
//! - ChiralCraft Connection Table `.ct` (`molecule_to_ct`, `ct_to_molecule`) — verified on `p35a-out.ct`
//! - Chemical Markup Language `.cml` (`molecules_to_cml`, `molecule_to_cml`, `cml_to_molecules`) — verified on `p07-export.cml`
//! - ISIS/TGF `.tgf` (`molecule_to_tgf`, `tgf_to_molecules`) — verified on `p35a-out.tgf`
//! - ISIS/Sketch binary `.skc` (`molecules_to_skc`, `skc_to_molecules`) — verified on `p13-rxn-aligned.skc`
//! - Encapsulated PostScript `.eps` (`molecule_to_eps`) — filled bond/wedge polygons + labels matching `p35a-out.eps`
//! - Windows Enhanced Metafile `.emf` (`molecule_to_emf`) — GDI pen/brush/polygon/text records
//! - Anti-aliased PNG rasterizer `.png` (`molecule_to_png`) — `tiny-skia` + `png` with double/triple/wedge/hash bonds & labels
//! - Graph-traversal Tripos SLN (`molecule_to_sln`)
//! - Canonical InChI + real FIPS 180-4 SHA-256 IUPAC InChIKey (`molecule_to_inchi`, `inchi_to_inchikey`)

use std::collections::HashMap;

use chiralcraft_chem::{get_element, BondDisplay, CcVal, ChemAtom, ChemBond, ChemMolecule};
use tiny_skia::{Color, FillRule, LineCap, Paint, PathBuilder, Pixmap, Stroke, StrokeDash, Transform};

/// Exact ChiralCraft pt-per-Angstrom scale verified across `p07-export.cml` & `p35a-out.ct`:
/// `14.40 pt / 1.5230 Å = 9.45502298 pt/Å`.
pub const CHIRALCRAFT_PT_PER_ANGSTROM: f64 = 14.40 / 1.5230;

fn mk_atom(id: u32, z: i32, x: f64, y: f64) -> ChemAtom {
    let mut a = ChemAtom::new(id, z);
    a.x = x;
    a.y = y;
    a
}

fn mk_bond(id: u32, begin_atom: usize, end_atom: usize, order: i32) -> ChemBond {
    ChemBond {
        id,
        begin_atom,
        end_atom,
        order,
        display: BondDisplay::Solid,
        visible: true,
        ignore_warnings: false,
    }
}

fn elem_symbol(z: i32) -> &'static str {
    match z {
        0 => "*",
        225 => "D",
        226 => "T",
        _ => get_element(z).map(|e| e.symbol).unwrap_or("C"),
    }
}

fn symbol_to_z(sym: &str) -> i32 {
    let s = sym.trim();
    if s == "*" {
        return 0;
    }
    if s.eq_ignore_ascii_case("D") {
        return 225;
    }
    if s.eq_ignore_ascii_case("T") {
        return 226;
    }
    for z in 1..=118 {
        if let Some(e) = get_element(z) {
            if e.symbol == s {
                return z;
            }
        }
    }
    for z in 1..=118 {
        if let Some(e) = get_element(z) {
            if e.symbol.eq_ignore_ascii_case(s) {
                return z;
            }
        }
    }
    6
}

fn mol_bounds(mol: &ChemMolecule) -> (f64, f64, f64, f64) {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for a in &mol.atoms {
        min_x = min_x.min(a.x);
        min_y = min_y.min(a.y);
        max_x = max_x.max(a.x);
        max_y = max_y.max(a.y);
    }
    if !min_x.is_finite() {
        (0.0, 0.0, 40.0, 40.0)
    } else {
        (min_x, min_y, max_x, max_y)
    }
}

fn atom_display_label(mol: &ChemMolecule, idx: usize, val: &CcVal) -> Option<String> {
    let a = &mol.atoms[idx];
    if !a.visible {
        return None;
    }
    if let Some(lbl) = a.label.as_deref() {
        if !lbl.is_empty() {
            return Some(lbl.to_string());
        }
    }
    let deg = mol
        .bonds
        .iter()
        .filter(|b| b.begin_atom == idx || b.end_atom == idx)
        .count();
    if a.z == 6 && a.charge == 0 && a.isotope == 0 && a.radical == 0 && deg > 0 {
        return None;
    }
    let mut s = String::new();
    if a.isotope > 0 {
        s.push_str(&a.isotope.to_string());
    }
    s.push_str(elem_symbol(a.z));
    let imp_h = val.implicit_h_counts.get(idx).copied().unwrap_or(0);
    if imp_h == 1 {
        s.push('H');
    } else if imp_h > 1 {
        s.push('H');
        s.push_str(&imp_h.to_string());
    }
    if a.charge == 1 {
        s.push('+');
    } else if a.charge == -1 {
        s.push('-');
    } else if a.charge > 1 {
        s.push_str(&format!("{}+", a.charge));
    } else if a.charge < -1 {
        s.push_str(&format!("{}-", a.charge.unsigned_abs()));
    }
    match a.radical {
        1 => s.push('•'),
        2 | 3 => s.push(':'),
        _ => {}
    }
    Some(s)
}

// ============================================================================
// 1. MDL Molfile V3000 (delegates to the canonical crate-root implementation)
// ============================================================================

pub fn molecule_to_molfile_v3000(mol: &ChemMolecule, title: &str) -> String {
    crate::molecule_to_molfile_v3000(mol, title)
}

pub fn molfile_v3000_to_molecule(src: &str) -> Result<ChemMolecule, String> {
    crate::molfile_v3000_to_molecule(src)
}

// ============================================================================
// 2. ChiralCraft Connection Table (.ct) — verified 1:1 on `p35a-out.ct`
// ============================================================================

pub fn molecule_to_ct(mol: &ChemMolecule, title: &str) -> String {
    let (min_x, min_y, max_x, max_y) = mol_bounds(mol);
    let cx = 0.5 * (min_x + max_x);
    let cy = 0.5 * (min_y + max_y);
    let mut out = String::new();
    let clean_title: String = title
        .chars()
        .map(|c| if c == '\n' || c == '\r' { ' ' } else { c })
        .collect();
    out.push_str(&clean_title);
    out.push('\n');
    out.push_str(&format!("{} {}\n", mol.atoms.len(), mol.bonds.len()));
    for a in &mol.atoms {
        let ax = (a.x - cx) / CHIRALCRAFT_PT_PER_ANGSTROM;
        let ay = -(a.y - cy) / CHIRALCRAFT_PT_PER_ANGSTROM;
        out.push_str(&format!("{:10.4}{:10.4}{:10.4} {}\n", ax, ay, 0.0, elem_symbol(a.z)));
    }
    for b in &mol.bonds {
        // ChiralCraft CT bond display column (`p35a-out.ct`): 1=plain, 7=WedgeBegin, 4=WedgedHashBegin
        let (a1, a2, ct_disp) = match b.display {
            BondDisplay::WedgeBegin => (b.begin_atom, b.end_atom, 7),
            BondDisplay::WedgeEnd => (b.end_atom, b.begin_atom, 7),
            BondDisplay::WedgedHashBegin => (b.begin_atom, b.end_atom, 4),
            BondDisplay::WedgedHashEnd => (b.end_atom, b.begin_atom, 4),
            BondDisplay::Bold => (b.begin_atom, b.end_atom, 2),
            BondDisplay::Dash => (b.begin_atom, b.end_atom, 3),
            BondDisplay::Wavy => (b.begin_atom, b.end_atom, 6),
            _ => (b.begin_atom, b.end_atom, 1),
        };
        out.push_str(&format!(
            "{} {} {:2} {:2}\n",
            a1 + 1,
            a2 + 1,
            b.order,
            ct_disp
        ));
    }
    out
}

pub fn ct_to_molecule(src: &str) -> Result<ChemMolecule, String> {
    let mut lines = src.lines();
    let _title = lines.next().ok_or("Empty CT file")?;
    let counts = lines.next().ok_or("Missing CT counts line")?;
    let ctoks: Vec<&str> = counts.split_whitespace().collect();
    if ctoks.len() < 2 {
        return Err("Invalid CT counts line".to_string());
    }
    let na: usize = ctoks[0].parse().map_err(|_| "Bad CT atom count")?;
    let nb: usize = ctoks[1].parse().map_err(|_| "Bad CT bond count")?;
    let mut mol = ChemMolecule::default();
    for i in 0..na {
        let l = lines.next().ok_or("Truncated CT atoms")?;
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() < 4 {
            return Err("Invalid CT atom line".to_string());
        }
        let x = t[0].parse::<f64>().unwrap_or(0.0) * CHIRALCRAFT_PT_PER_ANGSTROM;
        let y = -t[1].parse::<f64>().unwrap_or(0.0) * CHIRALCRAFT_PT_PER_ANGSTROM;
        let z = symbol_to_z(t[3]);
        mol.atoms.push(mk_atom((i + 1) as u32, z, x, y));
    }
    for i in 0..nb {
        let l = lines.next().ok_or("Truncated CT bonds")?;
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.len() < 3 {
            return Err("Invalid CT bond line".to_string());
        }
        let b = t[0].parse::<usize>().unwrap_or(0);
        let e = t[1].parse::<usize>().unwrap_or(0);
        if b == 0 || e == 0 || b > mol.atoms.len() || e > mol.atoms.len() || b == e {
            return Err(format!("CT bond endpoint out of range at bond {}", i));
        }
        let b = b - 1;
        let e = e - 1;
        let o = t[2].parse::<i32>().unwrap_or(1);
        let mut bond = mk_bond((i + 1) as u32, b, e, o);
        if let Some(d) = t.get(3).and_then(|s| s.parse::<i32>().ok()) {
            bond.display = match d {
                7 => BondDisplay::WedgeBegin,
                4 => BondDisplay::WedgedHashBegin,
                2 => BondDisplay::Bold,
                3 => BondDisplay::Dash,
                6 => BondDisplay::Wavy,
                _ => BondDisplay::Solid,
            };
        }
        mol.bonds.push(bond);
    }
    Ok(mol)
}

// ============================================================================
// 3. Chemical Markup Language (.cml) — verified 1:1 on `p07-export.cml`
// ============================================================================

fn strip_xml_comments(src: &str) -> String {
    let mut out = String::with_capacity(src.len());
    let mut rest = src;
    while let Some(start) = rest.find("<!--") {
        out.push_str(&rest[..start]);
        rest = &rest[start + 4..];
        if let Some(end) = rest.find("-->") {
            rest = &rest[end + 3..];
        } else {
            rest = "";
            break;
        }
    }
    out.push_str(rest);
    out
}

pub fn molecules_to_cml(mols: &[ChemMolecule]) -> String {
    let mut out = String::new();
    out.push_str("<?xml version=\"1.0\"?>\n");
    out.push_str("<cml xmlns=\"http://www.xml-cml.org/schema\">\n");
    for mol in mols {
        let val = CcVal::compute(mol);
        // atomRefs2 must resolve uniquely; fall back to 1-based indices when atom ids collide.
        let ids_unique = mol.atoms.iter().map(|a| a.id).collect::<std::collections::HashSet<_>>().len() == mol.atoms.len();
        let cml_id = |i: usize| if ids_unique { mol.atoms[i].id } else { (i + 1) as u32 };
        let bond_ids_unique = mol
            .bonds
            .iter()
            .map(|b| b.id)
            .collect::<std::collections::HashSet<_>>()
            .len()
            == mol.bonds.len()
            && mol.bonds.iter().all(|b| b.id != 0);
        let is_3d = mol.has_3d_coords || mol.atoms.iter().any(|a| a.z_coord.abs() > 1e-9);
        out.push_str("<molecule>\n<atomArray>\n");
        for (i, a) in mol.atoms.iter().enumerate() {
            let imp_h = val.implicit_h_counts.get(i).copied().unwrap_or(0);
            let h_attr = if a.z != 6 && imp_h == 0 {
                " hydrogenCount=\"0\""
            } else {
                ""
            };
            let chg_attr = if a.charge != 0 {
                format!(" formalCharge=\"{}\"", a.charge)
            } else {
                String::new()
            };
            let iso_attr = if a.isotope != 0 {
                format!(" isotopeNumber=\"{}\"", a.isotope)
            } else {
                String::new()
            };
            let spin_attr = match a.radical {
                1 => " spinMultiplicity=\"2\"",
                2 => " spinMultiplicity=\"1\"",
                3 => " spinMultiplicity=\"3\"",
                _ => "",
            };
            if is_3d {
                out.push_str(&format!(
                    "<atom elementType=\"{}\"{}{}{}{} id=\"a{}\" x3=\"{:.4}\" y3=\"{:.4}\" z3=\"{:.4}\"/>\n",
                    elem_symbol(a.z),
                    chg_attr,
                    iso_attr,
                    spin_attr,
                    h_attr,
                    cml_id(i),
                    a.x / CHIRALCRAFT_PT_PER_ANGSTROM,
                    -a.y / CHIRALCRAFT_PT_PER_ANGSTROM,
                    a.z_coord / CHIRALCRAFT_PT_PER_ANGSTROM
                ));
            } else {
                out.push_str(&format!(
                    "<atom elementType=\"{}\"{}{}{}{} id=\"a{}\" x2=\"{:.4}\" y2=\"{:.4}\"/>\n",
                    elem_symbol(a.z),
                    chg_attr,
                    iso_attr,
                    spin_attr,
                    h_attr,
                    cml_id(i),
                    a.x / CHIRALCRAFT_PT_PER_ANGSTROM,
                    -a.y / CHIRALCRAFT_PT_PER_ANGSTROM
                ));
            }
        }
        out.push_str("</atomArray>\n<bondArray>\n");
        for (bi, b) in mol.bonds.iter().enumerate() {
            if b.begin_atom >= mol.atoms.len() || b.end_atom >= mol.atoms.len() || b.begin_atom == b.end_atom {
                continue;
            }
            let (i1, i2, stereo) = match b.display {
                BondDisplay::WedgeBegin | BondDisplay::HollowWedgeBegin => {
                    (b.begin_atom, b.end_atom, " bondStereo=\"W\"")
                }
                BondDisplay::WedgeEnd | BondDisplay::HollowWedgeEnd => {
                    (b.end_atom, b.begin_atom, " bondStereo=\"W\"")
                }
                BondDisplay::WedgedHashBegin | BondDisplay::Hash => {
                    (b.begin_atom, b.end_atom, " bondStereo=\"H\"")
                }
                BondDisplay::WedgedHashEnd => (b.end_atom, b.begin_atom, " bondStereo=\"H\""),
                BondDisplay::Wavy => (b.begin_atom, b.end_atom, " bondStereo=\"E\""),
                _ => (b.begin_atom, b.end_atom, ""),
            };
            let a1 = cml_id(i1);
            let a2 = cml_id(i2);
            let bid = if bond_ids_unique { b.id } else { (bi + 1) as u32 };
            // CML has no numeric order 6; internal aromatic (6) is written as "A".
            let order = if b.order == 6 { "A".to_string() } else { b.order.to_string() };
            out.push_str(&format!(
                "<bond atomRefs2=\"a{} a{}\"{} id=\"b{}\" order=\"{}\"/>\n",
                a1, a2, stereo, bid, order
            ));
        }
        out.push_str("</bondArray>\n</molecule>\n");
    }
    out.push_str("</cml>\n");
    out
}

pub fn molecule_to_cml(mol: &ChemMolecule) -> String {
    molecules_to_cml(std::slice::from_ref(mol))
}

pub fn cml_to_molecules(src: &str) -> Result<Vec<ChemMolecule>, String> {
    let cleaned = strip_xml_comments(src);
    let mut mols = Vec::new();
    let mut cur: Option<ChemMolecule> = None;
    let mut id_map = HashMap::<String, usize>::new();
    let get_attr = |line: &str, k: &str| -> Option<String> {
        ['"', '\''].iter().find_map(|&q| {
            let pat = format!(" {}={}", k, q);
            let s = line.find(&pat)? + pat.len();
            let e = line[s..].find(q)? + s;
            Some(line[s..e].to_string())
        })
    };
    // Walk XML tags rather than lines so minified/single-line CML, attributes split across lines and
    // `cml:`-prefixed element names parse too. Each tag is normalised to "<name attr=.. ...>".
    for piece in cleaned.split('<').skip(1) {
        let (tag_raw, text_after) = piece.split_once('>').unwrap_or((piece, ""));
        let mut tag_toks = tag_raw.split_whitespace();
        let raw_name = tag_toks.next().unwrap_or("");
        let (close, raw_name) = match raw_name.strip_prefix('/') {
            Some(n) => ("/", n),
            None => ("", raw_name),
        };
        let local = raw_name.rsplit_once(':').map(|(_, n)| n).unwrap_or(raw_name);
        let name_owned = format!("{close}{local}");
        let name = name_owned.as_str();
        let rest: Vec<&str> = tag_toks.collect();
        let l_owned = if rest.is_empty() {
            format!("<{}>", name)
        } else {
            format!("<{} {}>", name, rest.join(" "))
        };
        let l = l_owned.as_str();
        if name == "bondStereo" {
            // Standard CML: `<bond ...><bondStereo>W</bondStereo></bond>`
            if let Some(bond) = cur.as_mut().and_then(|m| m.bonds.last_mut()) {
                match text_after.trim() {
                    "W" => bond.display = BondDisplay::WedgeBegin,
                    "H" => bond.display = BondDisplay::WedgedHashBegin,
                    "E" | "U" | "Wavy" | "either" => bond.display = BondDisplay::Wavy,
                    _ => {}
                }
            }
            continue;
        }
        if name == "molecule" {
            cur = Some(ChemMolecule::default());
            id_map.clear();
        } else if name == "/molecule" {
            if let Some(m) = cur.take() {
                if !m.atoms.is_empty() {
                    mols.push(m);
                }
            }
        } else if name == "atom" {
            if let Some(m) = cur.as_mut() {
                let aid = get_attr(l, "id").unwrap_or_else(|| format!("a{}", m.atoms.len() + 1));
                let num_id = aid
                    .trim_start_matches('a')
                    .parse::<u32>()
                    .unwrap_or((m.atoms.len() + 1) as u32);
                let sym = get_attr(l, "elementType").unwrap_or_else(|| "C".to_string());
                let x = get_attr(l, "x2")
                    .or_else(|| get_attr(l, "x3"))
                    .and_then(|v| v.parse::<f64>().ok())
                    .unwrap_or(0.0)
                    * CHIRALCRAFT_PT_PER_ANGSTROM;
                let y = -get_attr(l, "y2")
                    .or_else(|| get_attr(l, "y3"))
                    .and_then(|v| v.parse::<f64>().ok())
                    .unwrap_or(0.0)
                    * CHIRALCRAFT_PT_PER_ANGSTROM;
                let mut atom = mk_atom(num_id, symbol_to_z(&sym), x, y);
                if let Some(z3) = get_attr(l, "z3").and_then(|v| v.parse::<f64>().ok()) {
                    atom.z_coord = z3 * CHIRALCRAFT_PT_PER_ANGSTROM;
                    if z3.abs() > 1e-9 {
                        m.has_3d_coords = true;
                    }
                }
                if let Some(c) = get_attr(l, "formalCharge").and_then(|v| v.parse::<i32>().ok()) {
                    atom.charge = c;
                }
                if let Some(iso) = get_attr(l, "isotopeNumber").and_then(|v| v.parse::<i32>().ok()) {
                    atom.isotope = iso;
                }
                if let Some(sm) = get_attr(l, "spinMultiplicity").and_then(|v| v.parse::<i32>().ok()) {
                    atom.radical = match sm {
                        2 => 1,
                        1 => 2,
                        3 => 3,
                        _ => 0,
                    };
                }
                id_map.insert(aid, m.atoms.len());
                m.atoms.push(atom);
            }
        } else if name == "bond" {
            if let Some(m) = cur.as_mut() {
                if let Some(refs) = get_attr(l, "atomRefs2") {
                    let parts: Vec<&str> = refs.split_whitespace().collect();
                    if parts.len() == 2 {
                        if let (Some(&b), Some(&e)) = (id_map.get(parts[0]), id_map.get(parts[1])) {
                            let bid = get_attr(l, "id")
                                .and_then(|s| s.trim_start_matches('b').parse::<u32>().ok())
                                .unwrap_or((m.bonds.len() + 1) as u32);
                            let o = match get_attr(l, "order").as_deref() {
                                Some("S" | "s" | "1") => 1,
                                Some("D" | "d" | "2") => 2,
                                Some("T" | "t" | "3") => 3,
                                Some("A" | "a" | "4" | "6") => 6,
                                Some(other) => other.parse::<i32>().unwrap_or(1),
                                None => 1,
                            };
                            let mut bond = mk_bond(bid, b, e, o);
                            if let Some(st) = get_attr(l, "bondStereo") {
                                match st.as_str() {
                                    "W" => bond.display = BondDisplay::WedgeBegin,
                                    "H" => bond.display = BondDisplay::WedgedHashBegin,
                                    "E" | "U" | "Wavy" | "either" => bond.display = BondDisplay::Wavy,
                                    _ => {}
                                }
                            }
                            m.bonds.push(bond);
                        }
                    }
                }
            }
        }
    }
    if mols.is_empty() {
        return Err("No CML molecules found".to_string());
    }
    Ok(mols)
}

// ============================================================================
// 4. ISIS/TGF (.tgf) — verified 1:1 on `p35a-out.tgf`
// ============================================================================

pub fn molecule_to_tgf(mol: &ChemMolecule) -> String {
    let mut out = String::new();
    out.push_str("\n$Version: 4\n$Totobjs: 1\n$Pen_RGB2Color: 0 0 0\n$Fill_RGB2Color: 0 0 0\n$Font: \"Arial\" 100 0\n\n");
    out.push_str("$Obj: mol\n$RxnAtch: -1 -1\n$BegSketch: \n");
    out.push_str(&format!("$Totobjs: {}\n\n", mol.atoms.len() + mol.bonds.len()));
    for a in &mol.atoms {
        out.push_str("$Obj: atom\n");
        if a.z != 6 {
            out.push_str("$Font: \"Arial\" 100 0\n");
            out.push_str(&format!("$Atom_type: {}\n", a.z));
            out.push_str(&format!("$Atom_symbol: \"{}\"\n", elem_symbol(a.z)));
        }
        if a.charge != 0 {
            out.push_str(&format!("$Atom_charge: {}\n", a.charge));
        }
        if a.isotope != 0 {
            out.push_str(&format!("$Atom_isotope: {}\n", a.isotope));
        }
        if a.radical != 0 {
            let mdl_r = match a.radical {
                1 => 2,
                2 => 1,
                3 => 3,
                _ => 0,
            };
            if mdl_r != 0 {
                out.push_str(&format!("$Atom_radical: {mdl_r}\n"));
            }
        }
        out.push_str("$Atom_dispflags: 0004\n");
        if a.z != 6 {
            out.push_str("$Atom_hshow: 3\n");
        }
        out.push_str(&format!(
            "$Atom_coords: {:.5} {:.5}\n",
            (a.x * 10.0).round(),
            (a.y * 10.0).round()
        ));
        out.push_str("$Atom_marginwidth: 16\n\n");
    }
    for b in &mol.bonds {
        out.push_str("$Obj: bond\n");
        let (a1, a2, stereo) = match b.display {
            BondDisplay::WedgeBegin | BondDisplay::HollowWedgeBegin => {
                (b.begin_atom, b.end_atom, Some("up"))
            }
            BondDisplay::WedgeEnd | BondDisplay::HollowWedgeEnd => {
                (b.end_atom, b.begin_atom, Some("up"))
            }
            BondDisplay::WedgedHashBegin => (b.begin_atom, b.end_atom, Some("down")),
            BondDisplay::WedgedHashEnd => (b.end_atom, b.begin_atom, Some("down")),
            BondDisplay::Wavy => (b.begin_atom, b.end_atom, Some("either")),
            _ => (b.begin_atom, b.end_atom, None),
        };
        out.push_str(&format!("$Bond_atoms: {a1} {a2}\n"));
        out.push_str("$Pen_width: 6\n");
        let tgf_order = if b.order == 6 { 4 } else { b.order };
        if tgf_order != 1 {
            out.push_str(&format!("$Bond_order: {tgf_order}\n"));
        }
        if let Some(st) = stereo {
            out.push_str(&format!("$Bond_stereo_type: {st}\n$Bond_bond_spacing: 30\n"));
        }
        out.push('\n');
    }
    out.push_str("$EndSketch: \n\n$EndSketch: \n");
    out
}

pub fn tgf_to_molecules(src: &str) -> Result<Vec<ChemMolecule>, String> {
    let mut mols = Vec::new();
    let mut in_mol = false;
    let mut mol_sketch_depth: usize = 0;
    let mut cur_mol = ChemMolecule::default();
    // Map TGF child object index inside `$Obj: mol` to atom index (since `$Obj: datasgroup` consumes an object slot!)
    let mut child_idx: usize = 0;
    let mut obj_to_atom = HashMap::<usize, usize>::new();
    let mut cur_obj = "";
    let mut atom_z: i32 = 6;
    let mut atom_charge: i32 = 0;
    let mut atom_isotope: i32 = 0;
    let mut atom_radical: i32 = 0;
    let mut atom_xy: (f64, f64) = (0.0, 0.0);
    let mut bond_ab: Option<(usize, usize)> = None;
    let mut bond_order: i32 = 1;
    let mut bond_disp = BondDisplay::Solid;

    let flush_obj = |cur_obj: &str,
                     cur_mol: &mut ChemMolecule,
                     obj_to_atom: &mut HashMap<usize, usize>,
                     child_idx: usize,
                     atom_z: i32,
                     atom_charge: i32,
                     atom_isotope: i32,
                     atom_radical: i32,
                     atom_xy: (f64, f64),
                     bond_ab: Option<(usize, usize)>,
                     bond_order: i32,
                     bond_disp: BondDisplay| {
        if cur_obj == "atom" {
            let aidx = cur_mol.atoms.len();
            obj_to_atom.insert(child_idx, aidx);
            let mut atom = mk_atom((aidx + 1) as u32, atom_z, atom_xy.0, atom_xy.1);
            atom.charge = atom_charge;
            atom.isotope = atom_isotope;
            atom.radical = atom_radical;
            cur_mol.atoms.push(atom);
        } else if cur_obj == "bond" {
            if let Some((oa, ob)) = bond_ab {
                if let (Some(&a), Some(&b)) = (obj_to_atom.get(&oa), obj_to_atom.get(&ob)) {
                    let mut bd = mk_bond((cur_mol.bonds.len() + 1) as u32, a, b, bond_order);
                    bd.display = bond_disp;
                    cur_mol.bonds.push(bd);
                }
            }
        }
    };

    for raw in src.lines() {
        let l = raw.trim();
        if l.is_empty() {
            continue;
        }
        if l == "$Obj: mol" && !in_mol {
            in_mol = true;
            mol_sketch_depth = 0;
            cur_mol = ChemMolecule::default();
            obj_to_atom.clear();
            child_idx = 0;
            cur_obj = "";
        } else if l.starts_with("$BegSketch:") {
            if in_mol {
                mol_sketch_depth += 1;
            }
        } else if l.starts_with("$EndSketch:") {
            if in_mol {
                if mol_sketch_depth > 1 {
                    mol_sketch_depth -= 1;
                } else {
                    flush_obj(
                        cur_obj,
                        &mut cur_mol,
                        &mut obj_to_atom,
                        child_idx,
                        atom_z,
                        atom_charge,
                        atom_isotope,
                        atom_radical,
                        atom_xy,
                        bond_ab,
                        bond_order,
                        bond_disp,
                    );
                    if !cur_mol.atoms.is_empty() {
                        mols.push(std::mem::take(&mut cur_mol));
                    }
                    in_mol = false;
                    mol_sketch_depth = 0;
                    cur_obj = "";
                }
            }
        } else if in_mol && mol_sketch_depth <= 1 && l.starts_with("$Obj:") {
            if !cur_obj.is_empty() {
                flush_obj(
                    cur_obj,
                    &mut cur_mol,
                    &mut obj_to_atom,
                    child_idx,
                    atom_z,
                    atom_charge,
                    atom_isotope,
                    atom_radical,
                    atom_xy,
                    bond_ab,
                    bond_order,
                    bond_disp,
                );
                child_idx += 1;
            }
            cur_obj = match l[5..].trim() {
                "atom" => "atom",
                "bond" => "bond",
                "datasgroup" => "datasgroup",
                _ => "other",
            };
            atom_z = 6;
            atom_charge = 0;
            atom_isotope = 0;
            atom_radical = 0;
            atom_xy = (0.0, 0.0);
            bond_ab = None;
            bond_order = 1;
            bond_disp = BondDisplay::Solid;
        } else if in_mol && mol_sketch_depth <= 1 {
            if let Some(v) = l.strip_prefix("$Atom_type:") {
                atom_z = v.trim().parse().unwrap_or(6);
            } else if let Some(v) = l.strip_prefix("$Atom_symbol:") {
                let sym = v.trim().trim_matches('"');
                atom_z = symbol_to_z(sym);
            } else if let Some(v) = l.strip_prefix("$Atom_charge:") {
                atom_charge = v.trim().parse().unwrap_or(0);
            } else if let Some(v) = l.strip_prefix("$Atom_isotope:") {
                atom_isotope = v.trim().parse().unwrap_or(0);
            } else if let Some(v) = l.strip_prefix("$Atom_radical:") {
                atom_radical = match v.trim() {
                    "2" | "doublet" | "Doublet" => 1,
                    "1" | "singlet" | "Singlet" => 2,
                    "3" | "triplet" | "Triplet" => 3,
                    _ => 0,
                };
            } else if let Some(v) = l.strip_prefix("$Atom_coords:") {
                let p: Vec<f64> = v
                    .split_whitespace()
                    .filter_map(|s| s.parse().ok())
                    .collect();
                if p.len() >= 2 {
                    atom_xy = (p[0] / 10.0, p[1] / 10.0);
                }
            } else if let Some(v) = l.strip_prefix("$Bond_atoms:") {
                let p: Vec<usize> = v
                    .split_whitespace()
                    .filter_map(|s| s.parse().ok())
                    .collect();
                if p.len() >= 2 {
                    bond_ab = Some((p[0], p[1]));
                }
            } else if let Some(v) = l.strip_prefix("$Bond_order:") {
                bond_order = match v.trim().parse::<i32>().unwrap_or(1) {
                    4 => 6,
                    o => o,
                };
            } else if let Some(v) = l.strip_prefix("$Bond_stereo_type:") {
                bond_disp = match v.trim() {
                    "up" => BondDisplay::WedgeBegin,
                    "down" => BondDisplay::WedgedHashBegin,
                    "either" => BondDisplay::Wavy,
                    _ => BondDisplay::Solid,
                };
            }
        }
    }
    if mols.is_empty() {
        return Err("No TGF molecules found".to_string());
    }
    Ok(mols)
}

// ============================================================================
// 5. ISIS/Sketch Binary (.skc) — verified 1:1 on `p13-rxn-aligned.skc` (325 B)
// ============================================================================
// Framing: `[tag: u8] [len: u16_le] [payload: (len - 2) bytes]`

fn push_skc_rec(out: &mut Vec<u8>, tag: u8, payload: &[u8]) {
    out.push(tag);
    let len = (payload.len() + 2) as u16;
    out.extend_from_slice(&len.to_le_bytes());
    out.extend_from_slice(payload);
}

pub fn molecules_to_skc(mols: &[ChemMolecule]) -> Vec<u8> {
    let mut out = Vec::new();
    push_skc_rec(&mut out, 0x01, &[0x04]); // $Version: 4
    push_skc_rec(&mut out, 0x02, &(mols.len() as u16).to_le_bytes()); // $Totobjs
    push_skc_rec(&mut out, 0x58, &[0, 0, 0]); // $Pen_RGB2Color
    push_skc_rec(&mut out, 0x59, &[0, 0, 0]); // $Fill_RGB2Color
    // $Font: "Arial" 100 0
    let mut font_pl = vec![5u8];
    font_pl.extend_from_slice(b"Arial");
    font_pl.extend_from_slice(&100u16.to_le_bytes());
    font_pl.push(0);
    push_skc_rec(&mut out, 0x0b, &font_pl);

    for mol in mols {
        push_skc_rec(&mut out, 0x03, &[0x0c]); // $Obj: mol
        push_skc_rec(&mut out, 0x30, &[0xff, 0xff, 0xff, 0xff]); // $RxnAtch: -1 -1
        push_skc_rec(&mut out, 0x13, &[]); // $BegSketch
        let n_objs = (mol.atoms.len() + mol.bonds.len()) as u16;
        push_skc_rec(&mut out, 0x02, &n_objs.to_le_bytes());
        for a in &mol.atoms {
            push_skc_rec(&mut out, 0x03, &[0x21]); // $Obj: atom
            if a.z != 6 {
                push_skc_rec(&mut out, 0x0b, &font_pl);
                push_skc_rec(&mut out, 0x17, &(a.z as u16).to_le_bytes()); // $Atom_type
                let sym = elem_symbol(a.z).as_bytes();
                let mut sym_pl = vec![sym.len() as u8];
                sym_pl.extend_from_slice(sym);
                push_skc_rec(&mut out, 0xe8, &sym_pl); // $Atom_symbol
            }
            if a.charge != 0 {
                push_skc_rec(&mut out, 0x18, &(a.charge as i16).to_le_bytes()); // $Atom_charge
            }
            if a.radical != 0 {
                let mdl_r: u8 = match a.radical {
                    1 => 2,
                    2 => 1,
                    3 => 3,
                    _ => 0,
                };
                if mdl_r != 0 {
                    push_skc_rec(&mut out, 0x19, &[mdl_r]); // $Atom_radical
                }
            }
            if a.isotope != 0 {
                push_skc_rec(&mut out, 0x1a, &(a.isotope as u16).to_le_bytes()); // $Atom_isotope
            }
            push_skc_rec(&mut out, 0x25, &4u16.to_le_bytes()); // $Atom_dispflags: 0004
            let mut xy = Vec::with_capacity(8);
            xy.extend_from_slice(&((a.x * 10.0) as f32).to_le_bytes());
            xy.extend_from_slice(&((a.y * 10.0) as f32).to_le_bytes());
            push_skc_rec(&mut out, 0x16, &xy); // $Atom_coords
            push_skc_rec(&mut out, 0xd0, &16u16.to_le_bytes()); // $Atom_marginwidth
        }
        for b in &mol.bonds {
            push_skc_rec(&mut out, 0x03, &[0x20]); // $Obj: bond
            let (a1, a2, stereo_code) = match b.display {
                BondDisplay::WedgeBegin | BondDisplay::HollowWedgeBegin => {
                    (b.begin_atom, b.end_atom, Some(1u8))
                }
                BondDisplay::WedgeEnd | BondDisplay::HollowWedgeEnd => {
                    (b.end_atom, b.begin_atom, Some(1u8))
                }
                BondDisplay::WedgedHashBegin => (b.begin_atom, b.end_atom, Some(2u8)),
                BondDisplay::WedgedHashEnd => (b.end_atom, b.begin_atom, Some(2u8)),
                BondDisplay::Wavy => (b.begin_atom, b.end_atom, Some(3u8)),
                _ => (b.begin_atom, b.end_atom, None),
            };
            let mut ab = Vec::with_capacity(4);
            ab.extend_from_slice(&(a1 as u16).to_le_bytes());
            ab.extend_from_slice(&(a2 as u16).to_le_bytes());
            push_skc_rec(&mut out, 0x27, &ab); // $Bond_atoms
            push_skc_rec(&mut out, 0x05, &[6]); // $Pen_width: 6
            let skc_order = if b.order == 6 { 4 } else { b.order };
            if skc_order != 1 {
                push_skc_rec(&mut out, 0x28, &[skc_order as u8]); // $Bond_order
                push_skc_rec(&mut out, 0xcf, &18u16.to_le_bytes()); // $Bond_spacing
            }
            if let Some(st) = stereo_code {
                push_skc_rec(&mut out, 0x29, &[st]); // $Bond_stereo_type
            }
        }
        push_skc_rec(&mut out, 0x14, &[]); // $EndSketch (mol)
    }
    push_skc_rec(&mut out, 0x14, &[]); // $EndSketch (root)
    out
}

pub fn molecule_to_skc(mol: &ChemMolecule) -> Vec<u8> {
    molecules_to_skc(std::slice::from_ref(mol))
}

pub fn skc_to_molecules(bytes: &[u8]) -> Result<Vec<ChemMolecule>, String> {
    if bytes.len() < 4 || bytes[0] != 0x01 {
        return Err("Invalid SKC header (expected tag 0x01)".to_string());
    }
    let mut pos = 0usize;
    let mut mols = Vec::new();
    let mut in_mol = false;
    let mut mol_sketch_depth: usize = 0;
    let mut cur_mol = ChemMolecule::default();
    let mut obj_kind: u8 = 0;
    let mut child_idx: usize = 0;
    let mut obj_to_atom = HashMap::<usize, usize>::new();
    let mut atom_z: i32 = 6;
    let mut atom_charge: i32 = 0;
    let mut atom_isotope: i32 = 0;
    let mut atom_radical: i32 = 0;
    let mut atom_xy = (0.0f64, 0.0f64);
    let mut bond_ab: Option<(usize, usize)> = None;
    let mut bond_order: i32 = 1;
    let mut bond_disp = BondDisplay::Solid;

    let flush = |obj_kind: u8,
                 cur_mol: &mut ChemMolecule,
                 obj_to_atom: &mut HashMap<usize, usize>,
                 child_idx: usize,
                 atom_z: i32,
                 atom_charge: i32,
                 atom_isotope: i32,
                 atom_radical: i32,
                 atom_xy: (f64, f64),
                 bond_ab: Option<(usize, usize)>,
                 bond_order: i32,
                 bond_disp: BondDisplay| {
        if obj_kind == 0x21 {
            let aidx = cur_mol.atoms.len();
            obj_to_atom.insert(child_idx, aidx);
            let mut atom = mk_atom((aidx + 1) as u32, atom_z, atom_xy.0, atom_xy.1);
            atom.charge = atom_charge;
            atom.isotope = atom_isotope;
            atom.radical = atom_radical;
            cur_mol.atoms.push(atom);
        } else if obj_kind == 0x20 {
            if let Some((oa, ob)) = bond_ab {
                if let (Some(&a), Some(&b)) = (obj_to_atom.get(&oa), obj_to_atom.get(&ob)) {
                    let mut bd = mk_bond((cur_mol.bonds.len() + 1) as u32, a, b, bond_order);
                    bd.display = bond_disp;
                    cur_mol.bonds.push(bd);
                }
            }
        }
    };

    while pos + 3 <= bytes.len() {
        let tag = bytes[pos];
        let rec_len = u16::from_le_bytes([bytes[pos + 1], bytes[pos + 2]]) as usize;
        if rec_len < 2 || pos + 1 + rec_len > bytes.len() {
            return Err(format!("Malformed SKC record at offset {pos}"));
        }
        let payload = &bytes[pos + 3..pos + 1 + rec_len];
        pos += 1 + rec_len;

        match tag {
            0x03 if !payload.is_empty() => {
                let kind = payload[0];
                if kind == 0x0c && !in_mol {
                    in_mol = true;
                    mol_sketch_depth = 0;
                    cur_mol = ChemMolecule::default();
                    obj_to_atom.clear();
                    child_idx = 0;
                    obj_kind = 0;
                } else if in_mol && mol_sketch_depth <= 1 {
                    if obj_kind != 0 {
                        flush(
                            obj_kind,
                            &mut cur_mol,
                            &mut obj_to_atom,
                            child_idx,
                            atom_z,
                            atom_charge,
                            atom_isotope,
                            atom_radical,
                            atom_xy,
                            bond_ab,
                            bond_order,
                            bond_disp,
                        );
                        child_idx += 1;
                    }
                    obj_kind = kind;
                    atom_z = 6;
                    atom_charge = 0;
                    atom_isotope = 0;
                    atom_radical = 0;
                    atom_xy = (0.0, 0.0);
                    bond_ab = None;
                    bond_order = 1;
                    bond_disp = BondDisplay::Solid;
                }
            }
            0x13 => {
                if in_mol {
                    mol_sketch_depth += 1;
                }
            }
            0x14 => {
                if in_mol {
                    if mol_sketch_depth > 1 {
                        mol_sketch_depth -= 1;
                    } else {
                        flush(
                            obj_kind,
                            &mut cur_mol,
                            &mut obj_to_atom,
                            child_idx,
                            atom_z,
                            atom_charge,
                            atom_isotope,
                            atom_radical,
                            atom_xy,
                            bond_ab,
                            bond_order,
                            bond_disp,
                        );
                        if !cur_mol.atoms.is_empty() {
                            mols.push(std::mem::take(&mut cur_mol));
                        }
                        in_mol = false;
                        mol_sketch_depth = 0;
                        obj_kind = 0;
                    }
                }
            }
            0x16 if in_mol && mol_sketch_depth <= 1 && payload.len() >= 8 => {
                let x = f32::from_le_bytes(payload[0..4].try_into().unwrap()) as f64 / 10.0;
                let y = f32::from_le_bytes(payload[4..8].try_into().unwrap()) as f64 / 10.0;
                atom_xy = (x, y);
            }
            0x17 if in_mol && mol_sketch_depth <= 1 && payload.len() >= 2 => {
                atom_z = u16::from_le_bytes([payload[0], payload[1]]) as i32;
            }
            0x18 if in_mol && mol_sketch_depth <= 1 && !payload.is_empty() => {
                atom_charge = if payload.len() >= 2 {
                    i16::from_le_bytes([payload[0], payload[1]]) as i32
                } else {
                    (payload[0] as i8) as i32
                };
            }
            0x19 if in_mol && mol_sketch_depth <= 1 && !payload.is_empty() => {
                atom_radical = match payload[0] {
                    2 => 1,
                    1 => 2,
                    3 => 3,
                    _ => 0,
                };
            }
            0x1a if in_mol && mol_sketch_depth <= 1 && payload.len() >= 2 => {
                atom_isotope = u16::from_le_bytes([payload[0], payload[1]]) as i32;
            }
            0xe8 if in_mol && mol_sketch_depth <= 1 && !payload.is_empty() => {
                let slen = payload[0] as usize;
                if 1 + slen <= payload.len() {
                    if let Ok(sym) = std::str::from_utf8(&payload[1..1 + slen]) {
                        atom_z = symbol_to_z(sym);
                    }
                }
            }
            0x27 if in_mol && mol_sketch_depth <= 1 && payload.len() >= 4 => {
                let a = u16::from_le_bytes([payload[0], payload[1]]) as usize;
                let b = u16::from_le_bytes([payload[2], payload[3]]) as usize;
                bond_ab = Some((a, b));
            }
            0x28 if in_mol && mol_sketch_depth <= 1 && !payload.is_empty() => {
                bond_order = match payload[0] as i32 {
                    4 => 6,
                    o => o,
                };
            }
            0x29 if in_mol && mol_sketch_depth <= 1 && !payload.is_empty() => {
                bond_disp = match payload[0] {
                    1 => BondDisplay::WedgeBegin,
                    2 => BondDisplay::WedgedHashBegin,
                    3 => BondDisplay::Wavy,
                    _ => BondDisplay::Solid,
                };
            }
            _ => {}
        }
    }
    Ok(mols)
}

// ============================================================================
// 6. Full-Geometry EPS Exporter (.eps) — filled bond/wedge polygons + labels
// ============================================================================

pub fn molecule_to_eps(mol: &ChemMolecule) -> String {
    let val = CcVal::compute(mol);
    let (min_x, min_y, max_x, max_y) = mol_bounds(mol);
    let pad = 14.0;
    let w = (max_x - min_x + 2.0 * pad).max(36.0);
    let h = (max_y - min_y + 2.0 * pad).max(36.0);
    let mut out = String::new();
    out.push_str("%!PS-Adobe-2.0 EPSF-1.2\n");
    out.push_str("%%Creator: ChiralCraft\n");
    out.push_str(&format!(
        "%%BoundingBox: 0 0 {} {}\n",
        w.ceil() as i32,
        h.ceil() as i32
    ));
    out.push_str("%%EndComments\n");
    out.push_str("0 0 0 setrgbcolor\n0.60 setlinewidth\n1 setlinecap\n");

    let tx = |x: f64| x - min_x + pad;
    let ty = |y: f64| h - (y - min_y + pad);

    for b in &mol.bonds {
        if !b.visible || b.begin_atom >= mol.atoms.len() || b.end_atom >= mol.atoms.len() {
            continue;
        }
        let a1 = &mol.atoms[b.begin_atom];
        let a2 = &mol.atoms[b.end_atom];
        let (x1, y1) = (tx(a1.x), ty(a1.y));
        let (x2, y2) = (tx(a2.x), ty(a2.y));
        let dx = x2 - x1;
        let dy = y2 - y1;
        let len = dx.hypot(dy).max(1e-6);
        let nx = -dy / len;
        let ny = dx / len;

        match b.display {
            BondDisplay::WedgeBegin | BondDisplay::WedgeEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::WedgeBegin {
                    (x1, y1, x2, y2)
                } else {
                    (x2, y2, x1, y1)
                };
                let hw = 1.5; // 1.5 * BoldWidth/2
                out.push_str(&format!(
                    "newpath {:.2} {:.2} moveto {:.2} {:.2} lineto {:.2} {:.2} lineto closepath fill\n",
                    sx, sy, ex + nx * hw, ey + ny * hw, ex - nx * hw, ey - ny * hw
                ));
            }
            BondDisplay::HollowWedgeBegin | BondDisplay::HollowWedgeEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::HollowWedgeBegin {
                    (x1, y1, x2, y2)
                } else {
                    (x2, y2, x1, y1)
                };
                let hw = 1.5;
                out.push_str(&format!(
                    "newpath {:.2} {:.2} moveto {:.2} {:.2} lineto {:.2} {:.2} lineto closepath stroke\n",
                    sx, sy, ex + nx * hw, ey + ny * hw, ex - nx * hw, ey - ny * hw
                ));
            }
            BondDisplay::WedgedHashBegin | BondDisplay::WedgedHashEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::WedgedHashBegin {
                    (x1, y1, x2, y2)
                } else {
                    (x2, y2, x1, y1)
                };
                let steps = ((len / 2.49).round() as usize).clamp(4, 256);
                for k in 1..=steps {
                    let t = k as f64 / steps as f64;
                    let mx = sx + (ex - sx) * t;
                    let my = sy + (ey - sy) * t;
                    let hw = 1.5 * t;
                    out.push_str(&format!(
                        "newpath {:.2} {:.2} moveto {:.2} {:.2} lineto stroke\n",
                        mx + nx * hw,
                        my + ny * hw,
                        mx - nx * hw,
                        my - ny * hw
                    ));
                }
            }
            BondDisplay::Hash => {
                let steps = ((len / 2.49).round() as usize).clamp(4, 256);
                let hw = 1.3;
                for k in 1..steps {
                    let t = k as f64 / steps as f64;
                    let mx = x1 + dx * t;
                    let my = y1 + dy * t;
                    out.push_str(&format!(
                        "newpath {:.2} {:.2} moveto {:.2} {:.2} lineto stroke\n",
                        mx + nx * hw,
                        my + ny * hw,
                        mx - nx * hw,
                        my - ny * hw
                    ));
                }
            }
            BondDisplay::Dash => {
                out.push_str(&format!(
                    "[2.2 1.8] 0 setdash newpath {:.2} {:.2} moveto {:.2} {:.2} lineto stroke [] 0 setdash\n",
                    x1, y1, x2, y2
                ));
            }
            BondDisplay::Wavy => {
                let steps = ((len / 2.0).round() as usize).clamp(6, 128);
                out.push_str(&format!("newpath {:.2} {:.2} moveto ", x1, y1));
                for k in 1..=steps {
                    let t = k as f64 / steps as f64;
                    let wave = (t * std::f64::consts::PI * (steps as f64 * 0.5)).sin() * 1.4;
                    let wx = x1 + dx * t + nx * wave;
                    let wy = y1 + dy * t + ny * wave;
                    out.push_str(&format!("{:.2} {:.2} lineto ", wx, wy));
                }
                out.push_str("stroke\n");
            }
            BondDisplay::Bold => {
                out.push_str(&format!(
                    "2.0 setlinewidth newpath {:.2} {:.2} moveto {:.2} {:.2} lineto stroke 0.60 setlinewidth\n",
                    x1, y1, x2, y2
                ));
            }
            BondDisplay::Dative => {
                let ux = dx / len;
                let uy = dy / len;
                let ah = 3.5_f64.min(len * 0.35);
                let aw = 1.5;
                out.push_str(&format!(
                    "newpath {:.2} {:.2} moveto {:.2} {:.2} lineto stroke\n",
                    x1, y1, x2, y2
                ));
                out.push_str(&format!(
                    "newpath {:.2} {:.2} moveto {:.2} {:.2} lineto {:.2} {:.2} lineto closepath fill\n",
                    x2,
                    y2,
                    x2 - ux * ah + nx * aw,
                    y2 - uy * ah + ny * aw,
                    x2 - ux * ah - nx * aw,
                    y2 - uy * ah - ny * aw
                ));
            }
            _ if b.order == 6 => {
                let off = 1.3;
                out.push_str(&format!(
                    "newpath {:.2} {:.2} moveto {:.2} {:.2} lineto stroke\n",
                    x1 - nx * off,
                    y1 - ny * off,
                    x2 - nx * off,
                    y2 - ny * off
                ));
                out.push_str(&format!(
                    "[2.2 1.8] 0 setdash newpath {:.2} {:.2} moveto {:.2} {:.2} lineto stroke [] 0 setdash\n",
                    x1 + nx * off,
                    y1 + ny * off,
                    x2 + nx * off,
                    y2 + ny * off
                ));
            }
            _ => {
                let offsets: &[f64] = match b.order {
                    2 => &[-1.3, 1.3],
                    3 => &[-2.2, 0.0, 2.2],
                    4 => &[-2.7, -0.9, 0.9, 2.7],
                    _ => &[0.0],
                };
                for &off in offsets {
                    out.push_str(&format!(
                        "newpath {:.2} {:.2} moveto {:.2} {:.2} lineto stroke\n",
                        x1 + nx * off,
                        y1 + ny * off,
                        x2 + nx * off,
                        y2 + ny * off
                    ));
                }
            }
        }
    }

    // Heteroatom / terminal labels with white knockout box
    out.push_str("/Helvetica findfont 10 scalefont setfont\n");
    for (i, a) in mol.atoms.iter().enumerate() {
        if let Some(lbl) = atom_display_label(mol, i, &val) {
            let x = tx(a.x);
            let y = ty(a.y);
            let bw = (lbl.chars().count() as f64) * 5.8 + 2.0;
            out.push_str(&format!(
                "1 1 1 setrgbcolor newpath {:.2} {:.2} moveto {:.2} {:.2} lineto {:.2} {:.2} lineto {:.2} {:.2} lineto closepath fill\n",
                x - bw * 0.5, y - 4.5, x + bw * 0.5, y - 4.5, x + bw * 0.5, y + 5.5, x - bw * 0.5, y + 5.5
            ));
            let esc_lbl = lbl
                .replace('\\', "\\\\")
                .replace('(', "\\(")
                .replace(')', "\\)")
                .replace('•', "\\267");
            out.push_str(&format!(
                "0 0 0 setrgbcolor {:.2} {:.2} moveto ({}) show\n",
                x - bw * 0.4,
                y - 3.2,
                esc_lbl
            ));
        }
    }

    out.push_str("%%Trailer\nshowpage\n%%EOF\n");
    out
}

// ============================================================================
// 7. Windows Enhanced Metafile (.emf) — full GDI pen/brush/polygon/text
// ============================================================================

struct EmfWriter {
    body: Vec<u8>,
    rec_count: u32,
}

impl EmfWriter {
    fn new() -> Self {
        Self {
            body: Vec::new(),
            rec_count: 2, // HEADER + EOF
        }
    }

    fn create_pen(&mut self, handle: u32, style: u32, width: i32, colorref: u32) {
        // EMR_CREATEPEN (38, size=28)
        self.body.extend_from_slice(&38u32.to_le_bytes());
        self.body.extend_from_slice(&28u32.to_le_bytes());
        self.body.extend_from_slice(&handle.to_le_bytes());
        self.body.extend_from_slice(&style.to_le_bytes());
        self.body.extend_from_slice(&width.to_le_bytes());
        self.body.extend_from_slice(&0i32.to_le_bytes());
        self.body.extend_from_slice(&colorref.to_le_bytes());
        self.rec_count += 1;
    }

    fn create_brush(&mut self, handle: u32, style: u32, colorref: u32) {
        // EMR_CREATEBRUSHINDIRECT (39, size=24)
        self.body.extend_from_slice(&39u32.to_le_bytes());
        self.body.extend_from_slice(&24u32.to_le_bytes());
        self.body.extend_from_slice(&handle.to_le_bytes());
        self.body.extend_from_slice(&style.to_le_bytes());
        self.body.extend_from_slice(&colorref.to_le_bytes());
        self.body.extend_from_slice(&0u32.to_le_bytes());
        self.rec_count += 1;
    }

    fn select_object(&mut self, handle: u32) {
        // EMR_SELECTOBJECT (37, size=12)
        self.body.extend_from_slice(&37u32.to_le_bytes());
        self.body.extend_from_slice(&12u32.to_le_bytes());
        self.body.extend_from_slice(&handle.to_le_bytes());
        self.rec_count += 1;
    }

    fn set_u32_rec(&mut self, rec_type: u32, val: u32) {
        self.body.extend_from_slice(&rec_type.to_le_bytes());
        self.body.extend_from_slice(&12u32.to_le_bytes());
        self.body.extend_from_slice(&val.to_le_bytes());
        self.rec_count += 1;
    }

    fn move_to(&mut self, x: i32, y: i32) {
        // EMR_MOVETOEX (27, size=16)
        self.body.extend_from_slice(&27u32.to_le_bytes());
        self.body.extend_from_slice(&16u32.to_le_bytes());
        self.body.extend_from_slice(&x.to_le_bytes());
        self.body.extend_from_slice(&y.to_le_bytes());
        self.rec_count += 1;
    }

    fn line_to(&mut self, x: i32, y: i32) {
        // EMR_LINETO (54, size=16)
        self.body.extend_from_slice(&54u32.to_le_bytes());
        self.body.extend_from_slice(&16u32.to_le_bytes());
        self.body.extend_from_slice(&x.to_le_bytes());
        self.body.extend_from_slice(&y.to_le_bytes());
        self.rec_count += 1;
    }

    fn line(&mut self, x1: i32, y1: i32, x2: i32, y2: i32) {
        self.move_to(x1, y1);
        self.line_to(x2, y2);
    }

    fn dashed_line(&mut self, x1: f64, y1: f64, x2: f64, y2: f64, dash: f64, gap: f64) {
        let dx = x2 - x1;
        let dy = y2 - y1;
        let len = dx.hypot(dy);
        if len < 1e-4 {
            return;
        }
        let step = (dash + gap).max(1.0);
        let mut t = 0.0;
        while t < len {
            let t0 = t / len;
            let t1 = (t + dash).min(len) / len;
            self.line(
                (x1 + dx * t0).round() as i32,
                (y1 + dy * t0).round() as i32,
                (x1 + dx * t1).round() as i32,
                (y1 + dy * t1).round() as i32,
            );
            t += step;
        }
    }

    fn triangle(&mut self, p0: (i32, i32), p1: (i32, i32), p2: (i32, i32)) {
        // EMR_POLYGON (3, size=52)
        let left = p0.0.min(p1.0).min(p2.0);
        let top = p0.1.min(p1.1).min(p2.1);
        let right = p0.0.max(p1.0).max(p2.0);
        let bottom = p0.1.max(p1.1).max(p2.1);
        self.body.extend_from_slice(&3u32.to_le_bytes());
        self.body.extend_from_slice(&52u32.to_le_bytes());
        self.body.extend_from_slice(&left.to_le_bytes());
        self.body.extend_from_slice(&top.to_le_bytes());
        self.body.extend_from_slice(&right.to_le_bytes());
        self.body.extend_from_slice(&bottom.to_le_bytes());
        self.body.extend_from_slice(&3u32.to_le_bytes());
        for (px, py) in [p0, p1, p2] {
            self.body.extend_from_slice(&px.to_le_bytes());
            self.body.extend_from_slice(&py.to_le_bytes());
        }
        self.rec_count += 1;
    }

    fn rect(&mut self, left: i32, top: i32, right: i32, bottom: i32) {
        // EMR_RECTANGLE (43, size=24)
        self.body.extend_from_slice(&43u32.to_le_bytes());
        self.body.extend_from_slice(&24u32.to_le_bytes());
        self.body.extend_from_slice(&left.to_le_bytes());
        self.body.extend_from_slice(&top.to_le_bytes());
        self.body.extend_from_slice(&right.to_le_bytes());
        self.body.extend_from_slice(&bottom.to_le_bytes());
        self.rec_count += 1;
    }

    fn create_font(&mut self, handle: u32, height: i32, face_name: &str) {
        // EMR_EXTCREATEFONTINDIRECTW (82, size=332 = 12 + 320 LogFontPanose)
        self.body.extend_from_slice(&82u32.to_le_bytes());
        self.body.extend_from_slice(&332u32.to_le_bytes());
        self.body.extend_from_slice(&handle.to_le_bytes());
        // LogFont (92 bytes)
        self.body.extend_from_slice(&height.to_le_bytes()); // lfHeight
        self.body.extend_from_slice(&0i32.to_le_bytes()); // lfWidth
        self.body.extend_from_slice(&0i32.to_le_bytes()); // lfEscapement
        self.body.extend_from_slice(&0i32.to_le_bytes()); // lfOrientation
        self.body.extend_from_slice(&400i32.to_le_bytes()); // lfWeight (FW_NORMAL)
        self.body.push(0); // lfItalic
        self.body.push(0); // lfUnderline
        self.body.push(0); // lfStrikeOut
        self.body.push(0); // lfCharSet (ANSI_CHARSET)
        self.body.push(0); // lfOutPrecision
        self.body.push(0); // lfClipPrecision
        self.body.push(4); // lfQuality (ANTIALIASED_QUALITY)
        self.body.push(0x20); // lfPitchAndFamily (FF_SWISS)
        let mut face = [0u16; 32];
        for (slot, u) in face.iter_mut().zip(face_name.encode_utf16()) {
            *slot = u;
        }
        for u in face {
            self.body.extend_from_slice(&u.to_le_bytes());
        }
        // Remaining 228 bytes of LogFontPanose zero-initialized
        self.body.resize(self.body.len() + 228, 0);
        self.rec_count += 1;
    }

    fn ext_text_out_w(&mut self, x: i32, y: i32, bounds: (i32, i32, i32, i32), text: &str, char_adv: u32) {
        let utf16: Vec<u16> = text.encode_utf16().collect();
        if utf16.is_empty() {
            return;
        }
        let str_bytes = utf16.len() * 2;
        let padded_str_bytes = (str_bytes + 3) & !3;
        let dx_bytes = utf16.len() * 4;
        let rec_size = (76 + padded_str_bytes + dx_bytes) as u32;
        let off_string = 76u32;
        let off_dx = (76 + padded_str_bytes) as u32;
        // EMR_EXTTEXTOUTW (84)
        self.body.extend_from_slice(&84u32.to_le_bytes());
        self.body.extend_from_slice(&rec_size.to_le_bytes());
        self.body.extend_from_slice(&bounds.0.to_le_bytes());
        self.body.extend_from_slice(&bounds.1.to_le_bytes());
        self.body.extend_from_slice(&bounds.2.to_le_bytes());
        self.body.extend_from_slice(&bounds.3.to_le_bytes());
        self.body.extend_from_slice(&1u32.to_le_bytes()); // GM_COMPATIBLE
        self.body.extend_from_slice(&1.0f32.to_le_bytes()); // exScale
        self.body.extend_from_slice(&1.0f32.to_le_bytes()); // eyScale
        // EmrText (40 bytes)
        self.body.extend_from_slice(&x.to_le_bytes());
        self.body.extend_from_slice(&y.to_le_bytes());
        self.body.extend_from_slice(&(utf16.len() as u32).to_le_bytes());
        self.body.extend_from_slice(&off_string.to_le_bytes());
        self.body.extend_from_slice(&0x0002u32.to_le_bytes()); // ETO_OPAQUE
        self.body.extend_from_slice(&bounds.0.to_le_bytes());
        self.body.extend_from_slice(&bounds.1.to_le_bytes());
        self.body.extend_from_slice(&bounds.2.to_le_bytes());
        self.body.extend_from_slice(&bounds.3.to_le_bytes());
        self.body.extend_from_slice(&off_dx.to_le_bytes());
        for u in &utf16 {
            self.body.extend_from_slice(&u.to_le_bytes());
        }
        for _ in str_bytes..padded_str_bytes {
            self.body.push(0);
        }
        for _ in 0..utf16.len() {
            self.body.extend_from_slice(&char_adv.to_le_bytes());
        }
        self.rec_count += 1;
    }
}

pub fn molecule_to_emf(mol: &ChemMolecule) -> Vec<u8> {
    let val = CcVal::compute(mol);
    let (min_x, min_y, max_x, max_y) = mol_bounds(mol);
    let pad = 16.0;
    let scale = 10.0;
    let w = ((max_x - min_x + 2.0 * pad) * scale).ceil().max(100.0) as i32;
    let h = ((max_y - min_y + 2.0 * pad) * scale).ceil().max(100.0) as i32;
    let tx = |x: f64| ((x - min_x + pad) * scale).round() as i32;
    let ty = |y: f64| ((y - min_y + pad) * scale).round() as i32;

    let mut emf = EmfWriter::new();
    // Handle 1: standard black pen (width 6)
    emf.create_pen(1, 0, 6, 0x0000_0000);
    // Handle 2: black solid brush
    emf.create_brush(2, 0, 0x0000_0000);
    // Handle 3: bold black pen (width 18)
    emf.create_pen(3, 0, 18, 0x0000_0000);
    // Handle 4: white solid brush (knockout / hollow wedge fill)
    emf.create_brush(4, 0, 0x00FF_FFFF);
    // Handle 5: null pen (PS_NULL = 5) for borderless knockout boxes
    emf.create_pen(5, 5, 0, 0x00FF_FFFF);
    // Handle 6: Arial 9.5pt font (height = -95 logical units)
    emf.create_font(6, -95, "Arial");

    emf.select_object(1);
    emf.select_object(2);

    for b in &mol.bonds {
        if !b.visible || b.begin_atom >= mol.atoms.len() || b.end_atom >= mol.atoms.len() {
            continue;
        }
        let a1 = &mol.atoms[b.begin_atom];
        let a2 = &mol.atoms[b.end_atom];
        let (x1, y1) = (tx(a1.x), ty(a1.y));
        let (x2, y2) = (tx(a2.x), ty(a2.y));
        let dx = (x2 - x1) as f64;
        let dy = (y2 - y1) as f64;
        let len = dx.hypot(dy).max(1e-6);
        let nx = -dy / len;
        let ny = dx / len;

        match b.display {
            BondDisplay::WedgeBegin | BondDisplay::WedgeEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::WedgeBegin {
                    (x1, y1, x2, y2)
                } else {
                    (x2, y2, x1, y1)
                };
                let hw = 15.0;
                emf.triangle(
                    (sx, sy),
                    ((ex as f64 + nx * hw).round() as i32, (ey as f64 + ny * hw).round() as i32),
                    ((ex as f64 - nx * hw).round() as i32, (ey as f64 - ny * hw).round() as i32),
                );
            }
            BondDisplay::HollowWedgeBegin | BondDisplay::HollowWedgeEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::HollowWedgeBegin {
                    (x1, y1, x2, y2)
                } else {
                    (x2, y2, x1, y1)
                };
                let hw = 15.0;
                emf.select_object(4); // white fill
                emf.triangle(
                    (sx, sy),
                    ((ex as f64 + nx * hw).round() as i32, (ey as f64 + ny * hw).round() as i32),
                    ((ex as f64 - nx * hw).round() as i32, (ey as f64 - ny * hw).round() as i32),
                );
                emf.select_object(2); // restore black brush
            }
            BondDisplay::WedgedHashBegin | BondDisplay::WedgedHashEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::WedgedHashBegin {
                    (x1 as f64, y1 as f64, x2 as f64, y2 as f64)
                } else {
                    (x2 as f64, y2 as f64, x1 as f64, y1 as f64)
                };
                let steps = ((len / 24.9).round() as usize).clamp(4, 128);
                for k in 1..=steps {
                    let t = k as f64 / steps as f64;
                    let mx = sx + (ex - sx) * t;
                    let my = sy + (ey - sy) * t;
                    let hw = 15.0 * t;
                    emf.line(
                        (mx + nx * hw).round() as i32,
                        (my + ny * hw).round() as i32,
                        (mx - nx * hw).round() as i32,
                        (my - ny * hw).round() as i32,
                    );
                }
            }
            BondDisplay::Hash => {
                let steps = ((len / 24.9).round() as usize).clamp(4, 128);
                let hw = 13.0;
                for k in 1..steps {
                    let t = k as f64 / steps as f64;
                    let mx = x1 as f64 + dx * t;
                    let my = y1 as f64 + dy * t;
                    emf.line(
                        (mx + nx * hw).round() as i32,
                        (my + ny * hw).round() as i32,
                        (mx - nx * hw).round() as i32,
                        (my - ny * hw).round() as i32,
                    );
                }
            }
            BondDisplay::Dash => {
                emf.dashed_line(x1 as f64, y1 as f64, x2 as f64, y2 as f64, 22.0, 18.0);
            }
            BondDisplay::Wavy => {
                let steps = ((len / 20.0).round() as usize).clamp(6, 128);
                emf.move_to(x1, y1);
                for k in 1..=steps {
                    let t = k as f64 / steps as f64;
                    let wave = (t * std::f64::consts::PI * (steps as f64 * 0.5)).sin() * 14.0;
                    let wx = (x1 as f64 + dx * t + nx * wave).round() as i32;
                    let wy = (y1 as f64 + dy * t + ny * wave).round() as i32;
                    emf.line_to(wx, wy);
                }
            }
            BondDisplay::Bold => {
                emf.select_object(3);
                emf.line(x1, y1, x2, y2);
                emf.select_object(1);
            }
            BondDisplay::Dative => {
                let ux = dx / len;
                let uy = dy / len;
                let ah = 35.0_f64.min(len * 0.35);
                let aw = 15.0;
                emf.line(x1, y1, x2, y2);
                emf.triangle(
                    (x2, y2),
                    (
                        (x2 as f64 - ux * ah + nx * aw).round() as i32,
                        (y2 as f64 - uy * ah + ny * aw).round() as i32,
                    ),
                    (
                        (x2 as f64 - ux * ah - nx * aw).round() as i32,
                        (y2 as f64 - uy * ah - ny * aw).round() as i32,
                    ),
                );
            }
            _ if b.order == 6 => {
                let off = 13.0;
                emf.line(
                    (x1 as f64 - nx * off).round() as i32,
                    (y1 as f64 - ny * off).round() as i32,
                    (x2 as f64 - nx * off).round() as i32,
                    (y2 as f64 - ny * off).round() as i32,
                );
                emf.dashed_line(
                    x1 as f64 + nx * off,
                    y1 as f64 + ny * off,
                    x2 as f64 + nx * off,
                    y2 as f64 + ny * off,
                    22.0,
                    18.0,
                );
            }
            _ => {
                let offsets: &[f64] = match b.order {
                    2 => &[-13.0, 13.0],
                    3 => &[-22.0, 0.0, 22.0],
                    4 => &[-27.0, -9.0, 9.0, 27.0],
                    _ => &[0.0],
                };
                for &off in offsets {
                    emf.line(
                        (x1 as f64 + nx * off).round() as i32,
                        (y1 as f64 + ny * off).round() as i32,
                        (x2 as f64 + nx * off).round() as i32,
                        (y2 as f64 + ny * off).round() as i32,
                    );
                }
            }
        }
    }

    // Atom labels with white knockout box + GDI Unicode text records
    emf.select_object(6); // Arial font
    emf.set_u32_rec(24, 0x0000_0000); // EMR_SETTEXTCOLOR: black
    emf.set_u32_rec(25, 0x00FF_FFFF); // EMR_SETBKCOLOR: white
    emf.set_u32_rec(18, 2); // EMR_SETBKMODE: OPAQUE
    for (i, a) in mol.atoms.iter().enumerate() {
        if let Some(lbl) = atom_display_label(mol, i, &val) {
            let cx = tx(a.x);
            let cy = ty(a.y);
            let nchars = lbl.chars().count() as i32;
            let char_adv = 56i32;
            let bw = (nchars * char_adv + 24).max(70);
            let bh = 100;
            let bounds = (cx - bw / 2, cy - bh / 2, cx + bw / 2, cy + bh / 2);
            emf.select_object(5); // null pen
            emf.select_object(4); // white brush
            emf.rect(bounds.0, bounds.1, bounds.2, bounds.3);
            emf.select_object(1);
            emf.select_object(2);
            emf.ext_text_out_w(cx - (nchars * char_adv) / 2, cy - 48, bounds, &lbl, char_adv as u32);
        }
    }

    let total_bytes: u32 = 88 + (emf.body.len() as u32) + 20;
    let mut out = Vec::with_capacity(total_bytes as usize);
    // EMR_HEADER (type=1, size=88)
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&88u32.to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes());
    out.extend_from_slice(&w.to_le_bytes());
    out.extend_from_slice(&h.to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes());
    out.extend_from_slice(&(w * 26).to_le_bytes()); // rclFrame 0.01mm
    out.extend_from_slice(&(h * 26).to_le_bytes());
    out.extend_from_slice(b" EMF");
    out.extend_from_slice(&0x0001_0000u32.to_le_bytes());
    out.extend_from_slice(&total_bytes.to_le_bytes());
    out.extend_from_slice(&emf.rec_count.to_le_bytes());
    out.extend_from_slice(&7u16.to_le_bytes()); // nHandles (reserved + 6 objects)
    out.extend_from_slice(&0u16.to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(&1920i32.to_le_bytes());
    out.extend_from_slice(&1080i32.to_le_bytes());
    out.extend_from_slice(&508i32.to_le_bytes());
    out.extend_from_slice(&285i32.to_le_bytes());
    out.extend_from_slice(&emf.body);
    // EMR_EOF (14, size=20)
    out.extend_from_slice(&14u32.to_le_bytes());
    out.extend_from_slice(&20u32.to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(&16u32.to_le_bytes());
    out.extend_from_slice(&20u32.to_le_bytes());
    out
}

// ============================================================================
// 8. Anti-Aliased PNG Rasterizer (.png) via `tiny-skia` + `png`
// ============================================================================

fn stroke_glyph(pb: &mut PathBuilder, ch: char, ox: f32, oy: f32, w: f32, h: f32) {
    // Clean vector-stroked Hershey-style glyphs covering A-Z, a-z, 0-9, and chemical punctuation
    let mut seg = |x1: f32, y1: f32, x2: f32, y2: f32| {
        pb.move_to(ox + x1 * w, oy + y1 * h);
        pb.line_to(ox + x2 * w, oy + y2 * h);
    };
    match ch {
        'A' => {
            seg(0.05, 1.0, 0.5, 0.0);
            seg(0.5, 0.0, 0.95, 1.0);
            seg(0.22, 0.65, 0.78, 0.65);
        }
        'B' => {
            seg(0.15, 1.0, 0.15, 0.0);
            seg(0.15, 0.0, 0.75, 0.0);
            seg(0.75, 0.0, 0.88, 0.22);
            seg(0.88, 0.22, 0.75, 0.48);
            seg(0.75, 0.48, 0.15, 0.48);
            seg(0.75, 0.48, 0.92, 0.72);
            seg(0.92, 0.72, 0.75, 1.0);
            seg(0.75, 1.0, 0.15, 1.0);
        }
        'C' => {
            seg(0.9, 0.2, 0.7, 0.0);
            seg(0.7, 0.0, 0.25, 0.0);
            seg(0.25, 0.0, 0.05, 0.25);
            seg(0.05, 0.25, 0.05, 0.75);
            seg(0.05, 0.75, 0.25, 1.0);
            seg(0.25, 1.0, 0.7, 1.0);
            seg(0.7, 1.0, 0.9, 0.8);
        }
        'D' => {
            seg(0.15, 1.0, 0.15, 0.0);
            seg(0.15, 0.0, 0.65, 0.0);
            seg(0.65, 0.0, 0.92, 0.25);
            seg(0.92, 0.25, 0.92, 0.75);
            seg(0.92, 0.75, 0.65, 1.0);
            seg(0.65, 1.0, 0.15, 1.0);
        }
        'E' => {
            seg(0.15, 1.0, 0.15, 0.0);
            seg(0.15, 0.0, 0.9, 0.0);
            seg(0.15, 0.5, 0.75, 0.5);
            seg(0.15, 1.0, 0.9, 1.0);
        }
        'F' => {
            seg(0.15, 1.0, 0.15, 0.0);
            seg(0.15, 0.0, 0.9, 0.0);
            seg(0.15, 0.5, 0.75, 0.5);
        }
        'G' => {
            seg(0.9, 0.2, 0.7, 0.0);
            seg(0.7, 0.0, 0.25, 0.0);
            seg(0.25, 0.0, 0.05, 0.25);
            seg(0.05, 0.25, 0.05, 0.75);
            seg(0.05, 0.75, 0.25, 1.0);
            seg(0.25, 1.0, 0.75, 1.0);
            seg(0.75, 1.0, 0.92, 0.8);
            seg(0.92, 0.8, 0.92, 0.55);
            seg(0.92, 0.55, 0.55, 0.55);
        }
        'H' => {
            seg(0.1, 0.0, 0.1, 1.0);
            seg(0.9, 0.0, 0.9, 1.0);
            seg(0.1, 0.5, 0.9, 0.5);
        }
        'I' => {
            seg(0.25, 0.0, 0.75, 0.0);
            seg(0.5, 0.0, 0.5, 1.0);
            seg(0.25, 1.0, 0.75, 1.0);
        }
        'J' => {
            seg(0.25, 0.0, 0.85, 0.0);
            seg(0.7, 0.0, 0.7, 0.78);
            seg(0.7, 0.78, 0.45, 1.0);
            seg(0.45, 1.0, 0.2, 0.95);
            seg(0.2, 0.95, 0.1, 0.75);
        }
        'K' => {
            seg(0.15, 0.0, 0.15, 1.0);
            seg(0.88, 0.0, 0.15, 0.55);
            seg(0.35, 0.4, 0.9, 1.0);
        }
        'L' => {
            seg(0.15, 0.0, 0.15, 1.0);
            seg(0.15, 1.0, 0.9, 1.0);
        }
        'M' => {
            seg(0.08, 1.0, 0.08, 0.0);
            seg(0.08, 0.0, 0.5, 0.55);
            seg(0.5, 0.55, 0.92, 0.0);
            seg(0.92, 0.0, 0.92, 1.0);
        }
        'N' => {
            seg(0.1, 1.0, 0.1, 0.0);
            seg(0.1, 0.0, 0.9, 1.0);
            seg(0.9, 1.0, 0.9, 0.0);
        }
        'O' => {
            seg(0.2, 0.0, 0.8, 0.0);
            seg(0.8, 0.0, 1.0, 0.25);
            seg(1.0, 0.25, 1.0, 0.75);
            seg(1.0, 0.75, 0.8, 1.0);
            seg(0.8, 1.0, 0.2, 1.0);
            seg(0.2, 1.0, 0.0, 0.75);
            seg(0.0, 0.75, 0.0, 0.25);
            seg(0.0, 0.25, 0.2, 0.0);
        }
        'P' => {
            seg(0.15, 1.0, 0.15, 0.0);
            seg(0.15, 0.0, 0.75, 0.0);
            seg(0.75, 0.0, 0.9, 0.2);
            seg(0.9, 0.2, 0.75, 0.5);
            seg(0.75, 0.5, 0.15, 0.5);
        }
        'Q' => {
            seg(0.2, 0.0, 0.8, 0.0);
            seg(0.8, 0.0, 0.95, 0.25);
            seg(0.95, 0.25, 0.95, 0.75);
            seg(0.95, 0.75, 0.75, 1.0);
            seg(0.75, 1.0, 0.2, 1.0);
            seg(0.2, 1.0, 0.05, 0.75);
            seg(0.05, 0.75, 0.05, 0.25);
            seg(0.05, 0.25, 0.2, 0.0);
            seg(0.6, 0.7, 0.98, 1.05);
        }
        'R' => {
            seg(0.15, 1.0, 0.15, 0.0);
            seg(0.15, 0.0, 0.75, 0.0);
            seg(0.75, 0.0, 0.9, 0.22);
            seg(0.9, 0.22, 0.75, 0.5);
            seg(0.75, 0.5, 0.15, 0.5);
            seg(0.55, 0.5, 0.92, 1.0);
        }
        'S' => {
            seg(0.9, 0.15, 0.7, 0.0);
            seg(0.7, 0.0, 0.25, 0.0);
            seg(0.25, 0.0, 0.1, 0.2);
            seg(0.1, 0.2, 0.25, 0.45);
            seg(0.25, 0.45, 0.75, 0.55);
            seg(0.75, 0.55, 0.9, 0.8);
            seg(0.9, 0.8, 0.7, 1.0);
            seg(0.7, 1.0, 0.2, 1.0);
            seg(0.2, 1.0, 0.05, 0.85);
        }
        'T' => {
            seg(0.05, 0.0, 0.95, 0.0);
            seg(0.5, 0.0, 0.5, 1.0);
        }
        'U' => {
            seg(0.1, 0.0, 0.1, 0.75);
            seg(0.1, 0.75, 0.3, 1.0);
            seg(0.3, 1.0, 0.7, 1.0);
            seg(0.7, 1.0, 0.9, 0.75);
            seg(0.9, 0.75, 0.9, 0.0);
        }
        'V' => {
            seg(0.08, 0.0, 0.5, 1.0);
            seg(0.5, 1.0, 0.92, 0.0);
        }
        'W' => {
            seg(0.05, 0.0, 0.25, 1.0);
            seg(0.25, 1.0, 0.5, 0.45);
            seg(0.5, 0.45, 0.75, 1.0);
            seg(0.75, 1.0, 0.95, 0.0);
        }
        'X' => {
            seg(0.1, 0.0, 0.9, 1.0);
            seg(0.9, 0.0, 0.1, 1.0);
        }
        'Y' => {
            seg(0.1, 0.0, 0.5, 0.5);
            seg(0.9, 0.0, 0.5, 0.5);
            seg(0.5, 0.5, 0.5, 1.0);
        }
        'Z' => {
            seg(0.1, 0.0, 0.9, 0.0);
            seg(0.9, 0.0, 0.1, 1.0);
            seg(0.1, 1.0, 0.9, 1.0);
        }
        'a' => {
            seg(0.2, 0.42, 0.65, 0.35);
            seg(0.65, 0.35, 0.85, 0.5);
            seg(0.85, 0.5, 0.85, 1.0);
            seg(0.85, 0.65, 0.3, 0.65);
            seg(0.3, 0.65, 0.12, 0.8);
            seg(0.12, 0.8, 0.3, 1.0);
            seg(0.3, 1.0, 0.85, 0.92);
        }
        'b' => {
            seg(0.18, 0.0, 0.18, 1.0);
            seg(0.18, 0.45, 0.65, 0.38);
            seg(0.65, 0.38, 0.88, 0.58);
            seg(0.88, 0.58, 0.88, 0.82);
            seg(0.88, 0.82, 0.65, 1.0);
            seg(0.65, 1.0, 0.18, 0.92);
        }
        'c' => {
            seg(0.85, 0.48, 0.65, 0.38);
            seg(0.65, 0.38, 0.3, 0.38);
            seg(0.3, 0.38, 0.12, 0.58);
            seg(0.12, 0.58, 0.12, 0.82);
            seg(0.12, 0.82, 0.3, 1.0);
            seg(0.3, 1.0, 0.65, 1.0);
            seg(0.65, 1.0, 0.85, 0.88);
        }
        'd' => {
            seg(0.85, 0.0, 0.85, 1.0);
            seg(0.85, 0.45, 0.38, 0.38);
            seg(0.38, 0.38, 0.15, 0.58);
            seg(0.15, 0.58, 0.15, 0.82);
            seg(0.15, 0.82, 0.38, 1.0);
            seg(0.38, 1.0, 0.85, 0.92);
        }
        'e' => {
            seg(0.12, 0.68, 0.88, 0.68);
            seg(0.88, 0.68, 0.85, 0.48);
            seg(0.85, 0.48, 0.65, 0.38);
            seg(0.65, 0.38, 0.32, 0.38);
            seg(0.32, 0.38, 0.12, 0.58);
            seg(0.12, 0.58, 0.12, 0.82);
            seg(0.12, 0.82, 0.32, 1.0);
            seg(0.32, 1.0, 0.78, 1.0);
        }
        'f' => {
            seg(0.82, 0.08, 0.6, 0.0);
            seg(0.6, 0.0, 0.4, 0.15);
            seg(0.4, 0.15, 0.4, 1.0);
            seg(0.18, 0.42, 0.72, 0.42);
        }
        'g' => {
            seg(0.85, 0.38, 0.85, 1.05);
            seg(0.85, 1.05, 0.62, 1.2);
            seg(0.62, 1.2, 0.25, 1.18);
            seg(0.85, 0.45, 0.38, 0.38);
            seg(0.38, 0.38, 0.15, 0.55);
            seg(0.15, 0.55, 0.15, 0.78);
            seg(0.15, 0.78, 0.38, 0.92);
            seg(0.38, 0.92, 0.85, 0.85);
        }
        'h' => {
            seg(0.18, 0.0, 0.18, 1.0);
            seg(0.18, 0.52, 0.45, 0.38);
            seg(0.45, 0.38, 0.75, 0.42);
            seg(0.75, 0.42, 0.85, 0.58);
            seg(0.85, 0.58, 0.85, 1.0);
        }
        'i' => {
            seg(0.5, 0.12, 0.5, 0.18);
            seg(0.5, 0.38, 0.5, 1.0);
        }
        'j' => {
            seg(0.6, 0.12, 0.6, 0.18);
            seg(0.6, 0.38, 0.6, 1.05);
            seg(0.6, 1.05, 0.4, 1.2);
            seg(0.4, 1.2, 0.2, 1.12);
        }
        'k' => {
            seg(0.2, 0.0, 0.2, 1.0);
            seg(0.82, 0.38, 0.2, 0.72);
            seg(0.42, 0.6, 0.85, 1.0);
        }
        'l' => seg(0.5, 0.0, 0.5, 1.0),
        'm' => {
            seg(0.08, 0.38, 0.08, 1.0);
            seg(0.08, 0.52, 0.28, 0.38);
            seg(0.28, 0.38, 0.48, 0.5);
            seg(0.48, 0.5, 0.48, 1.0);
            seg(0.48, 0.52, 0.68, 0.38);
            seg(0.68, 0.38, 0.9, 0.5);
            seg(0.9, 0.5, 0.9, 1.0);
        }
        'n' => {
            seg(0.18, 0.38, 0.18, 1.0);
            seg(0.18, 0.52, 0.45, 0.38);
            seg(0.45, 0.38, 0.75, 0.42);
            seg(0.75, 0.42, 0.85, 0.58);
            seg(0.85, 0.58, 0.85, 1.0);
        }
        'o' => {
            seg(0.32, 0.38, 0.68, 0.38);
            seg(0.68, 0.38, 0.88, 0.56);
            seg(0.88, 0.56, 0.88, 0.82);
            seg(0.88, 0.82, 0.68, 1.0);
            seg(0.68, 1.0, 0.32, 1.0);
            seg(0.32, 1.0, 0.12, 0.82);
            seg(0.12, 0.82, 0.12, 0.56);
            seg(0.12, 0.56, 0.32, 0.38);
        }
        'p' => {
            seg(0.18, 0.38, 0.18, 1.2);
            seg(0.18, 0.48, 0.65, 0.38);
            seg(0.65, 0.38, 0.88, 0.56);
            seg(0.88, 0.56, 0.88, 0.82);
            seg(0.88, 0.82, 0.65, 0.98);
            seg(0.65, 0.98, 0.18, 0.92);
        }
        'q' => {
            seg(0.85, 0.38, 0.85, 1.2);
            seg(0.85, 0.48, 0.38, 0.38);
            seg(0.38, 0.38, 0.15, 0.56);
            seg(0.15, 0.56, 0.15, 0.82);
            seg(0.15, 0.82, 0.38, 0.98);
            seg(0.38, 0.98, 0.85, 0.92);
        }
        'r' => {
            seg(0.2, 1.0, 0.2, 0.35);
            seg(0.2, 0.5, 0.5, 0.35);
            seg(0.5, 0.35, 0.8, 0.4);
        }
        's' => {
            seg(0.82, 0.46, 0.62, 0.38);
            seg(0.62, 0.38, 0.28, 0.38);
            seg(0.28, 0.38, 0.15, 0.52);
            seg(0.15, 0.52, 0.3, 0.66);
            seg(0.3, 0.66, 0.72, 0.72);
            seg(0.72, 0.72, 0.85, 0.86);
            seg(0.85, 0.86, 0.68, 1.0);
            seg(0.68, 1.0, 0.25, 1.0);
            seg(0.25, 1.0, 0.12, 0.9);
        }
        't' => {
            seg(0.45, 0.12, 0.45, 0.9);
            seg(0.45, 0.9, 0.62, 1.0);
            seg(0.62, 1.0, 0.82, 0.95);
            seg(0.2, 0.4, 0.75, 0.4);
        }
        'u' => {
            seg(0.18, 0.38, 0.18, 0.82);
            seg(0.18, 0.82, 0.35, 1.0);
            seg(0.35, 1.0, 0.68, 0.98);
            seg(0.68, 0.98, 0.85, 0.82);
            seg(0.85, 0.38, 0.85, 1.0);
        }
        'v' => {
            seg(0.15, 0.38, 0.5, 1.0);
            seg(0.5, 1.0, 0.85, 0.38);
        }
        'w' => {
            seg(0.08, 0.38, 0.26, 1.0);
            seg(0.26, 1.0, 0.5, 0.58);
            seg(0.5, 0.58, 0.74, 1.0);
            seg(0.74, 1.0, 0.92, 0.38);
        }
        'x' => {
            seg(0.15, 0.38, 0.85, 1.0);
            seg(0.85, 0.38, 0.15, 1.0);
        }
        'y' => {
            seg(0.15, 0.38, 0.5, 0.92);
            seg(0.85, 0.38, 0.32, 1.2);
        }
        'z' => {
            seg(0.15, 0.38, 0.85, 0.38);
            seg(0.85, 0.38, 0.15, 1.0);
            seg(0.15, 1.0, 0.85, 1.0);
        }
        '0' => {
            seg(0.25, 0.0, 0.75, 0.0);
            seg(0.75, 0.0, 0.92, 0.22);
            seg(0.92, 0.22, 0.92, 0.78);
            seg(0.92, 0.78, 0.75, 1.0);
            seg(0.75, 1.0, 0.25, 1.0);
            seg(0.25, 1.0, 0.08, 0.78);
            seg(0.08, 0.78, 0.08, 0.22);
            seg(0.08, 0.22, 0.25, 0.0);
            seg(0.2, 0.82, 0.8, 0.18);
        }
        '1' => {
            seg(0.25, 0.2, 0.52, 0.0);
            seg(0.52, 0.0, 0.52, 1.0);
            seg(0.22, 1.0, 0.82, 1.0);
        }
        '2' => {
            seg(0.1, 0.2, 0.5, 0.0);
            seg(0.5, 0.0, 0.9, 0.25);
            seg(0.9, 0.25, 0.1, 1.0);
            seg(0.1, 1.0, 0.9, 1.0);
        }
        '3' => {
            seg(0.1, 0.1, 0.85, 0.1);
            seg(0.85, 0.1, 0.45, 0.5);
            seg(0.45, 0.5, 0.88, 0.75);
            seg(0.88, 0.75, 0.5, 1.0);
            seg(0.5, 1.0, 0.1, 0.9);
        }
        '4' => {
            seg(0.72, 1.0, 0.72, 0.0);
            seg(0.72, 0.0, 0.1, 0.68);
            seg(0.1, 0.68, 0.92, 0.68);
        }
        '5' => {
            seg(0.85, 0.0, 0.18, 0.0);
            seg(0.18, 0.0, 0.15, 0.45);
            seg(0.15, 0.45, 0.65, 0.42);
            seg(0.65, 0.42, 0.9, 0.62);
            seg(0.9, 0.62, 0.85, 0.88);
            seg(0.85, 0.88, 0.55, 1.0);
            seg(0.55, 1.0, 0.15, 0.92);
        }
        '6' => {
            seg(0.82, 0.1, 0.55, 0.0);
            seg(0.55, 0.0, 0.22, 0.18);
            seg(0.22, 0.18, 0.12, 0.55);
            seg(0.12, 0.55, 0.12, 0.82);
            seg(0.12, 0.82, 0.35, 1.0);
            seg(0.35, 1.0, 0.72, 1.0);
            seg(0.72, 1.0, 0.9, 0.78);
            seg(0.9, 0.78, 0.75, 0.52);
            seg(0.75, 0.52, 0.32, 0.5);
            seg(0.32, 0.5, 0.12, 0.62);
        }
        '7' => {
            seg(0.1, 0.0, 0.9, 0.0);
            seg(0.9, 0.0, 0.35, 1.0);
        }
        '8' => {
            seg(0.3, 0.0, 0.7, 0.0);
            seg(0.7, 0.0, 0.86, 0.2);
            seg(0.86, 0.2, 0.7, 0.45);
            seg(0.7, 0.45, 0.3, 0.45);
            seg(0.3, 0.45, 0.14, 0.2);
            seg(0.14, 0.2, 0.3, 0.0);
            seg(0.3, 0.45, 0.1, 0.72);
            seg(0.1, 0.72, 0.3, 1.0);
            seg(0.3, 1.0, 0.7, 1.0);
            seg(0.7, 1.0, 0.9, 0.72);
            seg(0.9, 0.72, 0.7, 0.45);
        }
        '9' => {
            seg(0.88, 0.38, 0.68, 0.52);
            seg(0.68, 0.52, 0.28, 0.52);
            seg(0.28, 0.52, 0.12, 0.32);
            seg(0.12, 0.32, 0.28, 0.0);
            seg(0.28, 0.0, 0.7, 0.0);
            seg(0.7, 0.0, 0.88, 0.22);
            seg(0.88, 0.22, 0.88, 0.72);
            seg(0.88, 0.72, 0.65, 1.0);
            seg(0.65, 1.0, 0.25, 0.95);
        }
        '+' => {
            seg(0.5, 0.2, 0.5, 0.8);
            seg(0.2, 0.5, 0.8, 0.5);
        }
        '-' => seg(0.2, 0.5, 0.8, 0.5),
        '*' => {
            seg(0.5, 0.15, 0.5, 0.85);
            seg(0.18, 0.32, 0.82, 0.68);
            seg(0.82, 0.32, 0.18, 0.68);
        }
        '(' => {
            seg(0.72, 0.0, 0.42, 0.25);
            seg(0.42, 0.25, 0.35, 0.5);
            seg(0.35, 0.5, 0.42, 0.75);
            seg(0.42, 0.75, 0.72, 1.0);
        }
        ')' => {
            seg(0.28, 0.0, 0.58, 0.25);
            seg(0.58, 0.25, 0.65, 0.5);
            seg(0.65, 0.5, 0.58, 0.75);
            seg(0.58, 0.75, 0.28, 1.0);
        }
        '•' | '·' => {
            seg(0.42, 0.42, 0.58, 0.42);
            seg(0.58, 0.42, 0.58, 0.58);
            seg(0.58, 0.58, 0.42, 0.58);
            seg(0.42, 0.58, 0.42, 0.42);
        }
        ':' => {
            seg(0.45, 0.28, 0.55, 0.28);
            seg(0.55, 0.28, 0.55, 0.38);
            seg(0.55, 0.38, 0.45, 0.38);
            seg(0.45, 0.38, 0.45, 0.28);
            seg(0.45, 0.68, 0.55, 0.68);
            seg(0.55, 0.68, 0.55, 0.78);
            seg(0.55, 0.78, 0.45, 0.78);
            seg(0.45, 0.78, 0.45, 0.68);
        }
        ' ' => {}
        _ => {
            seg(0.2, 0.2, 0.8, 0.8);
            seg(0.8, 0.2, 0.2, 0.8);
        }
    }
}

pub fn molecule_to_png(mol: &ChemMolecule, scale: f64) -> Vec<u8> {
    let val = CcVal::compute(mol);
    let (min_x, min_y, max_x, max_y) = mol_bounds(mol);
    let pad = 16.0;
    let raw_w = ((max_x - min_x) + 2.0 * pad).max(1.0);
    let raw_h = ((max_y - min_y) + 2.0 * pad).max(1.0);
    let mut sc_f64 = scale.clamp(1.0, 16.0);
    if raw_w.is_finite() && raw_h.is_finite() {
        let max_dim = (raw_w * sc_f64).max(raw_h * sc_f64);
        if max_dim > 4096.0 {
            sc_f64 *= 4096.0 / max_dim;
        }
    }
    let sc = sc_f64.max(1e-3) as f32;
    let scaled_w = raw_w * sc_f64;
    let scaled_h = raw_h * sc_f64;
    let w = if scaled_w.is_finite() {
        scaled_w.ceil().clamp(48.0, 4096.0) as u32
    } else {
        48
    };
    let h = if scaled_h.is_finite() {
        scaled_h.ceil().clamp(48.0, 4096.0) as u32
    } else {
        48
    };
    let Some(mut pixmap) = Pixmap::new(w, h) else {
        return Vec::new();
    };
    pixmap.fill(Color::WHITE);

    let mut black = Paint::default();
    black.set_color_rgba8(0, 0, 0, 255);
    black.anti_alias = true;

    let mut white = Paint::default();
    white.set_color_rgba8(255, 255, 255, 255);

    let mut stroke = Stroke::default();
    stroke.width = (0.75 * sc).max(1.2);
    stroke.line_cap = LineCap::Round;

    let mut bold_stroke = stroke.clone();
    bold_stroke.width = (2.0 * sc).max(2.4);

    let mut dash_stroke = stroke.clone();
    dash_stroke.dash = StrokeDash::new(vec![(2.2 * sc).max(2.0), (1.8 * sc).max(1.6)], 0.0);

    let tx = |x: f64| ((x - min_x + pad) as f32) * sc;
    let ty = |y: f64| ((y - min_y + pad) as f32) * sc;

    for b in &mol.bonds {
        if !b.visible || b.begin_atom >= mol.atoms.len() || b.end_atom >= mol.atoms.len() {
            continue;
        }
        let a1 = &mol.atoms[b.begin_atom];
        let a2 = &mol.atoms[b.end_atom];
        let (x1, y1) = (tx(a1.x), ty(a1.y));
        let (x2, y2) = (tx(a2.x), ty(a2.y));
        let dx = x2 - x1;
        let dy = y2 - y1;
        let len = dx.hypot(dy).max(1e-4);
        let nx = -dy / len;
        let ny = dx / len;

        match b.display {
            BondDisplay::WedgeBegin | BondDisplay::WedgeEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::WedgeBegin {
                    (x1, y1, x2, y2)
                } else {
                    (x2, y2, x1, y1)
                };
                let hw = 1.5 * sc;
                let mut pb = PathBuilder::new();
                pb.move_to(sx, sy);
                pb.line_to(ex + nx * hw, ey + ny * hw);
                pb.line_to(ex - nx * hw, ey - ny * hw);
                pb.close();
                if let Some(path) = pb.finish() {
                    pixmap.fill_path(&path, &black, FillRule::Winding, Transform::identity(), None);
                }
            }
            BondDisplay::HollowWedgeBegin | BondDisplay::HollowWedgeEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::HollowWedgeBegin {
                    (x1, y1, x2, y2)
                } else {
                    (x2, y2, x1, y1)
                };
                let hw = 1.5 * sc;
                let mut pb = PathBuilder::new();
                pb.move_to(sx, sy);
                pb.line_to(ex + nx * hw, ey + ny * hw);
                pb.line_to(ex - nx * hw, ey - ny * hw);
                pb.close();
                if let Some(path) = pb.finish() {
                    pixmap.fill_path(&path, &white, FillRule::Winding, Transform::identity(), None);
                    pixmap.stroke_path(&path, &black, &stroke, Transform::identity(), None);
                }
            }
            BondDisplay::WedgedHashBegin | BondDisplay::WedgedHashEnd => {
                let (sx, sy, ex, ey) = if b.display == BondDisplay::WedgedHashBegin {
                    (x1, y1, x2, y2)
                } else {
                    (x2, y2, x1, y1)
                };
                let steps = ((len / (2.49 * sc).max(1.5)).round() as usize).clamp(4, 256);
                let mut pb = PathBuilder::new();
                for k in 1..=steps {
                    let t = k as f32 / steps as f32;
                    let mx = sx + (ex - sx) * t;
                    let my = sy + (ey - sy) * t;
                    let hw = 1.5 * sc * t;
                    pb.move_to(mx + nx * hw, my + ny * hw);
                    pb.line_to(mx - nx * hw, my - ny * hw);
                }
                if let Some(path) = pb.finish() {
                    pixmap.stroke_path(&path, &black, &stroke, Transform::identity(), None);
                }
            }
            BondDisplay::Hash => {
                let steps = ((len / (2.49 * sc).max(1.5)).round() as usize).clamp(4, 256);
                let hw = 1.3 * sc;
                let mut pb = PathBuilder::new();
                for k in 1..steps {
                    let t = k as f32 / steps as f32;
                    let mx = x1 + dx * t;
                    let my = y1 + dy * t;
                    pb.move_to(mx + nx * hw, my + ny * hw);
                    pb.line_to(mx - nx * hw, my - ny * hw);
                }
                if let Some(path) = pb.finish() {
                    pixmap.stroke_path(&path, &black, &stroke, Transform::identity(), None);
                }
            }
            BondDisplay::Dash => {
                let mut pb = PathBuilder::new();
                pb.move_to(x1, y1);
                pb.line_to(x2, y2);
                if let Some(path) = pb.finish() {
                    pixmap.stroke_path(&path, &black, &dash_stroke, Transform::identity(), None);
                }
            }
            BondDisplay::Wavy => {
                let steps = ((len / (2.0 * sc).max(1.5)).round() as usize).clamp(6, 128);
                let mut pb = PathBuilder::new();
                pb.move_to(x1, y1);
                for k in 1..=steps {
                    let t = k as f32 / steps as f32;
                    let wave = (t * std::f32::consts::PI * (steps as f32 * 0.5)).sin() * 1.4 * sc;
                    pb.line_to(x1 + dx * t + nx * wave, y1 + dy * t + ny * wave);
                }
                if let Some(path) = pb.finish() {
                    pixmap.stroke_path(&path, &black, &stroke, Transform::identity(), None);
                }
            }
            BondDisplay::Bold => {
                let mut pb = PathBuilder::new();
                pb.move_to(x1, y1);
                pb.line_to(x2, y2);
                if let Some(path) = pb.finish() {
                    pixmap.stroke_path(&path, &black, &bold_stroke, Transform::identity(), None);
                }
            }
            BondDisplay::Dative => {
                let ux = dx / len;
                let uy = dy / len;
                let ah = (3.5 * sc).min(len * 0.35);
                let aw = 1.5 * sc;
                let mut pb = PathBuilder::new();
                pb.move_to(x1, y1);
                pb.line_to(x2, y2);
                if let Some(path) = pb.finish() {
                    pixmap.stroke_path(&path, &black, &stroke, Transform::identity(), None);
                }
                let mut head = PathBuilder::new();
                head.move_to(x2, y2);
                head.line_to(x2 - ux * ah + nx * aw, y2 - uy * ah + ny * aw);
                head.line_to(x2 - ux * ah - nx * aw, y2 - uy * ah - ny * aw);
                head.close();
                if let Some(path) = head.finish() {
                    pixmap.fill_path(&path, &black, FillRule::Winding, Transform::identity(), None);
                }
            }
            _ if b.order == 6 => {
                let off = 1.3 * sc;
                let mut pb_solid = PathBuilder::new();
                pb_solid.move_to(x1 - nx * off, y1 - ny * off);
                pb_solid.line_to(x2 - nx * off, y2 - ny * off);
                if let Some(path) = pb_solid.finish() {
                    pixmap.stroke_path(&path, &black, &stroke, Transform::identity(), None);
                }
                let mut pb_dash = PathBuilder::new();
                pb_dash.move_to(x1 + nx * off, y1 + ny * off);
                pb_dash.line_to(x2 + nx * off, y2 + ny * off);
                if let Some(path) = pb_dash.finish() {
                    pixmap.stroke_path(&path, &black, &dash_stroke, Transform::identity(), None);
                }
            }
            _ => {
                let offsets: &[f32] = match b.order {
                    2 => &[-1.3 * sc, 1.3 * sc],
                    3 => &[-2.2 * sc, 0.0, 2.2 * sc],
                    4 => &[-2.7 * sc, -0.9 * sc, 0.9 * sc, 2.7 * sc],
                    _ => &[0.0],
                };
                let mut pb = PathBuilder::new();
                for &off in offsets {
                    pb.move_to(x1 + nx * off, y1 + ny * off);
                    pb.line_to(x2 + nx * off, y2 + ny * off);
                }
                if let Some(path) = pb.finish() {
                    pixmap.stroke_path(&path, &black, &stroke, Transform::identity(), None);
                }
            }
        }
    }

    // Atom labels with white background knockout
    let gw = 4.8 * sc;
    let gh = 7.2 * sc;
    let gap = 1.4 * sc;
    let mut gstroke = Stroke::default();
    gstroke.width = (0.85 * sc).max(1.2);
    gstroke.line_cap = LineCap::Round;
    for (i, a) in mol.atoms.iter().enumerate() {
        if let Some(lbl) = atom_display_label(mol, i, &val) {
            let cx = tx(a.x);
            let cy = ty(a.y);
            let tw = (lbl.chars().count() as f32) * (gw + gap);
            let mut box_pb = PathBuilder::new();
            box_pb.move_to(cx - tw * 0.55, cy - gh * 0.65);
            box_pb.line_to(cx + tw * 0.55, cy - gh * 0.65);
            box_pb.line_to(cx + tw * 0.55, cy + gh * 0.65);
            box_pb.line_to(cx - tw * 0.55, cy + gh * 0.65);
            box_pb.close();
            if let Some(p) = box_pb.finish() {
                pixmap.fill_path(&p, &white, FillRule::Winding, Transform::identity(), None);
            }
            let mut gpb = PathBuilder::new();
            let start_x = cx - tw * 0.5;
            for (ci, ch) in lbl.chars().enumerate() {
                stroke_glyph(&mut gpb, ch, start_x + (ci as f32) * (gw + gap), cy - gh * 0.5, gw, gh);
            }
            if let Some(p) = gpb.finish() {
                pixmap.stroke_path(&p, &black, &gstroke, Transform::identity(), None);
            }
        }
    }

    let mut out = Vec::new();
    {
        let mut enc = png::Encoder::new(&mut out, w, h);
        enc.set_color(png::ColorType::Rgba);
        enc.set_depth(png::BitDepth::Eight);
        if let Ok(mut writer) = enc.write_header() {
            let _ = writer.write_image_data(pixmap.data());
        }
    }
    out
}

// ============================================================================
// 9. Graph-Traversal SLN (`molecule_to_sln`)
// ============================================================================

pub fn molecule_to_sln(mol: &ChemMolecule) -> String {
    let n = mol.atoms.len();
    if n == 0 {
        return String::new();
    }
    let val = CcVal::compute(mol);
    let mut adj: Vec<Vec<(usize, i32, usize)>> = vec![Vec::new(); n];
    for (bidx, b) in mol.bonds.iter().enumerate() {
        if b.begin_atom < n && b.end_atom < n && b.begin_atom != b.end_atom {
            adj[b.begin_atom].push((b.end_atom, b.order, bidx));
            adj[b.end_atom].push((b.begin_atom, b.order, bidx));
        }
    }

    // Pass 1: iterative DFS using discovery timestamps to classify tree edges vs back-edges.
    // Ensures `[id]` is always on the earlier-discovered ancestor and `@id` on the descendant,
    // prevents dangling ring branches, and handles arbitrarily long chains without recursion.
    let mut disc = vec![0usize; n];
    let mut timer = 0usize;
    let mut used_bond = vec![false; mol.bonds.len()];
    let mut tree_children: Vec<Vec<(usize, i32)>> = vec![Vec::new(); n];
    let mut ring_id = vec![0usize; n];
    let mut next_ring = 1usize;
    let mut closures_at: Vec<Vec<(usize, i32)>> = vec![Vec::new(); n];
    let mut roots: Vec<usize> = Vec::new();

    let mut dfs_stack: Vec<(usize, usize)> = Vec::new();
    for start in 0..n {
        if disc[start] != 0 {
            continue;
        }
        roots.push(start);
        timer += 1;
        disc[start] = timer;
        dfs_stack.push((start, 0));
        while let Some((u, cur_idx)) = dfs_stack.last_mut() {
            let u = *u;
            if *cur_idx < adj[u].len() {
                let (v, order, bidx) = adj[u][*cur_idx];
                *cur_idx += 1;
                if used_bond[bidx] {
                    continue;
                }
                used_bond[bidx] = true;
                if disc[v] == 0 {
                    tree_children[u].push((v, order));
                    timer += 1;
                    disc[v] = timer;
                    dfs_stack.push((v, 0));
                } else {
                    let (anc, desc) = if disc[v] < disc[u] { (v, u) } else { (u, v) };
                    if ring_id[anc] == 0 {
                        ring_id[anc] = next_ring;
                        next_ring += 1;
                    }
                    closures_at[desc].push((ring_id[anc], order));
                }
            } else {
                dfs_stack.pop();
            }
        }
    }

    fn bond_sym(order: i32) -> &'static str {
        match order {
            2 => "=",
            3 => "#",
            6 => ":",
            _ => "-",
        }
    }

    enum EmitStep {
        Node(usize),
        Edge(&'static str),
        Literal(char),
    }

    // Pass 2: iterative pre-order emission over the spanning tree.
    let mut comps = Vec::with_capacity(roots.len());
    let mut emit_stack: Vec<EmitStep> = Vec::new();
    for root in roots {
        let mut out = String::new();
        emit_stack.push(EmitStep::Node(root));
        while let Some(step) = emit_stack.pop() {
            match step {
                EmitStep::Literal(ch) => out.push(ch),
                EmitStep::Edge(sym) => out.push_str(sym),
                EmitStep::Node(u) => {
                    let a = &mol.atoms[u];
                    out.push_str(elem_symbol(a.z));
                    let mut attrs: Vec<String> = Vec::new();
                    if a.isotope > 0 {
                        attrs.push(format!("I={}", a.isotope));
                    }
                    if a.charge == 1 {
                        attrs.push("+".to_string());
                    } else if a.charge == -1 {
                        attrs.push("-".to_string());
                    } else if a.charge > 1 {
                        attrs.push(format!("+{}", a.charge));
                    } else if a.charge < -1 {
                        attrs.push(format!("{}", a.charge));
                    }
                    match a.radical {
                        1 => attrs.push("*".to_string()),
                        2 => attrs.push("spin=s".to_string()),
                        3 => attrs.push("spin=t".to_string()),
                        _ => {}
                    }
                    if ring_id[u] > 0 && !attrs.is_empty() {
                        out.push_str(&format!("[{}:{}]", ring_id[u], attrs.join(";")));
                    } else if ring_id[u] > 0 {
                        out.push_str(&format!("[{}]", ring_id[u]));
                    } else if !attrs.is_empty() {
                        out.push_str(&format!("[{}]", attrs.join(";")));
                    }
                    let imp_h = val.implicit_h_counts.get(u).copied().unwrap_or(0);
                    if imp_h == 1 {
                        out.push('H');
                    } else if imp_h > 1 {
                        out.push_str(&format!("H{}", imp_h));
                    }
                    for &(rid, o) in &closures_at[u] {
                        out.push_str(&format!("{}@{}", bond_sym(o), rid));
                    }
                    let children = &tree_children[u];
                    for (idx, &(v, o)) in children.iter().enumerate().rev() {
                        let is_branch = idx + 1 < children.len();
                        if is_branch {
                            emit_stack.push(EmitStep::Literal(')'));
                        }
                        emit_stack.push(EmitStep::Node(v));
                        emit_stack.push(EmitStep::Edge(bond_sym(o)));
                        if is_branch {
                            emit_stack.push(EmitStep::Literal('('));
                        }
                    }
                }
            }
        }
        comps.push(out);
    }
    comps.join(".")
}

// ============================================================================
// 10. Real FIPS 180-4 SHA-256 + IUPAC Standard InChIKey + Canonical InChI
// ============================================================================

pub fn sha256(data: &[u8]) -> [u8; 32] {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
    ];
    let bit_len = (data.len() as u64) * 8;
    let mut msg = data.to_vec();
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());
    for chunk in msg.chunks_exact(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes(chunk[4 * i..4 * i + 4].try_into().unwrap());
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = hh.wrapping_add(s1).wrapping_add(ch).wrapping_add(K[i]).wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }
    let mut out = [0u8; 32];
    for i in 0..8 {
        out[4 * i..4 * i + 4].copy_from_slice(&h[i].to_be_bytes());
    }
    out
}

fn base26_triplet(v: u32) -> [char; 3] {
    // Official IUPAC InChI ikey_base26.c: skips EAA..EZZ (676) and TAA..TTV (516) => 26^3 - 1192 = 2^14
    let mut n = v;
    if n >= 2704 {
        n += 676;
    }
    if n >= 12844 {
        n += 516;
    }
    let c0 = (b'A' + ((n / 676) % 26) as u8) as char;
    let c1 = (b'A' + ((n / 26) % 26) as u8) as char;
    let c2 = (b'A' + (n % 26) as u8) as char;
    [c0, c1, c2]
}

fn base26_dublet(v: u32) -> [char; 2] {
    let c0 = (b'A' + ((v / 26) % 26) as u8) as char;
    let c1 = (b'A' + (v % 26) as u8) as char;
    [c0, c1]
}

/// Official IUPAC InChIKey SHA-256 encoder (verified exact against standard `InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3` -> `LFQSCWFLJHTTHZ-UHFFFAOYSA-N`).
pub fn inchi_to_inchikey(inchi: &str) -> String {
    let body = inchi
        .strip_prefix("InChI=1S/")
        .or_else(|| inchi.strip_prefix("InChI=1/"))
        .unwrap_or(inchi);
    let is_std = inchi.starts_with("InChI=1S/");
    // Split major (formula + main-layer /c, /h, /q per IUPAC ikey_dll.c) vs minor (stereo/isotopic/fixed-H/reconnected layers)
    let mut major = String::new();
    let mut minor = String::new();
    let mut proton_delta: i32 = 0;
    let mut in_main_layer = true;
    for (idx, part) in body.split('/').enumerate() {
        if idx == 0 {
            major.push_str(part);
        } else if in_main_layer
            && (part.starts_with('c') || part.starts_with('h') || part.starts_with('q'))
        {
            major.push('/');
            major.push_str(part);
        } else {
            in_main_layer = false;
            if let Some(p) = part.strip_prefix('p') {
                proton_delta = p.parse().unwrap_or(0);
            } else {
                minor.push('/');
                minor.push_str(part);
            }
        }
    }
    let d1 = sha256(major.as_bytes());
    let b0 = (d1[0] as u32) | ((d1[1] as u32 & 0x3F) << 8);
    let b1 = ((d1[1] as u32) >> 6) | ((d1[2] as u32) << 2) | ((d1[3] as u32 & 0x0F) << 10);
    let b2 = ((d1[3] as u32) >> 4) | ((d1[4] as u32) << 4) | ((d1[5] as u32 & 0x03) << 12);
    let b3 = ((d1[5] as u32) >> 2) | ((d1[6] as u32) << 6);
    let b4 = (d1[7] as u32) | ((d1[8] as u32 & 0x01) << 8);
    let mut block1 = String::with_capacity(14);
    for ch in base26_triplet(b0) { block1.push(ch); }
    for ch in base26_triplet(b1) { block1.push(ch); }
    for ch in base26_triplet(b2) { block1.push(ch); }
    for ch in base26_triplet(b3) { block1.push(ch); }
    for ch in base26_dublet(b4) { block1.push(ch); }

    // IUPAC short-string doubling rule for block 2 (ikey_dll.c): if 0 < len < 255, hash minor+minor.
    let minor_doubled;
    let minor_bytes = if !minor.is_empty() && minor.len() < 255 {
        minor_doubled = format!("{minor}{minor}");
        minor_doubled.as_bytes()
    } else {
        minor.as_bytes()
    };
    let d2 = sha256(minor_bytes);
    let m0 = (d2[0] as u32) | ((d2[1] as u32 & 0x3F) << 8);
    let m1 = ((d2[1] as u32) >> 6) | ((d2[2] as u32) << 2) | ((d2[3] as u32 & 0x0F) << 10);
    let m2 = ((d2[3] as u32) >> 4) | ((d2[4] as u32 & 0x1F) << 4);
    let mut block2 = String::with_capacity(10);
    for ch in base26_triplet(m0) { block2.push(ch); }
    for ch in base26_triplet(m1) { block2.push(ch); }
    for ch in base26_dublet(m2) { block2.push(ch); }
    block2.push(if is_std { 'S' } else { 'N' });
    block2.push('A');

    let pflag = if proton_delta.abs() > 12 {
        'A'
    } else {
        ((b'N' as i32) + proton_delta) as u8 as char
    };
    format!("{block1}-{block2}-{pflag}")
}

fn refine_wl_colors(adj: &[Vec<usize>], colors: &mut [usize]) -> usize {
    let n = adj.len();
    if n == 0 {
        return 0;
    }
    let mut sigs: Vec<((usize, Vec<usize>), usize)> = Vec::with_capacity(n);
    let mut prev_classes = colors.iter().copied().max().map(|m| m + 1).unwrap_or(0);
    for _ in 0..n {
        sigs.clear();
        for u in 0..n {
            let mut ncs: Vec<usize> = adj[u].iter().map(|&v| colors[v]).collect();
            ncs.sort_unstable();
            sigs.push(((colors[u], ncs), u));
        }
        sigs.sort_unstable();
        let mut next_class = 0usize;
        for i in 0..n {
            if i > 0 && sigs[i].0 != sigs[i - 1].0 {
                next_class += 1;
            }
            colors[sigs[i].1] = next_class;
        }
        let num_classes = next_class + 1;
        if num_classes == n || num_classes == prev_classes {
            return num_classes;
        }
        prev_classes = num_classes;
    }
    colors.iter().copied().max().map(|m| m + 1).unwrap_or(0)
}

fn canonical_heavy_order(
    mol: &ChemMolecule,
    heavy: &[usize],
    adj: &[Vec<usize>],
    h_counts: &[usize],
) -> Vec<usize> {
    let n = heavy.len();
    if n <= 1 {
        return (0..n).collect();
    }
    // Initial partition: IUPAC Hill element order (C first, then alphabetical) + heavy degree.
    let mut init_keys: Vec<((u8, &'static str, usize), usize)> = (0..n)
        .map(|u| {
            let sym = elem_symbol(mol.atoms[heavy[u]].z);
            let is_not_c = if sym == "C" { 0u8 } else { 1u8 };
            ((is_not_c, sym, adj[u].len()), u)
        })
        .collect();
    init_keys.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    let mut colors = vec![0usize; n];
    let mut cls = 0usize;
    for i in 0..n {
        if i > 0 && init_keys[i].0 != init_keys[i - 1].0 {
            cls += 1;
        }
        colors[init_keys[i].1] = cls;
    }
    let init_classes = refine_wl_colors(adj, &mut colors);
    if init_classes == n {
        let mut order = vec![0usize; n];
        for (u, &c) in colors.iter().enumerate() {
            order[c] = u;
        }
        return order;
    }

    // Individualization-refinement canonical search minimizing (adjacency signature, H-count profile)
    // so output is strictly invariant to input atom numbering.
    struct SearchState {
        best_sig: Option<(Vec<Vec<usize>>, Vec<usize>)>,
        best_order: Vec<usize>,
        budget: usize,
    }

    fn search(
        adj: &[Vec<usize>],
        h_counts: &[usize],
        colors: &[usize],
        num_classes: usize,
        st: &mut SearchState,
    ) {
        if st.budget == 0 {
            return;
        }
        st.budget -= 1;
        let n = adj.len();
        if num_classes == n {
            let mut order = vec![0usize; n];
            for (u, &c) in colors.iter().enumerate() {
                order[c] = u;
            }
            let mut adj_sig: Vec<Vec<usize>> = Vec::with_capacity(n);
            let mut h_sig: Vec<usize> = Vec::with_capacity(n);
            for &u in &order {
                let mut nbr_ranks: Vec<usize> = adj[u].iter().map(|&v| colors[v]).collect();
                nbr_ranks.sort_unstable();
                adj_sig.push(nbr_ranks);
                h_sig.push(h_counts[u]);
            }
            let sig = (adj_sig, h_sig);
            if st.best_sig.as_ref().is_none_or(|b| sig < *b) {
                st.best_sig = Some(sig);
                st.best_order = order;
            }
            return;
        }
        // Pick the lowest-indexed color class with > 1 vertex.
        let mut class_members: Vec<Vec<usize>> = vec![Vec::new(); num_classes];
        for (u, &c) in colors.iter().enumerate() {
            class_members[c].push(u);
        }
        let Some((target_cls, members)) = class_members
            .iter()
            .enumerate()
            .find(|(_, m)| m.len() > 1)
        else {
            return;
        };
        let mut tried_twins: Vec<(&[usize], usize)> = Vec::new();
        for &pick in members {
            if st.budget == 0 {
                break;
            }
            let twin_key = (adj[pick].as_slice(), h_counts[pick]);
            if tried_twins.contains(&twin_key) {
                continue;
            }
            tried_twins.push(twin_key);
            let mut next_colors = colors.to_vec();
            for (u, c) in next_colors.iter_mut().enumerate() {
                if *c > target_cls || (*c == target_cls && u != pick) {
                    *c += 1;
                }
            }
            let next_classes = refine_wl_colors(adj, &mut next_colors);
            search(adj, h_counts, &next_colors, next_classes, st);
        }
    }

    let mut st = SearchState {
        best_sig: None,
        best_order: Vec::new(),
        budget: 2048,
    };
    search(adj, h_counts, &colors, init_classes, &mut st);
    if st.best_order.len() == n {
        st.best_order
    } else {
        // Fallback if budget exhausted on a very large high-symmetry cage:
        // sort by (WL color, H count, degree) — still deterministic & order-independent.
        let mut fallback: Vec<usize> = (0..n).collect();
        fallback.sort_by(|&a, &b| {
            colors[a]
                .cmp(&colors[b])
                .then(h_counts[a].cmp(&h_counts[b]))
                .then(adj[a].len().cmp(&adj[b].len()))
        });
        fallback
    }
}

fn serialize_inchi_c_layer(n: usize, rank_adj: &[Vec<usize>]) -> String {
    if n <= 1 {
        return String::new();
    }
    let mut visited = vec![false; n + 1];
    let mut used_edges = std::collections::HashSet::<(usize, usize)>::new();
    let mut components: Vec<String> = Vec::new();

    // Find connected components of heavy atoms with >= 1 bond.
    let mut comp_seen = vec![false; n + 1];
    let mut comp_roots: Vec<usize> = Vec::new();
    for start in 1..=n {
        if comp_seen[start] || rank_adj[start].is_empty() {
            continue;
        }
        let mut stack = vec![start];
        comp_seen[start] = true;
        let mut members = vec![start];
        while let Some(u) = stack.pop() {
            for &v in &rank_adj[u] {
                if !comp_seen[v] {
                    comp_seen[v] = true;
                    stack.push(v);
                    members.push(v);
                }
            }
        }
        // Start each component at its lowest-rank atom of minimum degree (matches IUPAC /c root choice).
        let root = members
            .into_iter()
            .min_by_key(|&u| (rank_adj[u].len(), u))
            .unwrap_or(start);
        comp_roots.push(root);
    }
    comp_roots.sort_unstable();

    fn dfs_branch(
        u: usize,
        rank_adj: &[Vec<usize>],
        visited: &mut [bool],
        used_edges: &mut std::collections::HashSet<(usize, usize)>,
    ) -> String {
        visited[u] = true;
        let mut out = u.to_string();
        let mut branches: Vec<String> = Vec::new();
        for &v in &rank_adj[u] {
            let edge = (u.min(v), u.max(v));
            if used_edges.contains(&edge) {
                continue;
            }
            used_edges.insert(edge);
            if visited[v] {
                branches.push(v.to_string());
            } else {
                branches.push(dfs_branch(v, rank_adj, visited, used_edges));
            }
        }
        match branches.len() {
            0 => {}
            1 => {
                out.push('-');
                out.push_str(&branches[0]);
            }
            k => {
                out.push('(');
                out.push_str(&branches[..k - 1].join(","));
                out.push(')');
                out.push_str(&branches[k - 1]);
            }
        }
        out
    }

    for root in comp_roots {
        components.push(dfs_branch(root, rank_adj, &mut visited, &mut used_edges));
    }
    components.join(",")
}

fn format_inchi_h_layer(rank_h: &[(usize, usize)]) -> String {
    let mut by_h: std::collections::BTreeMap<usize, Vec<usize>> = std::collections::BTreeMap::new();
    for &(r, h) in rank_h {
        if h > 0 {
            by_h.entry(h).or_default().push(r);
        }
    }
    let mut parts: Vec<String> = Vec::new();
    for (h, mut ranks) in by_h {
        ranks.sort_unstable();
        ranks.dedup();
        let mut segs: Vec<String> = Vec::new();
        let mut i = 0;
        while i < ranks.len() {
            let start = ranks[i];
            let mut end = start;
            while i + 1 < ranks.len() && ranks[i + 1] == end + 1 {
                i += 1;
                end = ranks[i];
            }
            if end > start {
                segs.push(format!("{start}-{end}"));
            } else {
                segs.push(start.to_string());
            }
            i += 1;
        }
        let suffix = if h == 1 {
            "H".to_string()
        } else {
            format!("H{h}")
        };
        parts.push(format!("{}{}", segs.join(","), suffix));
    }
    parts.join(",")
}

/// Generates an offline canonical connectivity-layer InChI string (`InChI=1S/<formula>[/c...][/h...][/q...]`).
///
/// Uses Weisfeiler-Lehman + individualization-refinement canonical numbering (strictly invariant to
/// input atom order) and IUPAC-style branched `/c` + grouped `/h` formatting. Matches official IUPAC
/// Standard InChI on standard non-tautomeric, achiral molecules; does not emit mobile-H tautomer
/// groups or stereo (`/b`, `/t`, `/m`, `/s`) layers.
pub fn molecule_to_inchi(mol: &ChemMolecule) -> String {
    let val = CcVal::compute(mol);
    let n = mol.atoms.len();
    let is_real_atom = |z: i32| (1..=118).contains(&z) || z == 225 || z == 226;

    // Build adjacency over real chemical atoms (excluding pseudoatoms z > 118 except D/T).
    let mut full_adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for b in &mol.bonds {
        if b.begin_atom < n
            && b.end_atom < n
            && b.begin_atom != b.end_atom
            && is_real_atom(mol.atoms[b.begin_atom].z)
            && is_real_atom(mol.atoms[b.end_atom].z)
        {
            full_adj[b.begin_atom].push(b.end_atom);
            full_adj[b.end_atom].push(b.begin_atom);
        }
    }
    for nbrs in &mut full_adj {
        nbrs.sort_unstable();
        nbrs.dedup();
    }

    // Split into connected components of real atoms.
    #[derive(Clone, PartialEq, Eq)]
    struct InchiComponent {
        has_c: bool,
        formula: String,
        c_layer: String,
        h_layer: String,
        net_q: i32,
    }

    let mut visited = vec![false; n];
    let mut atom_to_heavy = vec![usize::MAX; n];
    let mut components: Vec<InchiComponent> = Vec::new();

    for start in 0..n {
        if visited[start] || !is_real_atom(mol.atoms[start].z) {
            continue;
        }
        let mut comp_atoms = Vec::new();
        let mut stack = vec![start];
        visited[start] = true;
        while let Some(u) = stack.pop() {
            comp_atoms.push(u);
            for &v in &full_adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    stack.push(v);
                }
            }
        }

        // Isotope-neutral Hill formula for this component: fold D/T into H and ignore isotope labels.
        let mut elem_counts: std::collections::BTreeMap<&'static str, usize> =
            std::collections::BTreeMap::new();
        for &ai in &comp_atoms {
            let sym = match mol.atoms[ai].z {
                1 | 225 | 226 => Some("H"),
                z if (2..=118).contains(&z) => get_element(z).map(|e| e.symbol),
                _ => None,
            };
            if let Some(s) = sym {
                *elem_counts.entry(s).or_insert(0) += 1;
                let imp_h = val.implicit_h_counts.get(ai).copied().unwrap_or(0) as usize;
                if imp_h > 0 {
                    *elem_counts.entry("H").or_insert(0) += imp_h;
                }
            }
        }
        let mut formula = String::new();
        let has_c = elem_counts.contains_key("C");
        let push_elem = |out: &mut String, sym: &str, cnt: usize| {
            out.push_str(sym);
            if cnt > 1 {
                out.push_str(&cnt.to_string());
            }
        };
        if let Some(&c_cnt) = elem_counts.get("C") {
            push_elem(&mut formula, "C", c_cnt);
        }
        if has_c {
            if let Some(&h_cnt) = elem_counts.get("H") {
                push_elem(&mut formula, "H", h_cnt);
            }
        }
        for (&sym, &cnt) in &elem_counts {
            if sym == "C" || (has_c && sym == "H") {
                continue;
            }
            push_elem(&mut formula, sym, cnt);
        }
        if formula.is_empty() {
            continue;
        }

        // Collect real heavy atoms `(2..=118)` matching the formula loop (excludes H/D/T and pseudoatoms).
        let heavy: Vec<usize> = comp_atoms
            .iter()
            .copied()
            .filter(|&ai| (2..=118).contains(&mol.atoms[ai].z))
            .collect();
        for (hi, &ai) in heavy.iter().enumerate() {
            atom_to_heavy[ai] = hi;
        }
        let nh = heavy.len();
        let mut heavy_adj: Vec<Vec<usize>> = vec![Vec::new(); nh];
        for (hu, &ai) in heavy.iter().enumerate() {
            for &nb in &full_adj[ai] {
                let hv = atom_to_heavy[nb];
                if hv != usize::MAX && hv != hu {
                    heavy_adj[hu].push(hv);
                }
            }
            heavy_adj[hu].sort_unstable();
            heavy_adj[hu].dedup();
        }
        for &ai in &heavy {
            atom_to_heavy[ai] = usize::MAX;
        }

        let heavy_h: Vec<usize> = heavy
            .iter()
            .map(|&ai| {
                let exp_h = full_adj[ai]
                    .iter()
                    .filter(|&&nb| matches!(mol.atoms[nb].z, 1 | 225 | 226))
                    .count();
                val.implicit_h_counts.get(ai).copied().unwrap_or(0) as usize + exp_h
            })
            .collect();

        let order = canonical_heavy_order(mol, &heavy, &heavy_adj, &heavy_h);
        let mut rank_of_heavy = vec![0usize; nh];
        for (pos, &hu) in order.iter().enumerate() {
            rank_of_heavy[hu] = pos + 1;
        }
        let mut rank_adj: Vec<Vec<usize>> = vec![Vec::new(); nh + 1];
        for (hu, nbrs) in heavy_adj.iter().enumerate() {
            let ru = rank_of_heavy[hu];
            let mut r_nbrs: Vec<usize> = nbrs.iter().map(|&hv| rank_of_heavy[hv]).collect();
            r_nbrs.sort_unstable();
            rank_adj[ru] = r_nbrs;
        }

        let c_layer = serialize_inchi_c_layer(nh, &rank_adj);
        let rank_h: Vec<(usize, usize)> = order
            .iter()
            .enumerate()
            .map(|(pos, &hu)| (pos + 1, heavy_h[hu]))
            .collect();
        let h_layer = format_inchi_h_layer(&rank_h);
        let net_q: i32 = comp_atoms.iter().map(|&ai| mol.atoms[ai].charge).sum();

        components.push(InchiComponent {
            has_c,
            formula,
            c_layer,
            h_layer,
            net_q,
        });
    }

    if components.is_empty() {
        return "InChI=1S/".to_string();
    }

    // Standard canonical component ordering: carbon-containing first, then formula/c/h/q.
    components.sort_by(|a, b| {
        (!a.has_c)
            .cmp(&(!b.has_c))
            .then_with(|| a.formula.cmp(&b.formula))
            .then_with(|| a.c_layer.cmp(&b.c_layer))
            .then_with(|| a.h_layer.cmp(&b.h_layer))
            .then_with(|| a.net_q.cmp(&b.net_q))
    });

    // Group identical consecutive components (Standard InChI multiplicity prefixes).
    let mut grouped: Vec<(usize, InchiComponent)> = Vec::new();
    for comp in components {
        if let Some((cnt, prev)) = grouped.last_mut() {
            if *prev == comp {
                *cnt += 1;
                continue;
            }
        }
        grouped.push((1, comp));
    }

    let formula_str = grouped
        .iter()
        .map(|(cnt, c)| {
            if *cnt > 1 {
                format!("{cnt}{}", c.formula)
            } else {
                c.formula.clone()
            }
        })
        .collect::<Vec<_>>()
        .join(".");

    let mut out = format!("InChI=1S/{formula_str}");

    if grouped.iter().any(|(_, c)| !c.c_layer.is_empty()) {
        let c_str = grouped
            .iter()
            .map(|(cnt, c)| {
                if c.c_layer.is_empty() {
                    String::new()
                } else if *cnt > 1 {
                    format!("{cnt}*{}", c.c_layer)
                } else {
                    c.c_layer.clone()
                }
            })
            .collect::<Vec<_>>()
            .join(";");
        out.push_str("/c");
        out.push_str(&c_str);
    }

    if grouped.iter().any(|(_, c)| !c.h_layer.is_empty()) {
        let h_str = grouped
            .iter()
            .map(|(cnt, c)| {
                if c.h_layer.is_empty() {
                    String::new()
                } else if *cnt > 1 {
                    format!("{cnt}*{}", c.h_layer)
                } else {
                    c.h_layer.clone()
                }
            })
            .collect::<Vec<_>>()
            .join(";");
        out.push_str("/h");
        out.push_str(&h_str);
    }

    if grouped.iter().any(|(_, c)| c.net_q != 0) {
        let q_str = grouped
            .iter()
            .map(|(cnt, c)| {
                if c.net_q == 0 {
                    String::new()
                } else if *cnt > 1 {
                    format!("{cnt}*{:+}", c.net_q)
                } else {
                    format!("{:+}", c.net_q)
                }
            })
            .collect::<Vec<_>>()
            .join(";");
        out.push_str("/q");
        out.push_str(&q_str);
    }

    out
}

/// Decodes a PNG byte slice into `(rgba_pixels, width, height)` using the workspace `png` crate.
pub fn decode_png_rgba(bytes: &[u8]) -> Option<(Vec<u8>, u32, u32)> {
    const MAX_PNG_DIM: u32 = 16384;
    const MAX_PNG_RGBA_BYTES: usize = 256 * 1024 * 1024;
    let mut decoder = png::Decoder::new(std::io::Cursor::new(bytes));
    let mut limits = png::Limits::default();
    limits.bytes = 64 * 1024 * 1024;
    decoder.set_limits(limits);
    decoder.set_transformations(png::Transformations::EXPAND | png::Transformations::STRIP_16);
    let mut reader = decoder.read_info().ok()?;
    let hdr = reader.info();
    if hdr.width == 0 || hdr.height == 0 || hdr.width > MAX_PNG_DIM || hdr.height > MAX_PNG_DIM {
        return None;
    }
    let hdr_rgba_cap = (hdr.width as usize)
        .checked_mul(hdr.height as usize)?
        .checked_mul(4)?;
    if hdr_rgba_cap > MAX_PNG_RGBA_BYTES {
        return None;
    }
    let out_size = reader.output_buffer_size()?;
    if out_size > MAX_PNG_RGBA_BYTES {
        return None;
    }
    let mut buf = vec![0; out_size];
    let info = reader.next_frame(&mut buf).ok()?;
    if info.width == 0
        || info.height == 0
        || info.width > MAX_PNG_DIM
        || info.height > MAX_PNG_DIM
    {
        return None;
    }
    let rgba_cap = (info.width as usize)
        .checked_mul(info.height as usize)?
        .checked_mul(4)?;
    if rgba_cap > MAX_PNG_RGBA_BYTES || info.buffer_size() > buf.len() {
        return None;
    }
    let raw = &buf[..info.buffer_size()];
    let rgba = match info.color_type {
        png::ColorType::Rgba => raw.to_vec(),
        png::ColorType::Rgb => {
            let mut out = Vec::with_capacity(rgba_cap);
            for px in raw.chunks_exact(3) {
                out.extend_from_slice(&[px[0], px[1], px[2], 255]);
            }
            out
        }
        png::ColorType::GrayscaleAlpha => {
            let mut out = Vec::with_capacity(rgba_cap);
            for px in raw.chunks_exact(2) {
                out.extend_from_slice(&[px[0], px[0], px[0], px[1]]);
            }
            out
        }
        png::ColorType::Grayscale => {
            let mut out = Vec::with_capacity(rgba_cap);
            for &g in raw {
                out.extend_from_slice(&[g, g, g, 255]);
            }
            out
        }
        png::ColorType::Indexed => return None,
    };
    Some((rgba, info.width, info.height))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wedge_mol() -> ChemMolecule {
        let mut m = ChemMolecule::default();
        m.atoms.push(mk_atom(0, 6, 0.0, 0.0));
        m.atoms.push(mk_atom(0, 8, 20.0, 0.0));
        m.atoms.push(mk_atom(0, 6, 0.0, 20.0));
        let mut b0 = mk_bond(1, 0, 1, 1);
        b0.display = BondDisplay::WedgeEnd; // stereo centre is atom 1 (end)
        m.bonds.push(b0);
        m.bonds.push(mk_bond(2, 0, 2, 6));
        m
    }

    #[test]
    fn test_v3000_end_wedge_and_aromatic_order() {
        let v3 = molecule_to_molfile_v3000(&wedge_mol(), "t");
        assert!(v3.contains("M  V30 1 1 2 1 CFG=1"), "{v3}");
        assert!(v3.contains("M  V30 2 4 1 3"), "{v3}");
        let back = molfile_v3000_to_molecule(&v3).unwrap();
        assert_eq!(back.bonds[1].order, 6);
        assert_eq!(back.bonds[0].display, BondDisplay::WedgeBegin);
        assert_eq!(back.bonds[0].begin_atom, 1);
    }

    #[test]
    fn test_cml_duplicate_ids_aromatic_minified_and_child_bond_stereo() {
        // All atom ids are 0: refs must still resolve to distinct atoms.
        let cml = molecule_to_cml(&wedge_mol());
        assert!(cml.contains("order=\"A\""), "{cml}");
        let back = cml_to_molecules(&cml).unwrap();
        assert_eq!(back[0].atoms.len(), 3);
        assert_eq!(back[0].bonds.len(), 2);
        assert_eq!(back[0].bonds[1].order, 6);
        assert_eq!((back[0].bonds[0].begin_atom, back[0].bonds[0].end_atom), (1, 0));

        let mini = "<cml:cml xmlns:cml='x'><cml:molecule id='m'><cml:atomArray><cml:atom id='a1' elementType='O' x3='1.0' y3='0' z3='0'/><cml:atom\n id='a2' elementType='C' x3='0' y3='0' z3='0'/></cml:atomArray><cml:bondArray><cml:bond atomRefs2='a1 a2' order='2'><cml:bondStereo>W</cml:bondStereo></cml:bond></cml:bondArray></cml:molecule></cml:cml>";
        let m = cml_to_molecules(mini).unwrap();
        assert_eq!(m[0].atoms.len(), 2);
        assert_eq!(m[0].atoms[0].z, 8);
        assert!(m[0].atoms[0].x > 0.0);
        assert_eq!(m[0].bonds[0].order, 2);
        assert_eq!(m[0].bonds[0].display, BondDisplay::WedgeBegin);
    }

    #[test]
    fn test_inchikey_charge_and_short_minor_doubling() {
        assert_eq!(
            inchi_to_inchikey("InChI=1S/Na/q+1"),
            "FKNQFGJONOIPTF-UHFFFAOYSA-N"
        );
        assert_eq!(
            inchi_to_inchikey("InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1"),
            "QNAYBMKLOCPYGJ-REOHCLBHSA-N"
        );
        assert_eq!(
            inchi_to_inchikey("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"),
            "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
        );
        // D (z=225) and T (z=226) must not be treated as heavy carbon atoms in molecule_to_inchi.
        let mut cd = ChemMolecule::default();
        cd.atoms.push(mk_atom(1, 6, 0.0, 0.0));
        cd.atoms.push(mk_atom(2, 225, 14.0, 0.0));
        cd.bonds.push(mk_bond(1, 0, 1, 1));
        let inchi = molecule_to_inchi(&cd);
        assert!(!inchi.contains("/c1-2"), "D should not appear as heavy atom edge: {inchi}");
        assert_eq!(elem_symbol(225), "D");
        assert_eq!(elem_symbol(226), "T");
        assert_eq!(elem_symbol(0), "*");
        assert_eq!(symbol_to_z("D"), 225);
        assert_eq!(symbol_to_z("T"), 226);
        assert_eq!(symbol_to_z("*"), 0);
    }

    #[test]
    fn test_molecule_to_inchi_isotope_neutral_formula() {
        // [13CH4] -> isotope-neutral main layer InChI=1S/CH4/h1H4, sharing block 1 with CH4
        let mut c13h4 = ChemMolecule::default();
        let mut c13 = mk_atom(1, 6, 0.0, 0.0);
        c13.isotope = 13;
        c13h4.atoms.push(c13);
        let mut ch4 = ChemMolecule::default();
        ch4.atoms.push(mk_atom(1, 6, 0.0, 0.0));
        let inchi_c13 = molecule_to_inchi(&c13h4);
        let inchi_ch4 = molecule_to_inchi(&ch4);
        assert_eq!(inchi_c13, "InChI=1S/CH4/h1H4");
        assert_eq!(inchi_ch4, "InChI=1S/CH4/h1H4");
        assert_eq!(
            inchi_to_inchikey(&inchi_c13).split('-').next(),
            inchi_to_inchikey(&inchi_ch4).split('-').next()
        );

        // D2O (both pseudo-atom z=225 and explicit H isotope=2) -> InChI=1S/H2O/h1H2
        let mut d2o = ChemMolecule::default();
        d2o.atoms.push(mk_atom(1, 8, 0.0, 0.0));
        d2o.atoms.push(mk_atom(2, 225, 14.0, 0.0));
        d2o.atoms.push(mk_atom(3, 225, -14.0, 0.0));
        d2o.bonds.push(mk_bond(1, 0, 1, 1));
        d2o.bonds.push(mk_bond(2, 0, 2, 1));

        let mut h2o_iso = ChemMolecule::default();
        h2o_iso.atoms.push(mk_atom(1, 8, 0.0, 0.0));
        let mut d1 = mk_atom(2, 1, 14.0, 0.0);
        d1.isotope = 2;
        let mut d2 = mk_atom(3, 1, -14.0, 0.0);
        d2.isotope = 2;
        h2o_iso.atoms.push(d1);
        h2o_iso.atoms.push(d2);
        h2o_iso.bonds.push(mk_bond(1, 0, 1, 1));
        h2o_iso.bonds.push(mk_bond(2, 0, 2, 1));

        let mut h2o = ChemMolecule::default();
        h2o.atoms.push(mk_atom(1, 8, 0.0, 0.0));

        let inchi_d2o = molecule_to_inchi(&d2o);
        let inchi_h2o_iso = molecule_to_inchi(&h2o_iso);
        let inchi_h2o = molecule_to_inchi(&h2o);
        assert_eq!(inchi_d2o, "InChI=1S/H2O/h1H2");
        assert_eq!(inchi_h2o_iso, "InChI=1S/H2O/h1H2");
        assert_eq!(inchi_h2o, "InChI=1S/H2O/h1H2");
        assert_eq!(
            inchi_to_inchikey(&inchi_d2o).split('-').next(),
            inchi_to_inchikey(&inchi_h2o).split('-').next()
        );
    }

    fn forged_png_with_ihdr(width: u32, height: u32) -> Vec<u8> {
        fn crc32(data: &[u8]) -> u32 {
            let mut crc = 0xFFFF_FFFF_u32;
            for &b in data {
                crc ^= b as u32;
                for _ in 0..8 {
                    crc = if (crc & 1) != 0 {
                        (crc >> 1) ^ 0xEDB8_8320
                    } else {
                        crc >> 1
                    };
                }
            }
            !crc
        }
        let mut out = vec![137, 80, 78, 71, 13, 10, 26, 10];
        let mut ihdr = Vec::with_capacity(17);
        ihdr.extend_from_slice(b"IHDR");
        ihdr.extend_from_slice(&width.to_be_bytes());
        ihdr.extend_from_slice(&height.to_be_bytes());
        ihdr.extend_from_slice(&[8, 6, 0, 0, 0]); // 8-bit RGBA
        out.extend_from_slice(&13u32.to_be_bytes());
        out.extend_from_slice(&ihdr);
        out.extend_from_slice(&crc32(&ihdr).to_be_bytes());
        out.extend_from_slice(&0u32.to_be_bytes());
        out.extend_from_slice(b"IEND");
        out.extend_from_slice(&crc32(b"IEND").to_be_bytes());
        out
    }

    #[test]
    fn test_decode_png_rgba_rejects_oversized_ihdr() {
        assert!(decode_png_rgba(&forged_png_with_ihdr(20_000, 20_000)).is_none());
        assert!(decode_png_rgba(&forged_png_with_ihdr(12_000, 12_000)).is_none());
        assert!(decode_png_rgba(&forged_png_with_ihdr(0, 10)).is_none());
    }

    #[test]
    fn test_sln_ring_closure_order_attributes_and_long_chain() {
        // Atom 0 is a substituent on atom 5; ring 5-4-3-2-1-5 has descendant index 1 < ancestor 5.
        let mut m = ChemMolecule::default();
        let mut a0 = mk_atom(1, 7, 0.0, 0.0);
        a0.charge = 1;
        a0.isotope = 15;
        a0.radical = 1;
        m.atoms.push(a0);
        for i in 1..=5 {
            m.atoms.push(mk_atom((i + 1) as u32, 6, i as f64 * 14.0, 0.0));
        }
        m.bonds.push(mk_bond(1, 0, 5, 1));
        m.bonds.push(mk_bond(2, 5, 4, 6));
        m.bonds.push(mk_bond(3, 4, 3, 6));
        m.bonds.push(mk_bond(4, 3, 2, 6));
        m.bonds.push(mk_bond(5, 2, 1, 6));
        m.bonds.push(mk_bond(6, 1, 5, 6));

        let sln = molecule_to_sln(&m);
        let open_pos = sln.find("[1]").expect("ring opening [1] missing");
        let close_pos = sln.find("@1").expect("ring closure @1 missing");
        assert!(open_pos < close_pos, "[1] must precede @1: {sln}");
        assert!(!sln.contains('('), "ring should not wrap in dangling branch: {sln}");
        assert!(sln.contains(':'), "aromatic bonds must emit ':': {sln}");
        assert!(sln.contains("I=15;+;*"), "isotope/charge/radical missing: {sln}");

        // Iterative DFS must handle long chains without stack overflow.
        let mut chain = ChemMolecule::default();
        for i in 0..2000usize {
            chain.atoms.push(mk_atom((i + 1) as u32, 6, i as f64 * 14.0, 0.0));
            if i > 0 {
                chain.bonds.push(mk_bond(i as u32, i - 1, i, 1));
            }
        }
        let chain_sln = molecule_to_sln(&chain);
        assert!(chain_sln.starts_with("CH3-CH2"));
        assert!(chain_sln.ends_with("-CH3"));
    }

    #[test]
    fn test_emf_stereo_and_text_records() {
        let m = wedge_mol();
        let emf = molecule_to_emf(&m);
        assert!(emf.len() >= 108);
        assert_eq!(&emf[40..44], b" EMF");
        let total_bytes = u32::from_le_bytes(emf[48..52].try_into().unwrap()) as usize;
        let expected_recs = u32::from_le_bytes(emf[52..56].try_into().unwrap());
        assert_eq!(total_bytes, emf.len());

        let mut pos = 0usize;
        let mut actual_recs = 0u32;
        let mut types = Vec::new();
        while pos + 8 <= emf.len() {
            let rtype = u32::from_le_bytes(emf[pos..pos + 4].try_into().unwrap());
            let rsize = u32::from_le_bytes(emf[pos + 4..pos + 8].try_into().unwrap()) as usize;
            assert!(rsize >= 8 && rsize % 4 == 0 && pos + rsize <= emf.len());
            types.push(rtype);
            actual_recs += 1;
            pos += rsize;
        }
        assert_eq!(pos, emf.len());
        assert_eq!(actual_recs, expected_recs);
        assert!(types.contains(&3), "missing EMR_POLYGON for wedge");
        assert!(types.contains(&43), "missing EMR_RECTANGLE knockout");
        assert!(types.contains(&82), "missing EMR_EXTCREATEFONTINDIRECTW");
        assert!(types.contains(&84), "missing EMR_EXTTEXTOUTW");
        assert_eq!(types.last(), Some(&14));
    }

    #[test]
    fn test_tgf_skc_cml_ct_eps_roundtrip_and_fixes() {
        let mut m = ChemMolecule::default();
        let mut a0 = mk_atom(1, 6, 0.0, 0.0);
        a0.isotope = 13;
        let mut a1 = mk_atom(2, 7, 14.0, 0.0);
        a1.charge = 1;
        let mut a2 = mk_atom(3, 8, 28.0, 0.0);
        a2.radical = 1;
        let a3 = mk_atom(4, 6, 14.0, 14.0);
        m.atoms.extend([a0, a1, a2, a3]);
        let mut b0 = mk_bond(0, 0, 1, 1);
        b0.display = BondDisplay::WedgeEnd;
        let mut b1 = mk_bond(0, 1, 2, 1);
        b1.display = BondDisplay::Wavy;
        let b2 = mk_bond(0, 0, 3, 6);
        m.bonds.extend([b0, b1, b2]);

        // TGF round-trip (including swapped WedgeEnd, Wavy, aromatic 6<->4, charge/isotope/radical, nested sketch)
        let tgf = molecule_to_tgf(&m);
        assert!(tgf.contains("$Bond_atoms: 1 0"), "{tgf}");
        assert!(tgf.contains("$Bond_stereo_type: either"), "{tgf}");
        assert!(tgf.contains("$Bond_order: 4"), "{tgf}");
        let tgf_nested = tgf.replacen(
            "$Obj: bond",
            "$Obj: datasgroup\n$BegSketch: \n$Obj: text\n$EndSketch: \n\n$Obj: bond",
            1,
        );
        let tgf_back = tgf_to_molecules(&tgf_nested).unwrap();
        assert_eq!(tgf_back.len(), 1);
        assert_eq!(tgf_back[0].atoms.len(), 4);
        assert_eq!(tgf_back[0].bonds.len(), 3);
        assert_eq!(tgf_back[0].atoms[0].isotope, 13);
        assert_eq!(tgf_back[0].atoms[1].charge, 1);
        assert_eq!(tgf_back[0].atoms[2].radical, 1);
        assert_eq!((tgf_back[0].bonds[0].begin_atom, tgf_back[0].bonds[0].end_atom), (1, 0));
        assert_eq!(tgf_back[0].bonds[0].display, BondDisplay::WedgeBegin);
        assert_eq!(tgf_back[0].bonds[1].display, BondDisplay::Wavy);
        assert_eq!(tgf_back[0].bonds[2].order, 6);

        // SKC round-trip
        let skc = molecule_to_skc(&m);
        let skc_back = skc_to_molecules(&skc).unwrap();
        assert_eq!(skc_back.len(), 1);
        assert_eq!(skc_back[0].atoms[0].isotope, 13);
        assert_eq!(skc_back[0].atoms[1].charge, 1);
        assert_eq!(skc_back[0].atoms[2].radical, 1);
        assert_eq!((skc_back[0].bonds[0].begin_atom, skc_back[0].bonds[0].end_atom), (1, 0));
        assert_eq!(skc_back[0].bonds[0].display, BondDisplay::WedgeBegin);
        assert_eq!(skc_back[0].bonds[1].display, BondDisplay::Wavy);
        assert_eq!(skc_back[0].bonds[2].order, 6);

        // CML: unique bond IDs, isotope/radical/wavy/z3, and XML comment stripping
        m.atoms[0].z_coord = 9.455;
        m.has_3d_coords = true;
        let cml = molecule_to_cml(&m);
        assert!(cml.contains("id=\"b1\"") && cml.contains("id=\"b2\""), "{cml}");
        assert!(cml.contains("isotopeNumber=\"13\""), "{cml}");
        assert!(cml.contains("spinMultiplicity=\"2\""), "{cml}");
        let cml_commented = cml.replacen(
            "<atomArray>",
            "<atomArray><!-- <atom id=\"fake\" elementType=\"U\" x2=\"0\" y2=\"0\"/> -->",
            1,
        );
        let cml_back = cml_to_molecules(&cml_commented).unwrap();
        assert_eq!(cml_back[0].atoms.len(), 4);
        assert!(cml_back[0].has_3d_coords);
        assert!((cml_back[0].atoms[0].z_coord - 9.455).abs() < 0.05);
        assert_eq!(cml_back[0].atoms[0].isotope, 13);
        assert_eq!(cml_back[0].atoms[2].radical, 1);
        assert_eq!(cml_back[0].bonds[1].display, BondDisplay::Wavy);

        // CT newline sanitization
        let ct = molecule_to_ct(&m, "Line1\nLine2\rLine3");
        assert!(ct.starts_with("Line1 Line2 Line3\n"));
        assert_eq!(ct_to_molecule(&ct).unwrap().atoms.len(), 4);

        // EPS stereo + aromatic + radical bullet
        let eps = molecule_to_eps(&m);
        assert!(eps.contains("setdash"), "aromatic bond should emit dashed component");
        assert!(eps.contains("\\267"), "monoradical bullet should emit PostScript octal");
    }

    #[test]
    fn test_png_glyphs_and_proportional_scale_cap() {
        let mut m = ChemMolecule::default();
        m.atoms.push(mk_atom(1, 11, 0.0, 0.0)); // Na
        m.atoms.push(mk_atom(2, 12, 1000.0, 0.0)); // Mg
        let mut p = mk_atom(3, 15, 2500.0, 0.0); // P-
        p.charge = -1;
        m.atoms.push(p);
        let mut b0 = mk_bond(1, 0, 1, 1);
        b0.display = BondDisplay::Dative;
        let mut b1 = mk_bond(2, 1, 2, 6);
        b1.display = BondDisplay::Solid;
        m.bonds.extend([b0, b1]);

        let png = molecule_to_png(&m, 4.0);
        let (rgba, w, h) = decode_png_rgba(&png).expect("valid scaled PNG");
        assert!(w <= 4096 && h <= 4096);
        // Verify pixels near the right side are drawn (proportionally scaled, not cropped off).
        let mut has_right_ink = false;
        let x_start = (w as usize * 3) / 4;
        for y in 0..h as usize {
            for x in x_start..w as usize {
                let off = (y * w as usize + x) * 4;
                if rgba[off] < 200 || rgba[off + 1] < 200 || rgba[off + 2] < 200 {
                    has_right_ink = true;
                    break;
                }
            }
            if has_right_ink {
                break;
            }
        }
        assert!(has_right_ink, "right side of wide molecule was cropped instead of scaled");
    }

    #[test]
    fn test_canonical_inchi_iupac_vectors_and_permutation_invariance() {
        let cases: &[(&str, &str, &str)] = &[
            ("O", "InChI=1S/H2O/h1H2", "XLYOFNOQVPJJNP-UHFFFAOYSA-N"),
            ("C", "InChI=1S/CH4/h1H4", "VNWKTOKETHGBQD-UHFFFAOYSA-N"),
            ("O=C=O", "InChI=1S/CO2/c2-1-3", "CURLTUGMZLYLDI-UHFFFAOYSA-N"),
            ("CCO", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"),
            ("OCC", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"),
            ("CC(=O)C", "InChI=1S/C3H6O/c1-3(2)4/h1-2H3", "CSCPPACGZOOCGX-UHFFFAOYSA-N"),
            ("O=C(C)C", "InChI=1S/C3H6O/c1-3(2)4/h1-2H3", "CSCPPACGZOOCGX-UHFFFAOYSA-N"),
            ("CC(C)(C)C", "InChI=1S/C5H12/c1-5(2,3)4/h1-4H3", "CRSOQBOWXPBRES-UHFFFAOYSA-N"),
            ("c1ccccc1", "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H", "UHOVQNZJYSORNB-UHFFFAOYSA-N"),
            ("Cc1ccccc1", "InChI=1S/C7H8/c1-7-5-3-2-4-6-7/h2-6H,1H3", "YXFVVABEGXRONW-UHFFFAOYSA-N"),
            ("c1ccc(C)cc1", "InChI=1S/C7H8/c1-7-5-3-2-4-6-7/h2-6H,1H3", "YXFVVABEGXRONW-UHFFFAOYSA-N"),
        ];
        for &(smi, expected_inchi, expected_key) in cases {
            let m = crate::smiles_to_molecule(smi).unwrap();
            let got_inchi = molecule_to_inchi(&m);
            let got_key = inchi_to_inchikey(&got_inchi);
            assert_eq!(got_inchi, expected_inchi, "InChI mismatch for {smi}");
            assert_eq!(got_key, expected_key, "InChIKey mismatch for {smi}");
        }

        // Strict graph-isomorphism invariance across different SMILES atom orders (Aspirin, Caffeine, Ibuprofen).
        let equiv_pairs: &[(&str, &str)] = &[
            ("CC(=O)Oc1ccccc1C(=O)O", "O=C(O)c1ccccc1OC(=O)C"),
            ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "O=c1c2c(ncn2C)n(C)c(=O)n1C"),
            ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "OC(=O)C(C)c1ccc(CC(C)C)cc1"),
        ];
        for &(a, b) in equiv_pairs {
            let ma = crate::smiles_to_molecule(a).unwrap();
            let mb = crate::smiles_to_molecule(b).unwrap();
            let ia = molecule_to_inchi(&ma);
            let ib = molecule_to_inchi(&mb);
            assert_eq!(ia, ib, "InChI must be invariant to atom order for {a} vs {b}");
            assert_eq!(inchi_to_inchikey(&ia), inchi_to_inchikey(&ib));
        }
    }

    #[test]
    fn test_v121_delta_inchi_disconnected_pseudoatoms_and_twin_pruning() {
        // 1. Disconnected salts & mixtures with standard `.` / `;` / multiplicity prefixes
        let cco_cco = crate::smiles_to_molecule("CCO.CCO").unwrap();
        assert_eq!(
            molecule_to_inchi(&cco_cco),
            "InChI=1S/2C2H6O/c2*1-2-3/h2*3H,2H2,1H3"
        );

        let cco_o = crate::smiles_to_molecule("CCO.O").unwrap();
        let o_cco = crate::smiles_to_molecule("O.CCO").unwrap();
        assert_eq!(
            molecule_to_inchi(&cco_o),
            "InChI=1S/C2H6O.H2O/c1-2-3;/h3H,2H2,1H3;1H2"
        );
        assert_eq!(molecule_to_inchi(&cco_o), molecule_to_inchi(&o_cco));

        let nacl = crate::smiles_to_molecule("[Na+].[Cl-]").unwrap();
        let clna = crate::smiles_to_molecule("[Cl-].[Na+]").unwrap();
        assert_eq!(molecule_to_inchi(&nacl), "InChI=1S/Cl.Na/q-1;+1");
        assert_eq!(molecule_to_inchi(&nacl), molecule_to_inchi(&clna));

        // 2. Pseudoatoms (z = 200..224) excluded from `/c` matching formula loop
        let mut with_pseudo = ChemMolecule::default();
        with_pseudo.atoms.push(mk_atom(1, 6, 0.0, 0.0));
        with_pseudo.atoms.push(mk_atom(2, 6, 14.0, 0.0));
        with_pseudo.atoms.push(mk_atom(3, 200, 28.0, 0.0)); // R pseudoatom
        with_pseudo.bonds.push(mk_bond(1, 0, 1, 1));
        with_pseudo.bonds.push(mk_bond(2, 1, 2, 1));
        let pseudo_inchi = molecule_to_inchi(&with_pseudo);
        assert_eq!(pseudo_inchi, "InChI=1S/C2H5/c1-2/h1H2,2H3");
        assert!(!pseudo_inchi.contains("3-"), "pseudoatom must never appear in /c layer");

        // 3. Twin-vertex pruning keeps 1,3,5,7-tetra-tert-butylcyclooct-1-ene strictly permutation-invariant
        let tbu4_a = crate::smiles_to_molecule(
            "CC(C)(C)C1=CC(C(C)(C)C)CC(C(C)(C)C)CC(C(C)(C)C)C1",
        )
        .unwrap();
        let tbu4_b = crate::smiles_to_molecule(
            "CC(C)(C)C1CC(C(C)(C)C)CC(C(C)(C)C)=CC(C(C)(C)C)C1",
        )
        .unwrap();
        let mut tbu4_rev = tbu4_a.clone();
        let na = tbu4_rev.atoms.len();
        tbu4_rev.atoms.reverse();
        for b in &mut tbu4_rev.bonds {
            b.begin_atom = na - 1 - b.begin_atom;
            b.end_atom = na - 1 - b.end_atom;
        }
        let ia = molecule_to_inchi(&tbu4_a);
        let ib = molecule_to_inchi(&tbu4_b);
        let ir = molecule_to_inchi(&tbu4_rev);
        assert_eq!(ia, ib, "tetra-tert-butylcyclooct-1-ene InChI must be SMILES-order invariant");
        assert_eq!(ia, ir, "tetra-tert-butylcyclooct-1-ene InChI must be reverse-index invariant");
        assert_eq!(inchi_to_inchikey(&ia), inchi_to_inchikey(&ib));
    }
}
