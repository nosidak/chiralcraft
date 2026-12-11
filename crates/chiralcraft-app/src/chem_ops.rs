//! Advanced ChiralCraft interactive canvas & chemistry operations:
//! - Ring-interior double bond inward normal detection (ChiralCraft 1:1 visual bond rendering)
//! - Freehand polygon Lasso hit-testing
//! - Mass Fragmentation bond-cleavage exact mass & formula computation
//! - Structure Perspective 3D tilt projection
//! - Clean Up Reaction & Automatic Reaction Atom Mapping
//! - Interactive directory browser helper

use std::collections::{HashMap, VecDeque};
use std::fs;
use std::path::Path;

use chiralcraft_chem::{CcVal, ChemAtom, ChemBond, ChemMolecule};
use chiralcraft_doc::DocumentScene;

use crate::icons::format_chemical_formula;

/// For each bond index belonging to a 3..=8-membered ring, returns a unit vector `(nx, ny)`
/// pointing inward toward the smallest ring's centroid so double bonds render with
/// ChiralCraft's authentic shortened inner parallel line.
pub fn ring_bond_inward_normals(mol: &ChemMolecule) -> HashMap<usize, (f64, f64)> {
    let n = mol.atoms.len();
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.begin_atom < n && b.end_atom < n {
            adj[b.begin_atom].push((b.end_atom, bi));
            adj[b.end_atom].push((b.begin_atom, bi));
        }
    }

    let mut normals = HashMap::new();
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.begin_atom >= n || b.end_atom >= n {
            continue;
        }
        // BFS shortest path from begin_atom to end_atom excluding bond `bi` (max depth 7 => ring <= 8)
        let mut parent: Vec<Option<usize>> = vec![None; n];
        let mut depth: Vec<usize> = vec![usize::MAX; n];
        let mut q = VecDeque::new();
        depth[b.begin_atom] = 0;
        q.push_back(b.begin_atom);

        let mut found = false;
        while let Some(u) = q.pop_front() {
            if depth[u] >= 7 {
                continue;
            }
            for &(v, ebi) in &adj[u] {
                if ebi == bi {
                    continue;
                }
                if depth[v] == usize::MAX {
                    depth[v] = depth[u] + 1;
                    parent[v] = Some(u);
                    if v == b.end_atom {
                        found = true;
                        break;
                    }
                    q.push_back(v);
                }
            }
            if found {
                break;
            }
        }
        if !found {
            continue;
        }
        let mut cycle = vec![b.end_atom];
        let mut cur = b.end_atom;
        while let Some(p) = parent[cur] {
            cycle.push(p);
            if p == b.begin_atom {
                break;
            }
            cur = p;
        }
        if cycle.len() < 3 || cycle.len() > 8 {
            continue;
        }
        let cx = cycle.iter().map(|&i| mol.atoms[i].x).sum::<f64>() / (cycle.len() as f64);
        let cy = cycle.iter().map(|&i| mol.atoms[i].y).sum::<f64>() / (cycle.len() as f64);
        let a1 = &mol.atoms[b.begin_atom];
        let a2 = &mol.atoms[b.end_atom];
        let dx = a2.x - a1.x;
        let dy = a2.y - a1.y;
        let len = dx.hypot(dy).max(1e-6);
        let mut nx = -dy / len;
        let mut ny = dx / len;
        let mx = 0.5 * (a1.x + a2.x);
        let my = 0.5 * (a1.y + a2.y);
        if (cx - mx) * nx + (cy - my) * ny < 0.0 {
            nx = -nx;
            ny = -ny;
        }
        normals.insert(bi, (nx, ny));
    }
    normals
}

/// Ray-casting point-in-polygon check for genuine freehand Lasso selection.
pub fn point_in_polygon(px: f64, py: f64, poly: &[(f64, f64)]) -> bool {
    if poly.len() < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = poly.len() - 1;
    for i in 0..poly.len() {
        let (xi, yi) = poly[i];
        let (xj, yj) = poly[j];
        let intersects = ((yi > py) != (yj > py))
            && (px < (xj - xi) * (py - yi) / ((yj - yi).abs().max(1e-12) * (yj - yi).signum()) + xi);
        if intersects {
            inside = !inside;
        }
        j = i;
    }
    inside
}

fn segments_intersect(a: (f64, f64), b: (f64, f64), c: (f64, f64), d: (f64, f64)) -> bool {
    fn orient(p: (f64, f64), q: (f64, f64), r: (f64, f64)) -> f64 {
        (q.0 - p.0) * (r.1 - p.1) - (q.1 - p.1) * (r.0 - p.0)
    }
    let o1 = orient(a, b, c);
    let o2 = orient(a, b, d);
    let o3 = orient(c, d, a);
    let o4 = orient(c, d, b);
    (o1 * o2 < 0.0) && (o3 * o4 < 0.0)
}

/// ChiralCraft `Mass Fragmentation` tool:
/// Cuts all bonds crossed by `(p1, p2)` and computes exact formula & monoisotopic exact mass
/// for each resulting radical fragment (matching ChiralCraft's homolytic bond cleavage report).
pub fn fragment_molecule_by_line(
    mol: &ChemMolecule,
    p1: (f64, f64),
    p2: (f64, f64),
) -> Vec<(String, f64, (f64, f64))> {
    let mut cut_bonds = Vec::new();
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.begin_atom < mol.atoms.len() && b.end_atom < mol.atoms.len() {
            let a1 = (mol.atoms[b.begin_atom].x, mol.atoms[b.begin_atom].y);
            let a2 = (mol.atoms[b.end_atom].x, mol.atoms[b.end_atom].y);
            if segments_intersect(p1, p2, a1, a2) {
                cut_bonds.push(bi);
            }
        }
    }
    if cut_bonds.is_empty() {
        return Vec::new();
    }

    let n = mol.atoms.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (bi, b) in mol.bonds.iter().enumerate() {
        if cut_bonds.contains(&bi) || b.begin_atom >= n || b.end_atom >= n {
            continue;
        }
        adj[b.begin_atom].push(b.end_atom);
        adj[b.end_atom].push(b.begin_atom);
    }

    let orig_val = CcVal::compute(mol);
    let mut visited = vec![false; n];
    let mut out = Vec::new();
    for start in 0..n {
        if visited[start] {
            continue;
        }
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        visited[start] = true;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for &v in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    q.push_back(v);
                }
            }
        }
        // Build sub-molecule preserving exact pre-cleavage H counts on cleaved atoms
        // (homolytic cleavage: no extra H gained, even for triple/aromatic/C-H cuts).
        let mut idx_map = HashMap::new();
        let mut sub = ChemMolecule::default();
        for (new_i, &old_i) in comp.iter().enumerate() {
            idx_map.insert(old_i, new_i);
            let mut a: ChemAtom = mol.atoms[old_i].clone();
            let cleaved_orders: i32 = cut_bonds
                .iter()
                .filter(|&&bi| mol.bonds[bi].begin_atom == old_i || mol.bonds[bi].end_atom == old_i)
                .map(|&bi| match mol.bonds[bi].order {
                    6 => 1,
                    o => o.clamp(1, 3),
                })
                .sum();
            if cleaved_orders > 0 {
                // `CcVal::compute` interprets `explicit_num_hydrogens` as total H (implicit + explicit)
                // and overrides radical H subtraction, so adding `kept_explicit_h` freezes the exact
                // pre-cleavage implicit H count regardless of whether C-C, C=C, C#C, aromatic, or C-H was cut.
                let kept_explicit_h = adj[old_i]
                    .iter()
                    .filter(|&&nbr| matches!(mol.atoms[nbr].z, 1 | 225 | 226))
                    .count() as i32;
                a.explicit_num_hydrogens = Some(i32::from(orig_val.implicit_h(old_i)) + kept_explicit_h);
                a.radical = a.radical.max(1);
            }
            sub.atoms.push(a);
        }
        for (bi, b) in mol.bonds.iter().enumerate() {
            if cut_bonds.contains(&bi) {
                continue;
            }
            if let (Some(&ni), Some(&nj)) = (idx_map.get(&b.begin_atom), idx_map.get(&b.end_atom)) {
                let mut nb: ChemBond = b.clone();
                nb.begin_atom = ni;
                nb.end_atom = nj;
                sub.bonds.push(nb);
            }
        }
        let mut fp = sub.compute_formula_properties();
        let formula = format_chemical_formula(&fp.get_formula());
        let em = fp.get_exact_mass().val;
        let cx = sub.atoms.iter().map(|a| a.x).sum::<f64>() / (sub.atoms.len().max(1) as f64);
        let cy = sub.atoms.iter().map(|a| a.y).sum::<f64>() / (sub.atoms.len().max(1) as f64);
        out.push((formula, em, (cx, cy)));
    }
    out
}

/// ChiralCraft `Structure Perspective` tool: applies 3D yaw/pitch foreshortening around centroid.
pub fn apply_perspective_tilt(mol: &mut ChemMolecule, dx: f64, dy: f64) {
    if mol.atoms.is_empty() {
        return;
    }
    let cx = mol.atoms.iter().map(|a| a.x).sum::<f64>() / (mol.atoms.len() as f64);
    let cy = mol.atoms.iter().map(|a| a.y).sum::<f64>() / (mol.atoms.len() as f64);
    let yaw = (dx * 0.015).clamp(-1.1, 1.1);
    let pitch = (dy * 0.015).clamp(-1.1, 1.1);
    let (sy, cyw) = yaw.sin_cos();
    let (sp, cp) = pitch.sin_cos();
    let focal = 260.0;
    for a in &mut mol.atoms {
        let x0 = a.x - cx;
        let y0 = a.y - cy;
        let z0 = a.z_coord;
        // Rotate around Y (yaw)
        let x1 = x0 * cyw + z0 * sy;
        let z1 = -x0 * sy + z0 * cyw;
        // Rotate around X (pitch)
        let y2 = y0 * cp - z1 * sp;
        let z2 = y0 * sp + z1 * cp;
        let scale = focal / (focal - z2).max(40.0);
        a.x = cx + x1 * scale;
        a.y = cy + y2 * scale;
        a.z_coord = z2;
    }
}

/// ChiralCraft `Structure > Clean Up Reaction` (`P13` parity):
/// Aligns reactants to the left of the reaction arrow and products to the right along a common midline
/// with exact `15.10 pt` margins and `30.20 pt` minimum arrow length.
pub fn clean_up_reaction(scene: &mut DocumentScene) -> bool {
    if scene.molecules.len() < 2 {
        return false;
    }
    let (arrow_mid_x, arrow_y) = if let Some(arr) = scene.arrows.first_mut() {
        let mid_x = 0.5 * (arr.tail.0 + arr.head.0);
        let mid_y = 0.5 * (arr.tail.1 + arr.head.1);
        let half_len = ((arr.head.0 - arr.tail.0).hypot(arr.head.1 - arr.tail.1) * 0.5).max(15.10);
        let rtl = arr.head.0 < arr.tail.0;
        if rtl {
            arr.tail = (mid_x + half_len, mid_y);
            arr.head = (mid_x - half_len, mid_y);
        } else {
            arr.tail = (mid_x - half_len, mid_y);
            arr.head = (mid_x + half_len, mid_y);
        }
        (mid_x, mid_y)
    } else {
        // Auto-place reaction arrow between first and second half of molecules
        let non_empty: Vec<&ChemMolecule> = scene
            .molecules
            .iter()
            .filter(|m| !m.atoms.is_empty())
            .collect();
        let denom = non_empty.len().max(1) as f64;
        let all_cx: f64 = non_empty
            .iter()
            .map(|m| m.atoms.iter().map(|a| a.x).sum::<f64>() / (m.atoms.len() as f64))
            .sum::<f64>()
            / denom;
        let all_cy: f64 = non_empty
            .iter()
            .map(|m| m.atoms.iter().map(|a| a.y).sum::<f64>() / (m.atoms.len() as f64))
            .sum::<f64>()
            / denom;
        (all_cx, all_cy)
    };

    let (arrow_left, arrow_right) = if let Some(arr) = scene.arrows.first() {
        (arr.tail.0.min(arr.head.0), arr.tail.0.max(arr.head.0))
    } else {
        (arrow_mid_x - 15.10, arrow_mid_x + 15.10)
    };

    let mut left_mols = Vec::new();
    let mut right_mols = Vec::new();
    for (mi, m) in scene.molecules.iter().enumerate() {
        if m.atoms.is_empty() {
            continue;
        }
        let cx = m.atoms.iter().map(|a| a.x).sum::<f64>() / (m.atoms.len() as f64);
        if cx <= arrow_mid_x {
            left_mols.push((mi, cx));
        } else {
            right_mols.push((mi, cx));
        }
    }
    if scene.arrows.is_empty() && right_mols.is_empty() && left_mols.len() >= 2 {
        let split = left_mols.len() / 2;
        right_mols = left_mols.split_off(split);
    }
    left_mols.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
    right_mols.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));

    let margin = 15.10;
    let mut cursor_x = arrow_left - margin;
    for (mi, _) in left_mols {
        let m = &mut scene.molecules[mi];
        let min_x = m.atoms.iter().map(|a| a.x).fold(f64::INFINITY, f64::min);
        let max_x = m.atoms.iter().map(|a| a.x).fold(f64::NEG_INFINITY, f64::max);
        let min_y = m.atoms.iter().map(|a| a.y).fold(f64::INFINITY, f64::min);
        let max_y = m.atoms.iter().map(|a| a.y).fold(f64::NEG_INFINITY, f64::max);
        let dx = cursor_x - max_x;
        let dy = arrow_y - 0.5 * (min_y + max_y);
        for a in &mut m.atoms {
            a.x += dx;
            a.y += dy;
        }
        cursor_x -= (max_x - min_x) + margin * 1.4;
    }

    let mut cursor_x = arrow_right + margin;
    for (mi, _) in right_mols {
        let m = &mut scene.molecules[mi];
        let min_x = m.atoms.iter().map(|a| a.x).fold(f64::INFINITY, f64::min);
        let max_x = m.atoms.iter().map(|a| a.x).fold(f64::NEG_INFINITY, f64::max);
        let min_y = m.atoms.iter().map(|a| a.y).fold(f64::INFINITY, f64::min);
        let max_y = m.atoms.iter().map(|a| a.y).fold(f64::NEG_INFINITY, f64::max);
        let dx = cursor_x - min_x;
        let dy = arrow_y - 0.5 * (min_y + max_y);
        for a in &mut m.atoms {
            a.x += dx;
            a.y += dy;
        }
        cursor_x += (max_x - min_x) + margin * 1.4;
    }
    true
}

/// ChiralCraft `Structure > Map Reaction Atoms`:
/// Automatically pairs atoms on the reactant side (left of arrow) with matching-element atoms
/// on the product side (right of arrow), assigning sequential map IDs `1..=k`.
pub fn auto_map_reaction_atoms(scene: &DocumentScene) -> HashMap<(usize, usize), u32> {
    let mut map = HashMap::new();
    if scene.molecules.len() < 2 {
        return map;
    }
    let split_x = if let Some(arr) = scene.arrows.first() {
        0.5 * (arr.tail.0 + arr.head.0)
    } else {
        let xs: Vec<f64> = scene
            .molecules
            .iter()
            .filter(|m| !m.atoms.is_empty())
            .map(|m| m.atoms.iter().map(|a| a.x).sum::<f64>() / (m.atoms.len() as f64))
            .collect();
        xs.iter().sum::<f64>() / (xs.len().max(1) as f64)
    };

    let mut lhs_atoms: Vec<(usize, usize, i32)> = Vec::new();
    let mut rhs_atoms: Vec<(usize, usize, i32)> = Vec::new();
    for (mi, m) in scene.molecules.iter().enumerate() {
        if m.atoms.is_empty() {
            continue;
        }
        let cx = m.atoms.iter().map(|a| a.x).sum::<f64>() / (m.atoms.len() as f64);
        for (ai, a) in m.atoms.iter().enumerate() {
            if cx <= split_x {
                lhs_atoms.push((mi, ai, a.z));
            } else {
                rhs_atoms.push((mi, ai, a.z));
            }
        }
    }

    let mut rhs_used = vec![false; rhs_atoms.len()];
    let mut next_num = 1_u32;
    for &(lmi, lai, lz) in &lhs_atoms {
        if let Some(pos) = rhs_atoms
            .iter()
            .enumerate()
            .position(|(idx, &(_, _, rz))| !rhs_used[idx] && rz == lz)
        {
            rhs_used[pos] = true;
            let (rmi, rai, _) = rhs_atoms[pos];
            map.insert((lmi, lai), next_num);
            map.insert((rmi, rai), next_num);
            next_num += 1;
        }
    }
    map
}

/// Lists subdirectories and supported chemical files in `dir` for the Open/Save browser.
pub fn list_directory_entries(dir: &Path) -> Vec<(String, bool)> {
    let mut entries = Vec::new();
    if let Ok(rd) = fs::read_dir(dir) {
        for e in rd.flatten() {
            let name = e.file_name().to_string_lossy().to_string();
            if name.starts_with('.') {
                continue;
            }
            let is_dir = e.file_type().map(|t| t.is_dir()).unwrap_or(false);
            if is_dir || is_supported_chem_file(&name) {
                entries.push((name, is_dir));
            }
        }
    }
    entries.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    entries
}

fn is_supported_chem_file(name: &str) -> bool {
    let low = name.to_lowercase();
    if low == "poscar" || low == "contcar" || low.ends_with(".vasp") || low.ends_with(".poscar") {
        return true;
    }
    [
        ".cdxml", ".cdx", ".cds", ".mol", ".sdf", ".sd", ".rxn", ".ct", ".cml", ".tgf", ".skc",
        ".xyz", ".cif", ".pdb", ".out", ".log", ".inp", ".gjf", ".molden", ".jdx", ".dx", ".svg",
        ".png", ".pdf", ".eps", ".emf", ".sln", ".inchi", ".smi", ".smiles",
    ]
        .iter()
        .any(|ext| low.ends_with(ext))
}

/// Snaps a dragged bond endpoint `(ex, ey)` to ChiralCraft's `Fixed Lengths` and `Fixed Angles` (`15°` steps).
pub fn snap_bond_endpoint(
    sx: f64,
    sy: f64,
    ex: f64,
    ey: f64,
    fixed_lengths: bool,
    fixed_angles: bool,
    bond_length_pt: f64,
) -> (f64, f64) {
    let dx = ex - sx;
    let dy = ey - sy;
    let raw_len = dx.hypot(dy);
    if raw_len < 1e-4 {
        return (ex, ey);
    }
    let mut ang = dy.atan2(dx);
    if fixed_angles {
        let step = 15.0_f64.to_radians();
        ang = (ang / step).round() * step;
    }
    let len = if fixed_lengths { bond_length_pt } else { raw_len };
    (sx + len * ang.cos(), sy + len * ang.sin())
}

/// Standard ChiralCraft CPK element display color (`Colors > By Element`).
pub fn cpk_element_color(z: i32) -> egui::Color32 {
    use egui::Color32;
    match z {
        7 => Color32::from_rgb(0, 0, 220),       // N = blue
        8 => Color32::from_rgb(220, 0, 0),       // O = red
        9 => Color32::from_rgb(0, 160, 110),     // F = teal-green
        15 => Color32::from_rgb(210, 90, 0),     // P = orange
        16 => Color32::from_rgb(185, 150, 0),    // S = dark yellow
        17 => Color32::from_rgb(0, 155, 0),      // Cl = green
        35 => Color32::from_rgb(155, 50, 30),    // Br = brown
        53 => Color32::from_rgb(140, 0, 180),    // I = purple
        5 => Color32::from_rgb(190, 90, 120),    // B = rose
        14 => Color32::from_rgb(110, 110, 140),  // Si = slate
        _ => Color32::BLACK,
    }
}

/// Scales selected molecules around `(anchor_x, anchor_y)` by `(sx, sy)` (interactive 8-handle resize).
pub fn scale_selected_molecules(
    mols: &mut [ChemMolecule],
    selected: &[usize],
    anchor_x: f64,
    anchor_y: f64,
    sx: f64,
    sy: f64,
) {
    for &mi in selected {
        if let Some(m) = mols.get_mut(mi) {
            for a in &mut m.atoms {
                a.x = anchor_x + (a.x - anchor_x) * sx;
                a.y = anchor_y + (a.y - anchor_y) * sy;
            }
        }
    }
}

/// Rotates selected molecules around `(cx, cy)` by `angle_rad` (interactive top rotation handle).
pub fn rotate_selected_molecules(
    mols: &mut [ChemMolecule],
    selected: &[usize],
    cx: f64,
    cy: f64,
    angle_rad: f64,
) {
    let (s, c) = angle_rad.sin_cos();
    for &mi in selected {
        if let Some(m) = mols.get_mut(mi) {
            for a in &mut m.atoms {
                let dx = a.x - cx;
                let dy = a.y - cy;
                a.x = cx + dx * c - dy * s;
                a.y = cy + dx * s + dy * c;
            }
        }
    }
}

/// Parses a standard InChI string (`InChI=1S/<formula>/c<conn>...`) into a 2D `ChemMolecule`
/// for `Edit > Paste Special > InChI...`.
pub fn inchi_to_molecule(inchi: &str) -> Result<ChemMolecule, String> {
    let s = inchi.trim();
    if !s.starts_with("InChI=") {
        return Err("InChI string must start with 'InChI='".to_string());
    }
    let layers: Vec<&str> = s.split('/').collect();
    if layers.len() < 2 {
        return Err("Missing formula layer in InChI".to_string());
    }
    let formula = layers[1];
    // Parse heavy atoms from Hill formula layer (supporting multi-component `.`-separated fragments)
    const MAX_INCHI_ATOMS: usize = 10_000;
    let mut heavy_zs: Vec<i32> = Vec::new();
    let mut comp_offsets: Vec<usize> = Vec::new();
    let mut has_formula_h = false;
    for raw_comp in formula.split('.') {
        let mut comp_mult = 1usize;
        let mut rest = raw_comp;
        let lead_digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
        if !lead_digits.is_empty() {
            comp_mult = lead_digits.parse::<usize>().unwrap_or(1).clamp(1, 200);
            rest = &rest[lead_digits.len()..];
        }
        let mut comp_zs: Vec<i32> = Vec::new();
        let chars: Vec<char> = rest.chars().collect();
        let mut i = 0usize;
        while i < chars.len() {
            if chars[i].is_ascii_uppercase() {
                let mut sym = String::new();
                sym.push(chars[i]);
                i += 1;
                while i < chars.len() && chars[i].is_ascii_lowercase() {
                    sym.push(chars[i]);
                    i += 1;
                }
                let mut num_s = String::new();
                while i < chars.len() && chars[i].is_ascii_digit() {
                    num_s.push(chars[i]);
                    i += 1;
                }
                let cnt: usize = if num_s.is_empty() {
                    1
                } else {
                    num_s.parse::<usize>().map_err(|_| format!("Invalid atom count '{num_s}' in InChI formula"))?
                };
                if cnt > MAX_INCHI_ATOMS {
                    return Err(format!("InChI atom count exceeds maximum ({MAX_INCHI_ATOMS})"));
                }
                if sym == "H" {
                    has_formula_h = true;
                } else {
                    let z = chiralcraft_chem::get_element_by_symbol(&sym)
                        .map(|e| e.z)
                        .ok_or_else(|| format!("Unknown element '{sym}' in InChI formula"))?;
                    if comp_zs.len().saturating_add(cnt) > MAX_INCHI_ATOMS {
                        return Err(format!("InChI atom count exceeds maximum ({MAX_INCHI_ATOMS})"));
                    }
                    for _ in 0..cnt {
                        comp_zs.push(z);
                    }
                }
            } else {
                i += 1;
            }
        }
        for _ in 0..comp_mult {
            if heavy_zs.len().saturating_add(comp_zs.len()) > MAX_INCHI_ATOMS {
                return Err(format!("InChI atom count exceeds maximum ({MAX_INCHI_ATOMS})"));
            }
            comp_offsets.push(heavy_zs.len());
            heavy_zs.extend_from_slice(&comp_zs);
        }
    }
    if heavy_zs.is_empty() {
        return Err("No heavy atoms found in InChI formula".to_string());
    }
    let mut mol = ChemMolecule::default();
    for (idx, &z) in heavy_zs.iter().enumerate() {
        let mut a = ChemAtom::new((idx + 1) as u32, z);
        a.x = (idx as f64) * 14.4;
        a.y = ((idx % 2) as f64) * 10.0;
        mol.atoms.push(a);
    }

    let max_comps = comp_offsets.len().max(1);
    fn expand_segs<'a>(body: &'a str, max_comps: usize) -> Vec<&'a str> {
        let mut segs: Vec<&'a str> = Vec::new();
        for seg in body.split(';') {
            match seg.split_once('*') {
                Some((n, rest)) if !n.is_empty() && n.chars().all(|c| c.is_ascii_digit()) => {
                    let reps = n.parse::<usize>().unwrap_or(1).clamp(1, max_comps);
                    segs.extend(std::iter::repeat(rest).take(reps));
                }
                _ => segs.push(seg),
            }
        }
        segs
    }

    // Parse `/c` connectivity layer (e.g. `c1-2-3(4)5-1;1-2`), searching only after version & formula
    if let Some(c_layer) = layers.iter().skip(2).find(|l| l.starts_with('c')) {
        let mut next_bid = (mol.atoms.len() + 1) as u32;
        let mut add_bond = |m: &mut ChemMolecule, u: usize, v: usize| {
            if u < m.atoms.len() && v < m.atoms.len() && u != v
                && !m.bonds.iter().any(|b| (b.begin_atom == u && b.end_atom == v) || (b.begin_atom == v && b.end_atom == u))
            {
                m.bonds.push(ChemBond {
                    id: next_bid,
                    begin_atom: u,
                    end_atom: v,
                    order: 1,
                    display: chiralcraft_chem::BondDisplay::Solid,
                    visible: true,
                    ignore_warnings: false,
                });
                next_bid += 1;
            }
        };
        let segs = expand_segs(&c_layer[1..], max_comps);
        for (comp_i, seg) in segs.into_iter().enumerate() {
            let Some(&offset) = comp_offsets.get(comp_i) else {
                continue;
            };
            let comp_end = comp_offsets.get(comp_i + 1).copied().unwrap_or(mol.atoms.len());
            let bchars: Vec<char> = seg.chars().collect();
            let mut pos = 0usize;
            let mut stack: Vec<usize> = Vec::new();
            let mut prev: Option<usize> = None;
            while pos < bchars.len() {
                match bchars[pos] {
                    '0'..='9' => {
                        let mut ns = String::new();
                        while pos < bchars.len() && bchars[pos].is_ascii_digit() {
                            ns.push(bchars[pos]);
                            pos += 1;
                        }
                        if let Ok(n1) = ns.parse::<usize>() {
                            if n1 > 0 {
                                if let Some(idx) = offset.checked_add(n1 - 1) {
                                    if idx >= offset && idx < comp_end {
                                        if let Some(p) = prev {
                                            add_bond(&mut mol, p, idx);
                                        }
                                        prev = Some(idx);
                                    } else {
                                        prev = None;
                                    }
                                } else {
                                    prev = None;
                                }
                            }
                        }
                    }
                    '-' => { pos += 1; }
                    '(' => {
                        if let Some(p) = prev {
                            stack.push(p);
                        }
                        pos += 1;
                    }
                    ',' => {
                        prev = stack.last().copied();
                        pos += 1;
                    }
                    ')' => {
                        prev = stack.pop();
                        pos += 1;
                    }
                    _ => { pos += 1; }
                }
            }
        }
    }

    // Parse `/h` hydrogen layer (e.g. `h1-6H`, `h1-2H3`, `h2-5H,1H3,(H,11,12)`)
    let mut h_counts = vec![0i32; mol.atoms.len()];
    let h_layer = layers.iter().skip(2).find(|l| l.starts_with('h'));
    if let Some(hl) = h_layer {
        for (comp_i, seg) in expand_segs(&hl[1..], max_comps).into_iter().enumerate() {
            let Some(&offset) = comp_offsets.get(comp_i) else {
                continue;
            };
            let comp_end = comp_offsets.get(comp_i + 1).copied().unwrap_or(mol.atoms.len());
            parse_inchi_h_segment(seg, offset, comp_end, &mut h_counts);
        }
    }

    // Parse `/q` charge layer (e.g. `q+1`, `q-1`, `q+1;-1`)
    if let Some(q_layer) = layers.iter().skip(2).find(|l| l.starts_with('q')) {
        for (comp_i, seg) in expand_segs(&q_layer[1..], max_comps).into_iter().enumerate() {
            let Some(&offset) = comp_offsets.get(comp_i) else {
                continue;
            };
            let comp_end = comp_offsets.get(comp_i + 1).copied().unwrap_or(mol.atoms.len());
            let t = seg.trim();
            if t.is_empty() {
                continue;
            }
            if let Ok(chg) = t.parse::<i32>() {
                assign_inchi_component_charge(&mut mol, offset, comp_end, chg, &h_counts);
            }
        }
    }

    // Perceive multiple/aromatic bond orders from valence deficits whenever H counts are known
    if h_layer.is_some() || !has_formula_h {
        perceive_inchi_bond_orders(&mut mol, &h_counts);
    }

    Ok(mol)
}

fn parse_inchi_h_segment(seg: &str, offset: usize, comp_end: usize, h_counts: &mut [i32]) {
    let chars: Vec<char> = seg.chars().collect();
    let mut pos = 0usize;
    let mut pending: Vec<usize> = Vec::new();
    let read_num = |chars: &[char], pos: &mut usize| -> Option<usize> {
        let start = *pos;
        while *pos < chars.len() && chars[*pos].is_ascii_digit() {
            *pos += 1;
        }
        if *pos == start {
            return None;
        }
        let s: String = chars[start..*pos].iter().collect();
        s.parse::<usize>().ok()
    };
    while pos < chars.len() {
        match chars[pos] {
            '(' => {
                // Mobile-H group: `(H,5,6)` or `(H2,5,6,7)` or `(H-,3,4)`
                pos += 1;
                let mut mob_h = 0usize;
                if pos < chars.len() && chars[pos] == 'H' {
                    pos += 1;
                    mob_h = read_num(&chars, &mut pos).unwrap_or(1);
                }
                let mut cands: Vec<usize> = Vec::new();
                while pos < chars.len() && chars[pos] != ')' {
                    if chars[pos].is_ascii_digit() {
                        if let Some(a1) = read_num(&chars, &mut pos) {
                            let a2 = if pos < chars.len() && chars[pos] == '-' {
                                pos += 1;
                                read_num(&chars, &mut pos).unwrap_or(a1)
                            } else {
                                a1
                            };
                            if a1 > 0 && a2 >= a1 {
                                if let (Some(s), Some(e)) = (offset.checked_add(a1 - 1), offset.checked_add(a2 - 1)) {
                                    if s >= offset && e < comp_end {
                                        for idx in s..=e {
                                            cands.push(idx);
                                        }
                                    }
                                }
                            }
                        }
                    } else {
                        pos += 1;
                    }
                }
                if pos < chars.len() && chars[pos] == ')' {
                    pos += 1;
                }
                if mob_h > 0 && !cands.is_empty() {
                    let max_mob_h = cands.len().saturating_mul(8);
                    let clamped = mob_h.min(max_mob_h);
                    let q = (clamped / cands.len()).min(i32::MAX as usize) as i32;
                    let r = clamped % cands.len();
                    for (idx, &target) in cands.iter().enumerate() {
                        let add = q.saturating_add(if idx < r { 1 } else { 0 });
                        h_counts[target] = h_counts[target].saturating_add(add);
                    }
                }
            }
            '0'..='9' => {
                if let Some(a1) = read_num(&chars, &mut pos) {
                    let a2 = if pos < chars.len() && chars[pos] == '-' {
                        pos += 1;
                        read_num(&chars, &mut pos).unwrap_or(a1)
                    } else {
                        a1
                    };
                    if a1 > 0 && a2 >= a1 {
                        if let (Some(s), Some(e)) = (offset.checked_add(a1 - 1), offset.checked_add(a2 - 1)) {
                            if s >= offset && e < comp_end {
                                for idx in s..=e {
                                    pending.push(idx);
                                }
                            }
                        }
                    }
                }
            }
            'H' => {
                pos += 1;
                let hc = read_num(&chars, &mut pos).unwrap_or(1) as i32;
                if pending.is_empty() && comp_end == offset + 1 {
                    h_counts[offset] = h_counts[offset].saturating_add(hc);
                } else {
                    for idx in pending.drain(..) {
                        h_counts[idx] = h_counts[idx].saturating_add(hc);
                    }
                }
            }
            ',' => {
                pos += 1;
            }
            _ => {
                pos += 1;
            }
        }
    }
}

fn assign_inchi_component_charge(
    mol: &mut ChemMolecule,
    offset: usize,
    comp_end: usize,
    chg: i32,
    h_counts: &[i32],
) {
    if chg == 0 || offset >= comp_end || comp_end > mol.atoms.len() {
        return;
    }
    if comp_end - offset == 1 {
        mol.atoms[offset].charge = chg;
        return;
    }
    let mut deg = vec![0i32; mol.atoms.len()];
    for b in &mol.bonds {
        if b.begin_atom < deg.len() && b.end_atom < deg.len() {
            deg[b.begin_atom] += 1;
            deg[b.end_atom] += 1;
        }
    }
    let neutral_val = |z: i32| -> i32 {
        match z {
            5 => 3,
            6 | 14 => 4,
            7 | 15 => 3,
            8 | 16 => 2,
            9 | 17 | 35 | 53 => 1,
            _ => 0,
        }
    };
    let mut remaining = chg;
    while remaining > 0 {
        // Prefer an atom exceeding neutral valence (e.g. N with 4 bonds/H, O with 3)
        let target = (offset..comp_end)
            .find(|&i| {
                let nv = neutral_val(mol.atoms[i].z);
                nv > 0 && deg[i] + h_counts[i] > nv + mol.atoms[i].charge
            })
            .or_else(|| (offset..comp_end).find(|&i| matches!(mol.atoms[i].z, 7 | 8 | 15 | 16)))
            .unwrap_or(offset);
        mol.atoms[target].charge += 1;
        remaining -= 1;
    }
    while remaining < 0 {
        // Prefer B/Al with 4 bonds/H or an under-bonded electronegative heteroatom (e.g. terminal O-)
        let target = (offset..comp_end)
            .find(|&i| {
                matches!(mol.atoms[i].z, 5 | 13)
                    && deg[i] + h_counts[i] == 4
                    && mol.atoms[i].charge == 0
            })
            .or_else(|| {
                (offset..comp_end).find(|&i| {
                    matches!(mol.atoms[i].z, 8 | 16 | 7 | 9 | 17 | 35 | 53)
                        && deg[i] == 1
                        && h_counts[i] == 0
                        && mol.atoms[i].charge == 0
                })
            })
            .or_else(|| {
                (offset..comp_end).find(|&i| {
                    let nv = neutral_val(mol.atoms[i].z);
                    nv > 0
                        && matches!(mol.atoms[i].z, 8 | 16 | 7 | 9 | 17 | 35 | 53)
                        && deg[i] + h_counts[i] < nv + mol.atoms[i].charge
                })
            })
            .or_else(|| (offset..comp_end).find(|&i| matches!(mol.atoms[i].z, 8 | 16 | 7)))
            .unwrap_or(offset);
        mol.atoms[target].charge -= 1;
        remaining += 1;
    }
}

fn perceive_inchi_bond_orders(mol: &mut ChemMolecule, h_counts: &[i32]) {
    let n = mol.atoms.len();
    let m = mol.bonds.len();
    if n == 0 || m == 0 {
        return;
    }
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (bi, b) in mol.bonds.iter().enumerate() {
        if b.begin_atom < n && b.end_atom < n {
            adj[b.begin_atom].push((b.end_atom, bi));
            adj[b.end_atom].push((b.begin_atom, bi));
        }
    }
    let mut deficits = vec![0i32; n];
    for i in 0..n {
        let sbo = adj[i].len() as i32;
        let h_cnt = h_counts[i];
        let used = sbo + h_cnt;
        let term_o = adj[i]
            .iter()
            .filter(|&&(v, _)| {
                mol.atoms[v].z == 8 && mol.atoms[v].charge == 0 && adj[v].len() == 1 && h_counts[v] == 0
            })
            .count() as i32;
        let target = match (mol.atoms[i].z, mol.atoms[i].charge) {
            (1, 0) => 1,
            (5, 0) => 3,
            (5, -1) => 4,
            (6, 0) => 4,
            (6, 1) | (6, -1) => 3,
            (7, 0) => {
                if used > 3 || (used == 3 && h_cnt == 0 && term_o >= 2) {
                    5
                } else {
                    3
                }
            }
            (7, 1) => 4,
            (7, -1) => 2,
            (8, 0) => 2,
            (8, 1) => 3,
            (8, -1) => 1,
            (9, 0) => 1,
            (14, 0) => 4,
            (15, 0) => {
                if used <= 3 { 3 } else { 5 }
            }
            (15, 1) => 4,
            (16, 0) => {
                if used <= 2 {
                    2
                } else if used == 3 {
                    4
                } else if used == 4 && term_o >= 2 {
                    6
                } else if used <= 4 {
                    4
                } else {
                    6
                }
            }
            (16, 1) => 3,
            (16, -1) => 1,
            (17 | 35 | 53, 0) => {
                if used <= 1 {
                    1
                } else if used == 2 && term_o >= 1 {
                    3
                } else if used == 3 && term_o >= 2 {
                    5
                } else if used == 4 && term_o >= 3 {
                    7
                } else {
                    used
                }
            }
            (9 | 17 | 35 | 53, -1) => 0,
            _ => used,
        };
        deficits[i] = (target - used).max(0);
    }

    let mut orders: Vec<i32> = mol.bonds.iter().map(|b| b.order).collect();
    let mut trial_def = deficits.clone();
    let mut trial_ord = orders.clone();
    let mut steps = 0usize;
    if solve_inchi_deficits(&adj, &mut trial_def, &mut trial_ord, &mut steps) {
        orders = trial_ord;
    } else {
        // Greedy fallback: resolve forced single-neighbor bonds first, then remaining pairs
        let mut progressed = true;
        while progressed {
            progressed = false;
            for u in 0..n {
                if deficits[u] <= 0 {
                    continue;
                }
                let cands: Vec<(usize, usize)> = adj[u]
                    .iter()
                    .copied()
                    .filter(|&(v, bi)| deficits[v] > 0 && orders[bi] < 3)
                    .collect();
                if cands.len() == 1 {
                    let (v, bi) = cands[0];
                    let add = deficits[u].min(deficits[v]).min(3 - orders[bi]);
                    if add > 0 {
                        orders[bi] += add;
                        deficits[u] -= add;
                        deficits[v] -= add;
                        progressed = true;
                    }
                }
            }
            if !progressed {
                for (bi, b) in mol.bonds.iter().enumerate() {
                    if b.begin_atom < n && b.end_atom < n && orders[bi] < 3
                        && deficits[b.begin_atom] > 0 && deficits[b.end_atom] > 0
                    {
                        orders[bi] += 1;
                        deficits[b.begin_atom] -= 1;
                        deficits[b.end_atom] -= 1;
                        progressed = true;
                        break;
                    }
                }
            }
        }
    }
    for (b, ord) in mol.bonds.iter_mut().zip(orders) {
        b.order = ord;
    }
}

fn solve_inchi_deficits(
    adj: &[Vec<(usize, usize)>],
    deficits: &mut [i32],
    orders: &mut [i32],
    steps: &mut usize,
) -> bool {
    let mut changes: Vec<(usize, usize, usize, i32)> = Vec::new();
    let rollback = |changes: &[(usize, usize, usize, i32)], deficits: &mut [i32], orders: &mut [i32]| {
        for &(bi, u, v, add) in changes.iter().rev() {
            orders[bi] -= add;
            deficits[u] += add;
            deficits[v] += add;
        }
    };

    // Deterministic forced-bond propagation
    loop {
        let mut changed = false;
        for u in 0..deficits.len() {
            if deficits[u] <= 0 {
                continue;
            }
            let mut max_cap = 0i32;
            let mut cand_count = 0usize;
            for &(v, bi) in &adj[u] {
                if deficits[v] > 0 && orders[bi] < 3 {
                    max_cap += deficits[v].min(3 - orders[bi]);
                    cand_count += 1;
                }
            }
            if max_cap < deficits[u] {
                rollback(&changes, deficits, orders);
                return false;
            }
            if cand_count == 1 || max_cap == deficits[u] {
                for &(v, bi) in &adj[u] {
                    if deficits[u] <= 0 {
                        break;
                    }
                    if deficits[v] > 0 && orders[bi] < 3 {
                        let add = deficits[u].min(deficits[v]).min(3 - orders[bi]);
                        if add > 0 {
                            orders[bi] += add;
                            deficits[u] -= add;
                            deficits[v] -= add;
                            changes.push((bi, u, v, add));
                            changed = true;
                        }
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }

    // Pick remaining atom with fewest unsaturated neighbors (MRV)
    let mut best_u: Option<(usize, usize)> = None;
    for u in 0..deficits.len() {
        if deficits[u] > 0 {
            let deg = adj[u]
                .iter()
                .filter(|&&(v, bi)| deficits[v] > 0 && orders[bi] < 3)
                .count();
            if best_u.map(|(_, d)| deg < d).unwrap_or(true) {
                best_u = Some((u, deg));
            }
        }
    }
    let Some((u, _)) = best_u else {
        return true;
    };
    if *steps >= 2000 {
        rollback(&changes, deficits, orders);
        return false;
    }

    let cands: Vec<(usize, usize)> = adj[u]
        .iter()
        .copied()
        .filter(|&(v, bi)| deficits[v] > 0 && orders[bi] < 3)
        .collect();
    for (v, bi) in cands {
        *steps += 1;
        orders[bi] += 1;
        deficits[u] -= 1;
        deficits[v] -= 1;
        if solve_inchi_deficits(adj, deficits, orders, steps) {
            return true;
        }
        orders[bi] -= 1;
        deficits[u] += 1;
        deficits[v] += 1;
    }

    rollback(&changes, deficits, orders);
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_inchi_component_multiplier_bonds_every_copy() {
        // Two ethanol molecules: 6 heavy atoms, 2 bonds per copy
        let mol = inchi_to_molecule("InChI=1S/2C2H6O/c2*1-2-3/h2*3H,2H2,1H3").unwrap();
        assert_eq!(mol.atoms.len(), 6);
        assert_eq!(mol.bonds.len(), 4);
        assert!(mol.bonds.iter().any(|b| (b.begin_atom, b.end_atom) == (3, 4)));
        assert!(mol.bonds.iter().any(|b| (b.begin_atom, b.end_atom) == (4, 5)));
        assert!(mol.bonds.iter().all(|b| b.order == 1));
    }

    #[test]
    fn test_inchi_bond_order_and_charge_perception() {
        // Benzene -> 3 alternating double bonds
        let benz = inchi_to_molecule("InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H").unwrap();
        assert_eq!(benz.bonds.iter().filter(|b| b.order == 2).count(), 3);
        let fp = benz.compute_formula_properties();
        assert_eq!(fp.get_formula(), "C6H6");

        // Acetone -> C=O double bond
        let ace = inchi_to_molecule("InChI=1S/C3H6O/c1-3(2)4/h1-2H3").unwrap();
        assert_eq!(ace.bonds.iter().filter(|b| b.order == 2).count(), 1);
        let co = ace.bonds.iter().find(|b| b.order == 2).unwrap();
        assert!(ace.atoms[co.begin_atom].z == 8 || ace.atoms[co.end_atom].z == 8);
        let fp_ace = ace.compute_formula_properties();
        assert_eq!(fp_ace.get_formula(), "C3H6O");

        // Aspirin -> benzene (3 double) + 2 C=O = 5 double bonds
        let asp = inchi_to_molecule("InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)").unwrap();
        assert_eq!(asp.bonds.iter().filter(|b| b.order == 2).count(), 5);
        let fp_asp = asp.compute_formula_properties();
        assert_eq!(fp_asp.get_formula(), "C9H8O4");

        // Multi-component formal charges & out-of-range /c index guard (no cross-component bond)
        let salt = inchi_to_molecule("InChI=1S/Na.Cl/c1-2;/q+1;-1").unwrap();
        assert_eq!(salt.bonds.len(), 0, "out-of-range /c index must not bridge separate components");
        assert_eq!(salt.atoms[0].charge, 1);
        assert_eq!(salt.atoms[1].charge, -1);
    }

    #[test]
    fn test_mass_fragmentation_triple_and_aromatic_bonds() {
        // Acetylene HC#CH: cutting triple bond must produce two CH fragments (not CH2/CH3)
        let mut ethyne = ChemMolecule::default();
        let mut c1 = ChemAtom::new(1, 6);
        c1.x = 0.0;
        let mut c2 = ChemAtom::new(2, 6);
        c2.x = 20.0;
        ethyne.atoms.push(c1);
        ethyne.atoms.push(c2);
        ethyne.bonds.push(ChemBond {
            id: 3,
            begin_atom: 0,
            end_atom: 1,
            order: 3,
            display: chiralcraft_chem::BondDisplay::Solid,
            visible: true,
            ignore_warnings: false,
        });
        let frags = fragment_molecule_by_line(&ethyne, (10.0, -10.0), (10.0, 10.0));
        assert_eq!(frags.len(), 2);
        assert!(frags.iter().all(|(f, _, _)| f == "CH"), "triple bond cut gave {:?}", frags);

        // Aromatic benzene (order == 6): vertical cut through 2 opposite bonds gives two C3H3 fragments
        let mut benz = ChemMolecule::default();
        for i in 0..6 {
            let ang = (i as f64) * std::f64::consts::FRAC_PI_3;
            let mut a = ChemAtom::new((i + 1) as u32, 6);
            a.x = 20.0 * ang.cos();
            a.y = 20.0 * ang.sin();
            benz.atoms.push(a);
        }
        for i in 0..6 {
            benz.bonds.push(ChemBond {
                id: (10 + i) as u32,
                begin_atom: i,
                end_atom: (i + 1) % 6,
                order: 6,
                display: chiralcraft_chem::BondDisplay::Solid,
                visible: true,
                ignore_warnings: false,
            });
        }
        let bfrags = fragment_molecule_by_line(&benz, (0.0, -30.0), (0.0, 30.0));
        assert_eq!(bfrags.len(), 2);
        assert!(
            bfrags.iter().all(|(f, _, _)| f == "C₃H₃"),
            "aromatic cut should preserve exact H count (C₃H₃), got {:?}",
            bfrags
        );
    }

    #[test]
    fn test_clean_up_reaction_preserves_rtl_and_splits_stacked() {
        let mut scene = DocumentScene::default();
        let mut m1 = ChemMolecule::default();
        let mut a1 = ChemAtom::new(1, 6);
        a1.x = 100.0;
        a1.y = 50.0;
        m1.atoms.push(a1);
        let mut m2 = ChemMolecule::default();
        let mut a2 = ChemAtom::new(2, 8);
        a2.x = 100.0;
        a2.y = 120.0;
        m2.atoms.push(a2);
        scene.molecules.push(m1);
        scene.molecules.push(m2);
        assert!(clean_up_reaction(&mut scene));
        assert!(scene.molecules[0].atoms[0].x < scene.molecules[1].atoms[0].x);

        // RTL arrow must stay RTL after cleanup
        scene.arrows.push(chiralcraft_doc::SceneArrow {
            id: 99,
            tail: (220.0, 100.0),
            head: (180.0, 100.0),
            arrowhead_head: "Full".to_string(),
            arrowhead_tail: None,
            no_go: None,
            dipole: false,
        });
        assert!(clean_up_reaction(&mut scene));
        assert!(scene.arrows[0].head.0 < scene.arrows[0].tail.0);
    }

    #[test]
    fn test_inchi_malformed_mobile_h_count_returns_immediately() {
        let mol = inchi_to_molecule("InChI=1S/C2H4O2/c1-2(3)4/h(H999999999,3,4)").unwrap();
        assert_eq!(mol.atoms.len(), 4);
    }
}
