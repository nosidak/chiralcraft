//! Modular File I/O, Atomic Round-Trip Writer, and Linux Wayland/X11 Editable SVG Clipboard Bridge.
//!
//! Handles 22+ chemical, crystallographic, quantum, and lossless editable media formats:
//! `.cdxml`, `.cdx`, `.cds`, `.mol`, `.sdf`, `.rxn`, `.ct`, `.cml`, `.tgf`, `.skc`,
//! `.xyz`, `.cif`, `.pdb`, `POSCAR`/`CONTCAR`, `.inp`/`.gjf`/`.out`/`.log`,
//! editable `.svg`, editable `.png`, editable `.pdf`, `.eps`, `.emf`, `.sln`, `.inchi`.

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::io::Write;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};

use chiralcraft_chem::ChemMolecule;
use chiralcraft_doc::{
    clean_up_structure_preserving_stereo, svg_contains_chiralcraft_document, CopyBackground,
    DocumentSettings, ExportOptions, InteractiveDocument, SceneArrow,
};
use chiralcraft_formats::{
    cif_to_molecule_with_cell, cml_to_molecules, ct_to_molecule, inchi_to_inchikey,
    molecule_to_ct, molecule_to_emf, molecule_to_eps, molecule_to_inchi,
    molecule_to_molfile_v3000, molecule_to_sln, molecule_to_smiles,
    molecule_to_tgf, molecules_to_cml, molecules_to_sdf, molecules_to_skc, molfile_to_molecule,
    molfile_v3000_to_molecule, pdb_to_molecule, poscar_to_molecule_with_cell,
    quantum_file_to_molecule, reaction_to_rxn_v2000, rxn_to_reaction, sdf_to_molecules,
    skc_to_molecules, smiles_to_molecule, tgf_to_molecules, xyz_to_molecule, CdxmlDocument,
    CdxDocument, CrystalUnitCell, MdlRxnFile, SdfRecord,
};

static ATOMIC_TMP_COUNTER: AtomicU64 = AtomicU64::new(1);

pub fn atomic_write_bytes(path: &str, bytes: &[u8]) -> Result<(), String> {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let mut created_tmp = None;
    for attempt in 0..16u32 {
        let seq = ATOMIC_TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let tmp = format!("{path}.tmp.{}.{nanos}.{seq}.{attempt}", std::process::id());
        match fs::OpenOptions::new().write(true).create_new(true).open(&tmp) {
            Ok(mut f) => {
                // Flush to disk before the rename so a crash cannot leave a truncated file in place.
                if let Err(e) = f.write_all(bytes).and_then(|_| f.sync_all()) {
                    drop(f);
                    let _ = fs::remove_file(&tmp);
                    return Err(e.to_string());
                }
                created_tmp = Some(tmp);
                break;
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(_) => break,
        }
    }
    if let Some(tmp) = created_tmp {
        fs::rename(&tmp, path)
            .or_else(|_| {
                let _ = fs::remove_file(&tmp);
                fs::write(path, bytes)
            })
            .map_err(|e| e.to_string())
    } else {
        fs::write(path, bytes).map_err(|e| e.to_string())
    }
}

pub fn atomic_write_text(path: &str, content: &str) -> Result<(), String> {
    atomic_write_bytes(path, content.as_bytes())
}

/// Pushes an Editable SVG (`image/svg+xml`) onto the Linux Wayland (`wl-copy`) or X11 (`xclip`) clipboard
/// so `Ctrl+C` in ChiralCraft pastes directly as a vector graphic into WordCraft / DeckCraft / LibreOffice.
pub fn copy_svg_to_os_clipboard(svg: &str) -> Result<&'static str, String> {
    if cfg!(test) {
        return Err("Test environment".to_string());
    }
    let has_wayland = env::var_os("WAYLAND_DISPLAY").is_some();
    let has_x11 = env::var_os("DISPLAY").is_some();
    if has_wayland {
        if let Ok(mut child) = Command::new("wl-copy")
            .args(["--type", "image/svg+xml"])
            .stdin(Stdio::piped())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
        {
            let write_ok = child
                .stdin
                .take()
                .map(|mut stdin| stdin.write_all(svg.as_bytes()).is_ok())
                .unwrap_or(false);
            let status = child.wait();
            if write_ok && status.map(|s| s.success()).unwrap_or(false) {
                return Ok("Wayland image/svg+xml");
            }
        }
    }
    if has_x11 {
        if let Ok(mut child) = Command::new("xclip")
            .args(["-selection", "clipboard", "-t", "image/svg+xml", "-i"])
            .stdin(Stdio::piped())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
        {
            let write_ok = child
                .stdin
                .take()
                .map(|mut stdin| stdin.write_all(svg.as_bytes()).is_ok())
                .unwrap_or(false);
            let status = child.wait();
            if write_ok && status.map(|s| s.success()).unwrap_or(false) {
                return Ok("X11 image/svg+xml");
            }
        }
    }
    Err("No Wayland/X11 SVG clipboard tool available".to_string())
}

/// Reads an Editable ChiralCraft SVG from the OS clipboard (`image/svg+xml` or SVG text).
pub fn paste_svg_from_os_clipboard() -> Option<String> {
    if cfg!(test) {
        return None;
    }
    if env::var_os("WAYLAND_DISPLAY").is_some() {
        for args in [vec!["--type", "image/svg+xml"], vec![]] {
            if let Ok(out) = Command::new("wl-paste").args(&args).output() {
                if out.status.success() {
                    let s = String::from_utf8_lossy(&out.stdout).to_string();
                    if svg_contains_chiralcraft_document(&s) {
                        return Some(s);
                    }
                }
            }
        }
    }
    if env::var_os("DISPLAY").is_some() {
        for args in [
            vec!["-selection", "clipboard", "-t", "image/svg+xml", "-o"],
            vec!["-selection", "clipboard", "-o"],
        ] {
            if let Ok(out) = Command::new("xclip").args(&args).output() {
                if out.status.success() {
                    let s = String::from_utf8_lossy(&out.stdout).to_string();
                    if svg_contains_chiralcraft_document(&s) {
                        return Some(s);
                    }
                }
            }
        }
    }
    None
}

pub fn load_document_any_with_cell(
    path: &str,
) -> Result<(InteractiveDocument, Option<CrystalUnitCell>), String> {
    // The window title / default Save As name follow the file actually opened, not a stale
    // name stored inside it (CDXML `Name`) or the full path.
    let (mut doc, cell) = load_document_raw(path)?;
    if let Some(f) = std::path::Path::new(path).file_name().and_then(|s| s.to_str()) {
        doc.name = f.to_string();
    }
    Ok((doc, cell))
}

fn load_document_raw(path: &str) -> Result<(InteractiveDocument, Option<CrystalUnitCell>), String> {
    let low = path.to_ascii_lowercase();
    let fname = std::path::Path::new(path)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    if low.ends_with(".svg") {
        let s = fs::read_to_string(path).map_err(|e| e.to_string())?;
        return Ok((InteractiveDocument::from_svg(&s)?, None));
    } else if low.ends_with(".png") {
        let bytes = fs::read(path).map_err(|e| e.to_string())?;
        return Ok((InteractiveDocument::from_png(&bytes)?, None));
    } else if low.ends_with(".pdf") {
        let bytes = fs::read(path).map_err(|e| e.to_string())?;
        return Ok((InteractiveDocument::from_pdf(&bytes)?, None));
    } else if low.ends_with(".cdx") || low.ends_with(".cds") {
        let bytes = fs::read(path).map_err(|e| e.to_string())?;
        let cdxml = CdxDocument::parse(&bytes)
            .map_err(|e| format!("{e:?}"))?
            .to_cdxml();
        Ok((InteractiveDocument::from_cdxml(&cdxml), None))
    } else if low.ends_with(".cdxml") {
        let s = fs::read_to_string(path).map_err(|e| e.to_string())?;
        let cdxml = CdxmlDocument::parse(&s).map_err(|e| format!("{e:?}"))?;
        Ok((InteractiveDocument::from_cdxml(&cdxml), None))
    } else {
        let mut doc =
            InteractiveDocument::new_saved_seed(path, DocumentSettings::acs_document_1996());
        let mut cell_opt = None;
        let mut rxn_split: Option<usize> = None;
        let mols = if low.ends_with(".sdf") || low.ends_with(".sd") {
            sdf_to_molecules(&fs::read_to_string(path).map_err(|e| e.to_string())?)?
                .into_iter()
                .map(|r| r.molecule)
                .collect()
        } else if low.ends_with(".rxn") {
            let rxn = rxn_to_reaction(&fs::read_to_string(path).map_err(|e| e.to_string())?)?;
            rxn_split = Some(rxn.reactants.len());
            let mut all = rxn.reactants;
            all.extend(rxn.products);
            all
        } else if low.ends_with(".mol") {
            let s = fs::read_to_string(path).map_err(|e| e.to_string())?;
            vec![if s.contains("V3000") {
                molfile_v3000_to_molecule(&s)?
            } else {
                molfile_to_molecule(&s)?
            }]
        } else if low.ends_with(".ct") {
            vec![ct_to_molecule(&fs::read_to_string(path).map_err(|e| e.to_string())?)?]
        } else if low.ends_with(".cml") {
            cml_to_molecules(&fs::read_to_string(path).map_err(|e| e.to_string())?)?
        } else if low.ends_with(".tgf") {
            tgf_to_molecules(&fs::read_to_string(path).map_err(|e| e.to_string())?)?
        } else if low.ends_with(".skc") {
            skc_to_molecules(&fs::read(path).map_err(|e| e.to_string())?)?
        } else if low.ends_with(".xyz") {
            vec![xyz_to_molecule(&fs::read_to_string(path).map_err(|e| e.to_string())?)?]
        } else if low.ends_with(".cif") {
            let (m, cell) =
                cif_to_molecule_with_cell(&fs::read_to_string(path).map_err(|e| e.to_string())?)?;
            cell_opt = Some(cell);
            vec![m]
        } else if low.ends_with(".pdb") {
            vec![pdb_to_molecule(&fs::read_to_string(path).map_err(|e| e.to_string())?)?]
        } else if fname == "poscar"
            || fname == "contcar"
            || low.ends_with(".poscar")
            || low.ends_with(".vasp")
        {
            let (m, cell) = poscar_to_molecule_with_cell(
                &fs::read_to_string(path).map_err(|e| e.to_string())?,
            )?;
            cell_opt = Some(cell);
            vec![m]
        } else if low.ends_with(".out")
            || low.ends_with(".log")
            || low.ends_with(".inp")
            || low.ends_with(".gjf")
            || low.ends_with(".molden")
        {
            vec![quantum_file_to_molecule(
                &fs::read_to_string(path).map_err(|e| e.to_string())?,
            )?]
        } else if low.ends_with(".smi") || low.ends_with(".smiles") {
            let txt = fs::read_to_string(path).map_err(|e| e.to_string())?;
            let mut out_mols = Vec::new();
            for line in txt.lines() {
                let t = line.trim();
                if t.is_empty() || t.starts_with('#') {
                    continue;
                }
                if let Some(tok) = t.split_whitespace().next() {
                    if let Ok(mut m) = smiles_to_molecule(tok) {
                        clean_up_structure_preserving_stereo(&mut m, &[], 14.40);
                        out_mols.push(m);
                    }
                }
            }
            if out_mols.is_empty() {
                return Err("No valid SMILES entries found in file".to_string());
            }
            out_mols
        } else {
            return Err("Unsupported input format".to_string());
        };
        let mut mols = mols;
        // Crystal cells keep their fractional frame aligned with the atoms; don't rescale or move those.
        if cell_opt.is_none() {
            chiralcraft_doc::rescale_angstrom_molecules(&mut mols, doc.settings.bond_length_pt);
            if let Some(n_reactants) = rxn_split {
                let gap = 24.0;
                let arrow_len = 48.0;
                let mid_y = 200.0;
                let mut cursor_x = 60.0;
                let place_mol = |m: &mut ChemMolecule, x_cur: &mut f64| {
                    if m.atoms.is_empty() {
                        return;
                    }
                    let min_x = m.atoms.iter().map(|a| a.x).fold(f64::INFINITY, f64::min);
                    let max_x = m.atoms.iter().map(|a| a.x).fold(f64::NEG_INFINITY, f64::max);
                    let min_y = m.atoms.iter().map(|a| a.y).fold(f64::INFINITY, f64::min);
                    let max_y = m.atoms.iter().map(|a| a.y).fold(f64::NEG_INFINITY, f64::max);
                    let dx = *x_cur - min_x;
                    let dy = mid_y - 0.5 * (min_y + max_y);
                    for a in &mut m.atoms {
                        a.x += dx;
                        a.y += dy;
                    }
                    *x_cur += (max_x - min_x) + gap;
                };
                for m in mols.iter_mut().take(n_reactants) {
                    place_mol(m, &mut cursor_x);
                }
                let arrow_tail_x = if n_reactants > 0 { cursor_x } else { cursor_x + gap };
                let arrow_head_x = arrow_tail_x + arrow_len;
                cursor_x = arrow_head_x + gap;
                for m in mols.iter_mut().skip(n_reactants) {
                    place_mol(m, &mut cursor_x);
                }
                let arrow_id = chiralcraft_doc::renumber_molecule_ids(&mut mols, 1);
                doc.scene.molecules.extend(mols);
                doc.scene.arrows.push(SceneArrow {
                    id: arrow_id,
                    tail: (arrow_tail_x, mid_y),
                    head: (arrow_head_x, mid_y),
                    arrowhead_head: "Full".to_string(),
                    arrowhead_tail: None,
                    no_go: None,
                    dipole: false,
                });
                mark_loaded(&mut doc);
                return Ok((doc, cell_opt));
            }
            chiralcraft_doc::layout_imported_molecules(&mut mols, 540.0, 719.75);
        }
        chiralcraft_doc::renumber_molecule_ids(&mut mols, 1);
        doc.scene.molecules.extend(mols);
        mark_loaded(&mut doc);
        Ok((doc, cell_opt))
    }
}

pub fn load_document_any(path: &str) -> Result<InteractiveDocument, String> {
    load_document_any_with_cell(path).map(|(d, _)| d)
}

/// Loads either a file path on disk (any supported ChiralCraft format) or, if `input` is not
/// a file path, parses it directly as a SMILES string and lays out clean 2D coordinates.
pub fn load_document_or_smiles(input: &str) -> Result<InteractiveDocument, String> {
    let p = std::path::Path::new(input);
    if p.exists() {
        return load_document_any(input);
    }
    let low = input.to_ascii_lowercase();
    let has_path_prefix = input.starts_with('/')
        || input.starts_with("./")
        || input.starts_with("../")
        || input.starts_with("~/")
        // Windows drive path needs `X:\` or `X:/`; bare `c:c` is an aromatic-bond SMILES.
        || (input.len() >= 3
            && input.as_bytes()[0].is_ascii_alphabetic()
            && input.as_bytes()[1] == b':'
            && matches!(input.as_bytes()[2], b'\\' | b'/'));
    let has_known_ext = [
        ".cdxml", ".cdx", ".cds", ".mol", ".sdf", ".sd", ".rxn", ".ct", ".cml", ".tgf",
        ".skc", ".xyz", ".cif", ".pdb", ".svg", ".png", ".pdf", ".out", ".log", ".inp",
        ".gjf", ".molden", ".smi", ".smiles", ".poscar", ".vasp",
    ]
    .iter()
    .any(|ext| low.ends_with(ext));
    if has_path_prefix || has_known_ext {
        return load_document_any(input);
    }
    let mut mol = smiles_to_molecule(input)?;
    clean_up_structure_preserving_stereo(&mut mol, &[], 14.40);
    let mut doc = InteractiveDocument::new_saved_seed(input, DocumentSettings::acs_document_1996());
    doc.scene.molecules.push(mol);
    mark_loaded(&mut doc);
    Ok(doc)
}

/// The loaded structures are the saved state, so `File > Revert` returns to them, not to a blank page.
fn mark_loaded(doc: &mut InteractiveDocument) {
    doc.save();
    doc.last_repeat_label = None;
}

pub fn save_document_any_with_opts(
    doc: &InteractiveDocument,
    out_path: &str,
    opts: ExportOptions,
    dark_ink: bool,
) -> Result<(), String> {
    save_document_any_styled(doc, out_path, opts, dark_ink, 0.45, 3.6)
}

pub fn save_document_any_styled(
    doc: &InteractiveDocument,
    out_path: &str,
    opts: ExportOptions,
    dark_ink: bool,
    rear_opacity: f32,
    crossing_clearance_pt: f64,
) -> Result<(), String> {
    let low = out_path.to_ascii_lowercase();
    if low.ends_with(".svg") {
        let transparent = matches!(opts.copy_bg, CopyBackground::Transparent);
        return atomic_write_text(
            out_path,
            &doc.to_svg_styled_padded(
                transparent,
                dark_ink,
                rear_opacity,
                crossing_clearance_pt,
                opts.svg_padding_pt,
            ),
        );
    }
    if low.ends_with(".pdf") {
        return atomic_write_bytes(out_path, &doc.to_editable_pdf(dark_ink, opts.svg_padding_pt));
    }
    if low.ends_with(".png") {
        return atomic_write_bytes(out_path, &doc.to_editable_png(opts.png_dpi)?);
    }
    if low.ends_with(".cdx") || low.ends_with(".cds") {
        return atomic_write_bytes(out_path, &doc.to_cdxml().to_cdx().to_bytes());
    }
    if low.ends_with(".cdxml") {
        return atomic_write_text(out_path, &doc.to_cdxml().to_xml_string());
    }
    if low.ends_with(".sdf") || low.ends_with(".sd") {
        let recs: Vec<SdfRecord> = doc
            .scene
            .molecules
            .iter()
            .enumerate()
            .map(|(i, m)| SdfRecord {
                title: format!("{}_{}", doc.name, i + 1),
                molecule: m.clone(),
                properties: BTreeMap::new(),
            })
            .collect();
        return atomic_write_text(out_path, &molecules_to_sdf(&recs));
    }
    if low.ends_with(".smi") || low.ends_with(".smiles") {
        let lines: Vec<String> = doc
            .scene
            .molecules
            .iter()
            .enumerate()
            .map(|(i, m)| format!("{}\t{}_{}", molecule_to_smiles(m), doc.name, i + 1))
            .collect();
        if lines.is_empty() {
            return Err("No molecule on canvas".to_string());
        }
        return atomic_write_text(out_path, &format!("{}\n", lines.join("\n")));
    }
    if low.ends_with(".rxn") {
        let split_x = doc
            .scene
            .arrows
            .first()
            .map(|a| 0.5 * (a.tail.0 + a.head.0))
            .unwrap_or_else(|| {
                let mut min_cx = f64::INFINITY;
                let mut max_cx = f64::NEG_INFINITY;
                for m in &doc.scene.molecules {
                    if !m.atoms.is_empty() {
                        let cx = m.atoms.iter().map(|a| a.x).sum::<f64>() / (m.atoms.len() as f64);
                        min_cx = min_cx.min(cx);
                        max_cx = max_cx.max(cx);
                    }
                }
                if min_cx.is_finite() && max_cx.is_finite() {
                    0.5 * (min_cx + max_cx)
                } else {
                    240.0
                }
            });
        let mut reactants = Vec::new();
        let mut products = Vec::new();
        for m in &doc.scene.molecules {
            let cx = if m.atoms.is_empty() {
                0.0
            } else {
                m.atoms.iter().map(|a| a.x).sum::<f64>() / (m.atoms.len() as f64)
            };
            if cx <= split_x {
                reactants.push(m.clone());
            } else {
                products.push(m.clone());
            }
        }
        let rxn = MdlRxnFile {
            title: doc.name.clone(),
            reactants,
            products,
        };
        return atomic_write_text(out_path, &reaction_to_rxn_v2000(&rxn));
    }
    let mol = doc
        .scene
        .molecules
        .first()
        .ok_or_else(|| "No molecule on canvas".to_string())?;
    if low.ends_with(".mol") {
        atomic_write_text(out_path, &molecule_to_molfile_v3000(mol, &doc.name))
    } else if low.ends_with(".xyz") {
        let mut out = format!("{}\n{}\n", mol.atoms.len(), doc.name.replace(['\r', '\n'], " "));
        let pt_per_ang = (doc.settings.bond_length_pt / 1.54).max(1e-6);
        for a in &mol.atoms {
            let sym = chiralcraft_chem::get_element(a.z).map(|e| e.symbol).unwrap_or("C");
            out.push_str(&format!(
                "{sym:<2} {:12.6} {:12.6} {:12.6}\n",
                a.x / pt_per_ang,
                -a.y / pt_per_ang,
                a.z_coord / pt_per_ang
            ));
        }
        atomic_write_text(out_path, &out)
    } else if low.ends_with(".ct") {
        atomic_write_text(out_path, &molecule_to_ct(mol, &doc.name))
    } else if low.ends_with(".tgf") {
        let merged = merge_molecules_for_export(&doc.scene.molecules);
        atomic_write_text(out_path, &molecule_to_tgf(&merged))
    } else if low.ends_with(".cml") {
        atomic_write_text(out_path, &molecules_to_cml(&doc.scene.molecules))
    } else if low.ends_with(".eps") {
        let merged = merge_molecules_for_export(&doc.scene.molecules);
        atomic_write_text(out_path, &molecule_to_eps(&merged))
    } else if low.ends_with(".emf") {
        let merged = merge_molecules_for_export(&doc.scene.molecules);
        atomic_write_bytes(out_path, &molecule_to_emf(&merged))
    } else if low.ends_with(".skc") {
        atomic_write_bytes(out_path, &molecules_to_skc(&doc.scene.molecules))
    } else if low.ends_with(".sln") {
        atomic_write_text(out_path, &molecule_to_sln(mol))
    } else if low.ends_with(".inchi") {
        let inchi = molecule_to_inchi(mol);
        let key = inchi_to_inchikey(&inchi);
        atomic_write_text(out_path, &format!("{inchi}\n{key}\n"))
    } else {
        Err(format!("Unsupported output format for '{out_path}'"))
    }
}

fn merge_molecules_for_export(mols: &[ChemMolecule]) -> ChemMolecule {
    if mols.len() == 1 {
        return mols[0].clone();
    }
    let mut merged = ChemMolecule::default();
    let mut next_id = 1u32;
    for m in mols {
        let base = merged.atoms.len();
        for a in &m.atoms {
            let mut na = a.clone();
            na.id = next_id;
            next_id += 1;
            merged.atoms.push(na);
        }
        for b in &m.bonds {
            if b.begin_atom < m.atoms.len() && b.end_atom < m.atoms.len() {
                let mut nb = b.clone();
                nb.id = next_id;
                next_id += 1;
                nb.begin_atom += base;
                nb.end_atom += base;
                merged.bonds.push(nb);
            }
        }
    }
    merged
}

pub fn save_document_any(doc: &InteractiveDocument, out_path: &str) -> Result<(), String> {
    save_document_any_with_opts(doc, out_path, ExportOptions::default(), false)
}

#[cfg(test)]
mod audit_b_io_tests {
    use super::*;

    #[test]
    fn test_aromatic_bond_smiles_is_not_mistaken_for_windows_drive_path() {
        let doc = load_document_or_smiles("c:c").expect("c:c must parse as SMILES, not a path");
        assert_eq!(doc.scene.molecules.first().map(|m| m.atoms.len()), Some(2));
    }

    #[test]
    fn test_atomic_write_bytes_overwrites_and_leaves_no_temp() {
        let dir = std::env::temp_dir().join(format!("cc_audit_b_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let p = dir.join("out.txt");
        let ps = p.to_string_lossy().to_string();
        atomic_write_text(&ps, "first").unwrap();
        atomic_write_text(&ps, "second").unwrap();
        assert_eq!(fs::read_to_string(&p).unwrap(), "second");
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_multi_record_import_has_unique_ids_and_reverts_to_loaded_structures() {
        let dir = std::env::temp_dir().join(format!("cc_ids_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let p = dir.join("m.smi");
        fs::write(&p, "c1ccccc1\nCCO\nc1ccncc1\n").unwrap();
        let mut doc = load_document_any(&p.to_string_lossy()).unwrap();
        let _ = fs::remove_dir_all(&dir);
        let mut ids: Vec<u32> = doc.scene.molecules.iter()
            .flat_map(|m| m.atoms.iter().map(|a| a.id).chain(m.bonds.iter().map(|b| b.id)))
            .collect();
        let n = ids.len();
        ids.sort();
        ids.dedup();
        assert_eq!(ids.len(), n, "atom/bond ids must be unique across imported records");
        doc.apply_scene_tx("Bond", |s, next_id| {
            assert!(*next_id as usize > n, "new ids must not reuse imported ones");
            s.molecules.remove(0);
        });
        assert!(doc.revert());
        assert_eq!(doc.scene.molecules.len(), 3, "Revert must restore the opened file, not a blank page");
    }

    #[test]
    fn test_rxn_roundtrip_preserves_arrow_and_reactant_product_split() {
        let dir = std::env::temp_dir().join(format!("cc_rxn_rt_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let rxn_path = dir.join("test.rxn");
        let rxn_path2 = dir.join("test2.rxn");

        let mut r1 = smiles_to_molecule("CCO").unwrap();
        clean_up_structure_preserving_stereo(&mut r1, &[], 14.4);
        let mut r2 = smiles_to_molecule("CC(=O)O").unwrap();
        clean_up_structure_preserving_stereo(&mut r2, &[], 14.4);
        let mut p1 = smiles_to_molecule("CC(=O)OCC").unwrap();
        clean_up_structure_preserving_stereo(&mut p1, &[], 14.4);

        let rxn = MdlRxnFile {
            title: "esterification".to_string(),
            reactants: vec![r1, r2],
            products: vec![p1],
        };
        fs::write(&rxn_path, reaction_to_rxn_v2000(&rxn)).unwrap();

        let doc = load_document_any(&rxn_path.to_string_lossy()).unwrap();
        assert_eq!(doc.scene.molecules.len(), 3);
        assert_eq!(doc.scene.arrows.len(), 1, "loaded .rxn must include a reaction arrow");
        let arrow_mid = 0.5 * (doc.scene.arrows[0].tail.0 + doc.scene.arrows[0].head.0);
        let cxs: Vec<f64> = doc
            .scene
            .molecules
            .iter()
            .map(|m| m.atoms.iter().map(|a| a.x).sum::<f64>() / (m.atoms.len() as f64))
            .collect();
        assert!(cxs[0] < arrow_mid && cxs[1] < arrow_mid, "reactants must lie left of arrow");
        assert!(cxs[2] > arrow_mid, "product must lie right of arrow");

        save_document_any(&doc, &rxn_path2.to_string_lossy()).unwrap();
        let parsed = rxn_to_reaction(&fs::read_to_string(&rxn_path2).unwrap()).unwrap();
        assert_eq!(parsed.reactants.len(), 2);
        assert_eq!(parsed.products.len(), 1);
        let _ = fs::remove_dir_all(&dir);
    }
}
