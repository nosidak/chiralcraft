//! Zero-Dependency Stdio MCP (Model Context Protocol) Server for ChiralCraft (`chiralcraft --mcp`)
//!
//! Exposes ChiralCraft's pure-Rust chemistry engine, NMR predictor, IUPAC Structure↔Name,
//! Editable SVG generator, PubChem/ChEMBL search, and file analyzer/converter over JSON-RPC 2.0 stdio
//! so AI coding and research agents can create, analyze, and render publication-ready chemistry directly.

use std::fs;
use std::io::{self, BufRead, Write};

use chiralcraft_chem::{
    compute_analysis_report, estimate_chemical_properties, find_smarts_matches, get_element,
    has_smarts, molecule_to_name, parse_smarts_query, predict_13c_nmr, predict_1h_nmr,
    NameDictionary,
};
use chiralcraft_doc::{
    clean_up_structure_preserving_stereo, compute_green_chem_metrics, load_screening_library,
    DocumentSettings, InteractiveDocument, StoichiometryRow,
};
use chiralcraft_formats::{
    inchi_to_inchikey, molecule_to_inchi, molecule_to_molfile_v3000, molecule_to_smiles,
    smiles_to_molecule,
};

use crate::chem_db::{query_chembl_public, query_pubchem_public, DbSearchMode, JsonValue};
use crate::{load_document_any, save_document_any};

pub(crate) fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 8);
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

fn format_id(id: Option<&JsonValue>) -> String {
    match id {
        Some(JsonValue::Number(n)) if n.is_finite() => {
            if n.fract().abs() < 1e-9 && n.abs() < 9.0e15 {
                format!("{}", *n as i64)
            } else {
                format!("{n}")
            }
        }
        Some(JsonValue::String(s)) => format!("\"{}\"", json_escape(s)),
        _ => "null".to_string(),
    }
}

fn rpc_ok(id: Option<&JsonValue>, result_json: &str) -> String {
    format!(
        "{{\"jsonrpc\":\"2.0\",\"id\":{},\"result\":{result_json}}}",
        format_id(id)
    )
}

fn rpc_err(id: Option<&JsonValue>, code: i32, msg: &str) -> String {
    format!(
        "{{\"jsonrpc\":\"2.0\",\"id\":{},\"error\":{{\"code\":{code},\"message\":\"{}\"}}}}",
        format_id(id),
        json_escape(msg)
    )
}

fn tool_text_result(text: &str, is_error: bool) -> String {
    format!(
        "{{\"content\":[{{\"type\":\"text\",\"text\":\"{}\"}}],\"isError\":{}}}",
        json_escape(text),
        if is_error { "true" } else { "false" }
    )
}

fn resolve_stylesheet(name: Option<&str>) -> DocumentSettings {
    let key = name.unwrap_or("ACS").trim().to_ascii_lowercase();
    for (sname, st) in DocumentSettings::builtin_journal_stylesheets() {
        if sname.to_ascii_lowercase().contains(&key) {
            return st;
        }
    }
    DocumentSettings::acs_document_1996()
}

fn tools_list_json() -> &'static str {
    concat!(
        r#"{"tools":["#,
        r#"{"name":"analyze_smiles","description":"Analyze a SMILES string: formula, exact mass, MW, elemental analysis, LogP, tPSA, pKa, LogS, IUPAC name, and chemical warnings.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"predict_nmr","description":"Predict 1H-NMR (400 MHz) or 13C-NMR (100 MHz) chemical shifts and multiplicities from SMILES.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"},"nucleus":{"type":"string","enum":["1H","13C"]}},"required":["smiles"]}},"#,
        r#"{"name":"name_to_structure","description":"Convert an IUPAC or common chemical name into SMILES, MOL V3000, and an editable ChiralCraft SVG.","inputSchema":{"type":"object","properties":{"name":{"type":"string"},"stylesheet":{"type":"string"}},"required":["name"]}},"#,
        r#"{"name":"render_editable_svg","description":"Render a SMILES structure to a self-contained editable ChiralCraft SVG (compatible with WordCraft/DeckCraft) and optionally write it to output_path.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"},"stylesheet":{"type":"string"},"transparent":{"type":"boolean"},"dark_ink":{"type":"boolean"},"caption":{"type":"string"},"output_path":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"search_chem_db","description":"Search PubChem and/or ChEMBL by compound name, CAS, CID, ChEMBL ID, formula, or SMILES.","inputSchema":{"type":"object","properties":{"query":{"type":"string"},"source":{"type":"string","enum":["both","pubchem","chembl"]},"mode":{"type":"string","enum":["name_or_id","smiles","similarity","substructure"]}},"required":["query"]}},"#,
        r#"{"name":"inspect_file","description":"Inspect a chemical or editable media file (.cdxml, .cdx, .mol, .sdf, .xyz, .cif, .pdb, POSCAR, .svg, .png, .pdf) and report molecules, formula, MW, and name.","inputSchema":{"type":"object","properties":{"path":{"type":"string"}},"required":["path"]}},"#,
        r#"{"name":"convert_file","description":"Convert between supported chemical/vector formats (.cdxml, .cdx, .mol, .sdf, .rxn, .xyz, .cif, .pdb, POSCAR, .svg, .png, .pdf, .eps).","inputSchema":{"type":"object","properties":{"input_path":{"type":"string"},"output_path":{"type":"string"}},"required":["input_path","output_path"]}},"#,
        r#"{"name":"diff_files","description":"Perform a chemistry-aware diff between two chemical or editable media files (.cdxml, .svg, .png, .pdf, .mol, .sdf).","inputSchema":{"type":"object","properties":{"left_path":{"type":"string"},"right_path":{"type":"string"}},"required":["left_path","right_path"]}},"#,
        r#"{"name":"medchem_scorecard","description":"Compute Lipinski, Veber, Ghose, CNS MPO, QED, Fsp3, SA score, and PAINS/Brenk alerts for a SMILES string.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"simulate_hrms","description":"Simulate HRMS isotopic envelope peaks and ESI+/ESI- adduct m/z table for a SMILES string.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"},"adduct":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"retrosynthesis_suggest","description":"Suggest strategic retrosynthetic disconnections, synthons, and forward reagents for a target SMILES.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"predict_spectroscopy","description":"Predict FT-IR bands (cm^-1), UV-Vis lambda_max & color, and 2D NMR (COSY/HSQC/HMBC) cross-peaks from SMILES.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"analyze_organometallic","description":"Analyze transition-metal complexes using the 18-electron rule & Green CBC (oxidation state, d^n, total valence e-, geometry).","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"export_latex","description":"Export a SMILES structure to compilable LaTeX \\chemfig{...} and TikZ vector code.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"generate_si_procedure","description":"Generate a publication-ready ACS/JOC Supporting Information experimental procedure + 1H/13C NMR, IR, and HRMS characterization block.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"},"name":{"type":"string"},"solvent":{"type":"string"},"yield_pct":{"type":"number"}},"required":["smiles"]}},"#,
        r#"{"name":"export_quantum_input","description":"Generate a ready-to-run ORCA (.inp), Gaussian (.gjf), or GFN2-xTB input deck (with explicit 3D hydrogens + UFF pre-opt) from SMILES.","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"},"program":{"type":"string","enum":["orca","gaussian","xtb"]},"method":{"type":"string"},"basis":{"type":"string"},"solvent":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"parse_quantum_output","description":"Parse an ORCA .out, Gaussian .log, xTB g98.out/vibspectrum, or Molden file for SCF energy, HOMO/LUMO gap, dipole moment, imaginary modes, and harmonic IR frequencies + km/mol intensities.","inputSchema":{"type":"object","properties":{"path":{"type":"string"}},"required":["path"]}},"#,
        r#"{"name":"parse_jcamp_ir","description":"Parse an experimental FT-IR JCAMP-DX (.jdx/.dx, including ASDF/SQZ/DIF/DUP compression) or CSV/DPT file, pick prominent peaks, and optionally compute HQI/Pearson match against a SMILES.","inputSchema":{"type":"object","properties":{"path":{"type":"string"},"compare_smiles":{"type":"string"}},"required":["path"]}},"#,
        r#"{"name":"run_xtb_ir","description":"Run a local GFN2-xTB or GFN-FF harmonic IR calculation (--ohess) on a SMILES structure if xtb is installed on PATH, returning scaled frequencies and intensities (km/mol).","inputSchema":{"type":"object","properties":{"smiles":{"type":"string"},"method":{"type":"string","enum":["gfn2","gfnff"]},"solvent":{"type":"string"}},"required":["smiles"]}},"#,
        r#"{"name":"substructure_search","description":"Offline pure-Rust SMILES/SMARTS-lite substructure search (supports [OH], [NH2], [F,Cl,Br,I], [R], [!R], [r5]/[r6], [D3]/[X4], ~, and open aromatic fragments like cc(O)) against a target SMILES and/or an .sdf/.smi/.csv library file.","inputSchema":{"type":"object","properties":{"query":{"type":"string"},"smiles":{"type":"string"},"library_path":{"type":"string"},"lipinski_only":{"type":"boolean"},"no_pains_only":{"type":"boolean"}},"required":["query"]}},"#,
        r#"{"name":"green_chemistry_metrics","description":"Compute Trost Atom Economy (%AE), Reaction Mass Efficiency (%RME), Sheldon E-Factor, and Process Mass Intensity (PMI) from reactant SMILES, product SMILES, optional equivalents, scale (mmol), and isolated yield (%).","inputSchema":{"type":"object","properties":{"reactant_smiles":{"type":"array","items":{"type":"string"}},"product_smiles":{"type":"string"},"equivalents":{"type":"array","items":{"type":"number"}},"scale_mmol":{"type":"number"},"yield_pct":{"type":"number"}},"required":["reactant_smiles","product_smiles"]}}"#,
        r#"]}"#
    )
}

/// Processes one JSON-RPC 2.0 MCP request line and returns `Some(response_line)` (or `None` for notifications).
pub fn handle_mcp_request(line: &str) -> Option<String> {
    let trimmed = line.trim();
    if trimmed.is_empty() {
        return None;
    }
    let root = match JsonValue::parse(trimmed) {
        Ok(v) => v,
        Err(e) => return Some(rpc_err(None, -32700, &format!("Parse error: {e}"))),
    };
    if !matches!(root, JsonValue::Object(_)) {
        return Some(rpc_err(None, -32600, "Invalid Request: expected JSON object"));
    }
    let id = root.get("id");
    let valid_id = matches!(
        id,
        None | Some(JsonValue::String(_)) | Some(JsonValue::Number(_)) | Some(JsonValue::Null)
    );
    if !valid_id {
        return Some(rpc_err(
            None,
            -32600,
            "Invalid Request: id must be string, number, or null",
        ));
    }
    if root.get("jsonrpc") != Some(&JsonValue::String("2.0".into())) {
        return Some(rpc_err(
            id,
            -32600,
            "Invalid Request: jsonrpc must be \"2.0\"",
        ));
    }
    let Some(method) = root.get("method").and_then(|m| m.as_str()).filter(|m| !m.is_empty()) else {
        return Some(rpc_err(id, -32600, "Invalid Request: missing or invalid method"));
    };
    // JSON-RPC 2.0: notifications have no `id` and MUST NOT receive a response.
    if id.is_none() {
        return None;
    }

    match method {
        "initialize" => Some(rpc_ok(
            id,
            concat!(
                r#"{"protocolVersion":"2025-06-18","capabilities":{"tools":{}},"serverInfo":{"name":"chiralcraft","version":""#,
                env!("CARGO_PKG_VERSION"),
                r#""}}"#
            ),
        )),
        "ping" => Some(rpc_ok(id, "{}")),
        "tools/list" => Some(rpc_ok(id, tools_list_json())),
        "tools/call" => {
            let Some(params) = root.get("params") else {
                return Some(rpc_err(id, -32602, "Invalid params: missing params object"));
            };
            if !matches!(params, JsonValue::Object(_)) {
                return Some(rpc_err(id, -32602, "Invalid params: expected object"));
            }
            let Some(tname) = params.get("name").and_then(|n| n.as_str()).filter(|s| !s.is_empty()) else {
                return Some(rpc_err(id, -32602, "Invalid params: missing tool name"));
            };
            let args = params.get("arguments");
            if let Some(a) = args {
                if !matches!(a, JsonValue::Object(_)) {
                    return Some(rpc_err(id, -32602, "Invalid params: arguments must be an object"));
                }
            }
            match dispatch_tool(tname, args) {
                Ok(res) => Some(rpc_ok(id, &res)),
                Err(msg) => Some(rpc_err(id, -32602, &msg)),
            }
        }
        other => Some(rpc_err(id, -32601, &format!("Method not found: {other}"))),
    }
}

fn dispatch_tool<'a>(name: &str, args: Option<&'a JsonValue>) -> Result<String, String> {
    let req_str = |k: &str| -> Result<&'a str, String> {
        match args.and_then(|a| a.get(k)) {
            Some(JsonValue::String(s)) => Ok(s.as_str()),
            Some(_) => Err(format!("Invalid argument '{k}': expected string")),
            None => Err(format!("Missing required argument: {k}")),
        }
    };
    let opt_str = |k: &str| -> Result<Option<&'a str>, String> {
        match args.and_then(|a| a.get(k)) {
            None | Some(JsonValue::Null) => Ok(None),
            Some(JsonValue::String(s)) => Ok(Some(s.as_str())),
            Some(_) => Err(format!("Invalid argument '{k}': expected string")),
        }
    };
    let opt_bool = |k: &str, default: bool| -> Result<bool, String> {
        match args.and_then(|a| a.get(k)) {
            None | Some(JsonValue::Null) => Ok(default),
            Some(JsonValue::Bool(b)) => Ok(*b),
            Some(_) => Err(format!("Invalid argument '{k}': expected boolean")),
        }
    };
    macro_rules! tool_try {
        ($expr:expr) => {
            match $expr {
                Ok(v) => v,
                Err(msg) => return Ok(tool_text_result(&msg, true)),
            }
        };
    }
    let dict = NameDictionary::with_builtins();

    Ok(match name {
        "analyze_smiles" => {
            let smi = tool_try!(req_str("smiles"));
            match smiles_to_molecule(smi) {
                Ok(mut mol) => {
                    clean_up_structure_preserving_stereo(&mut mol, &[], 14.40);
                    let rep = compute_analysis_report(&mol);
                    let props = estimate_chemical_properties(&mol);
                    let iupac = molecule_to_name(&mol, smi, &dict);
                    let ik = inchi_to_inchikey(&molecule_to_inchi(&mol));
                    let mut doc = InteractiveDocument::new_saved_seed("mcp", DocumentSettings::acs_document_1996());
                    doc.scene.molecules.push(mol);
                    let warns = doc.check_structure_with_preferences();
                    let pka_str = props
                        .pka
                        .map(|v| format!("{v:.2}"))
                        .unwrap_or_else(|| "N/A".to_string());
                    let summary = format!(
                        "Name: {iupac}\nFormula: {}\nExact Mass: {:.4}\nMol. Wt.: {:.2}\nElem. Anal.: {}\nInChIKey (offline): {ik}\nLogP: {:.2} | tPSA: {:.2} | LogS: {:.3} | pKa: {pka_str}\nWarnings: {}",
                        rep.formula, rep.exact_mass, rep.mol_weight, rep.elem_analysis,
                        props.log_p, props.tpsa, props.log_s, warns.len()
                    );
                    tool_text_result(&summary, false)
                }
                Err(e) => tool_text_result(&format!("SMILES error: {e}"), true),
            }
        }
        "predict_nmr" => {
            let smi = tool_try!(req_str("smiles"));
            let is_13c = match tool_try!(opt_str("nucleus")) {
                None => false,
                Some(n) if n.eq_ignore_ascii_case("1h") => false,
                Some(n) if n.eq_ignore_ascii_case("13c") => true,
                Some(other) => {
                    return Ok(tool_text_result(
                        &format!("Invalid nucleus '{other}': expected '1H' or '13C'"),
                        true,
                    ));
                }
            };
            match smiles_to_molecule(smi) {
                Ok(mut mol) => {
                    clean_up_structure_preserving_stereo(&mut mol, &[], 14.40);
                    let pred = if is_13c { predict_13c_nmr(&mol) } else { predict_1h_nmr(&mol) };
                    tool_text_result(&pred.report_text, false)
                }
                Err(e) => tool_text_result(&format!("SMILES error: {e}"), true),
            }
        }
        "name_to_structure" => {
            let nm = tool_try!(req_str("name"));
            let st = resolve_stylesheet(tool_try!(opt_str("stylesheet")));
            match dict.name_to_smiles(nm).and_then(|s| Ok((s.clone(), smiles_to_molecule(&s)?))) {
                Ok((smi, mut mol)) => {
                    clean_up_structure_preserving_stereo(&mut mol, &[], st.bond_length_pt);
                    let molfile = molecule_to_molfile_v3000(&mol, nm);
                    let mut doc = InteractiveDocument::new_saved_seed(nm, st);
                    doc.scene.molecules.push(mol);
                    let svg = doc.to_svg_transparent();
                    let text = format!("SMILES: {smi}\n\n--- MOL V3000 ---\n{molfile}\n--- EDITABLE SVG ---\n{svg}");
                    tool_text_result(&text, false)
                }
                Err(e) => tool_text_result(&format!("Name resolution failed: {e}"), true),
            }
        }
        "render_editable_svg" => {
            let smi = tool_try!(req_str("smiles"));
            let st = resolve_stylesheet(tool_try!(opt_str("stylesheet")));
            let transparent = tool_try!(opt_bool("transparent", true));
            let dark_ink = tool_try!(opt_bool("dark_ink", false));
            let caption_opt = tool_try!(opt_str("caption"));
            let out_path_opt = tool_try!(opt_str("output_path"));
            match smiles_to_molecule(smi) {
                Ok(mut mol) => {
                    clean_up_structure_preserving_stereo(&mut mol, &[], st.bond_length_pt);
                    let (cap_x, cap_y) = if mol.atoms.is_empty() {
                        (0.0, 42.0)
                    } else {
                        let min_x = mol.atoms.iter().map(|a| a.x).fold(f64::INFINITY, f64::min);
                        let max_x = mol.atoms.iter().map(|a| a.x).fold(f64::NEG_INFINITY, f64::max);
                        let max_y = mol.atoms.iter().map(|a| a.y).fold(f64::NEG_INFINITY, f64::max);
                        (0.5 * (min_x + max_x), max_y + 18.0)
                    };
                    let mut doc = InteractiveDocument::new_saved_seed("render.svg", st);
                    doc.scene.molecules.push(mol);
                    if let Some(cap_txt) = caption_opt {
                        let cap_id = chiralcraft_doc::max_scene_object_id(&doc.scene).saturating_add(1);
                        doc.scene.captions.push(chiralcraft_doc::CaptionNode {
                            id: cap_id,
                            text: cap_txt.to_string(),
                            x: cap_x,
                            y: cap_y,
                            element: None,
                            generic_nickname: None,
                            warning: None,
                            justification: chiralcraft_doc::LabelJustification::Center,
                        });
                    }
                    let svg = doc.to_svg_styled(transparent, dark_ink, 1.0, 3.6);
                    if let Some(out_p) = out_path_opt {
                        if let Err(e) = crate::io_bridge::atomic_write_text(out_p, &svg) {
                            return Ok(tool_text_result(&format!("Write error for {out_p}: {e}"), true));
                        }
                        return Ok(tool_text_result(&format!("Wrote editable ChiralCraft SVG ({} bytes) to {out_p}", svg.len()), false));
                    }
                    tool_text_result(&svg, false)
                }
                Err(e) => tool_text_result(&format!("SMILES error: {e}"), true),
            }
        }
        "search_chem_db" => {
            let q = tool_try!(req_str("query"));
            let src = tool_try!(opt_str("source")).unwrap_or("both").to_ascii_lowercase();
            if !matches!(src.as_str(), "both" | "pubchem" | "chembl") {
                return Ok(tool_text_result(
                    &format!("Invalid source '{src}': expected 'both', 'pubchem', or 'chembl'"),
                    true,
                ));
            }
            let mode_opt = tool_try!(opt_str("mode"));
            let (db_mode, allow_smiles_fallback) = match mode_opt.map(|m| m.to_ascii_lowercase()).as_deref() {
                None | Some("name_or_id") => (DbSearchMode::NameOrId, true),
                Some("smiles") => (DbSearchMode::ExactSmiles, false),
                Some("similarity") => (DbSearchMode::Similarity2D, false),
                Some("substructure") => (DbSearchMode::Substructure, false),
                Some(other) => {
                    return Ok(tool_text_result(
                        &format!(
                            "Invalid mode '{other}': expected 'name_or_id', 'smiles', 'similarity', or 'substructure'"
                        ),
                        true,
                    ));
                }
            };
            let run_db = |mode: DbSearchMode| -> (Vec<String>, Vec<String>) {
                let mut lines = Vec::new();
                let mut errs = Vec::new();
                if src == "both" || src == "pubchem" {
                    match query_pubchem_public(q, mode, 85) {
                        Ok(hits) => {
                            for h in hits.into_iter().take(5) {
                                lines.push(format!("[PubChem] {} | {} | {} | MW {} | SMILES: {}", h.id, h.name, h.formula, h.molecular_weight, h.smiles));
                            }
                        }
                        Err(e) => errs.push(format!("PubChem: {e}")),
                    }
                }
                if src == "both" || src == "chembl" {
                    match query_chembl_public(q, mode, 85) {
                        Ok(hits) => {
                            for h in hits.into_iter().take(5) {
                                let ph = h.max_phase.as_deref().unwrap_or("—");
                                lines.push(format!("[ChEMBL] {} | {} | {} | MW {} | Phase: {} | SMILES: {}", h.id, h.name, h.formula, h.molecular_weight, ph, h.smiles));
                            }
                        }
                        Err(e) => errs.push(format!("ChEMBL: {e}")),
                    }
                }
                (lines, errs)
            };
            let (mut lines, mut errs) = run_db(db_mode);
            if lines.is_empty() && allow_smiles_fallback && smiles_to_molecule(q).is_ok() {
                let (fb_lines, fb_errs) = run_db(DbSearchMode::ExactSmiles);
                if !fb_lines.is_empty() {
                    lines = fb_lines;
                    errs.clear();
                } else if errs.is_empty() {
                    errs = fb_errs;
                }
            }
            if lines.is_empty() {
                if !errs.is_empty() {
                    tool_text_result(&format!("Database search failed: {}", errs.join("; ")), true)
                } else {
                    tool_text_result("No matching compounds found.", false)
                }
            } else {
                tool_text_result(&lines.join("\n"), false)
            }
        }
        "inspect_file" => {
            let path = tool_try!(req_str("path"));
            match load_document_any(path) {
                Ok(doc) => {
                    let mut lines = vec![format!(
                        "File: {path} | Molecules: {} | Captions: {} | Arrows: {} | Stylesheet: {}",
                        doc.scene.molecules.len(),
                        doc.scene.captions.len(),
                        doc.scene.arrows.len(),
                        doc.settings.stylesheet_name
                    )];
                    for (i, m) in doc.scene.molecules.iter().enumerate() {
                        let smi = molecule_to_smiles(m);
                        let rep = compute_analysis_report(m);
                        let nm = molecule_to_name(m, &smi, &dict);
                        lines.push(format!("  #{}: {} | {} | MW {:.2} | SMILES: {}", i + 1, nm, rep.formula, rep.mol_weight, smi));
                    }
                    tool_text_result(&lines.join("\n"), false)
                }
                Err(e) => tool_text_result(&format!("Inspect failed: {e}"), true),
            }
        }
        "convert_file" => {
            let inp = tool_try!(req_str("input_path"));
            let outp = tool_try!(req_str("output_path"));
            match load_document_any(inp).and_then(|d| save_document_any(&d, outp)) {
                Ok(()) => tool_text_result(&format!("Converted {inp} -> {outp}"), false),
                Err(e) => tool_text_result(&format!("Convert failed: {e}"), true),
            }
        }
        "diff_files" => {
            let lp = tool_try!(req_str("left_path"));
            let rp = tool_try!(req_str("right_path"));
            match (load_document_any(lp), load_document_any(rp)) {
                (Ok(ld), Ok(rd)) => {
                    let diff = chiralcraft_doc::compare_documents(&ld, &rd);
                    tool_text_result(&diff.format_text_report(), false)
                }
                (Err(e), _) => tool_text_result(&format!("Failed to load {lp}: {e}"), true),
                (_, Err(e)) => tool_text_result(&format!("Failed to load {rp}: {e}"), true),
            }
        }
        "medchem_scorecard" => {
            let smi = tool_try!(req_str("smiles"));
            match smiles_to_molecule(smi) {
                Ok(mol) => {
                    let mc = chiralcraft_chem::compute_medchem_report(&mol);
                    let alerts_txt = if mc.alerts.is_empty() {
                        "None".to_string()
                    } else {
                        mc.alerts.iter().map(|a| format!("[{}] {}", a.category, a.name)).collect::<Vec<_>>().join("; ")
                    };
                    let txt = format!(
                        "MW: {:.2} | LogP: {:.2} | tPSA: {:.1} | HBD: {} | HBA: {} | RotB: {} | Fsp3: {:.2}\nLipinski: {} ({} viol) | Veber: {} | Ghose: {}\nCNS MPO: {:.2}/6.0 | QED: {:.2} | SA Score: {:.2}/10\nPAINS/Brenk Alerts ({}): {alerts_txt}",
                        mc.mw, mc.log_p, mc.tpsa, mc.hbd, mc.hba, mc.rotatable_bonds, mc.fsp3,
                        if mc.lipinski_pass { "PASS" } else { "FAIL" }, mc.lipinski_violations,
                        if mc.veber_pass { "PASS" } else { "FAIL" },
                        if mc.ghose_pass { "PASS" } else { "FAIL" },
                        mc.cns_mpo, mc.qed, mc.sa_score, mc.alerts.len()
                    );
                    tool_text_result(&txt, false)
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "simulate_hrms" => {
            let smi = tool_try!(req_str("smiles"));
            let adduct = tool_try!(opt_str("adduct")).unwrap_or("[M+H]+");
            match smiles_to_molecule(smi) {
                Ok(mol) => {
                    let sim = chiralcraft_chem::simulate_hrms(&mol, adduct);
                    let mut lines = vec![format!("Formula: {} | Neutral Exact Mass: {:.4} | Adduct: {}", sim.formula, sim.neutral_exact_mass, sim.selected_adduct)];
                    lines.push("Isotope Peaks (m/z : rel%):".to_string());
                    for pk in sim.peaks.iter().take(8) {
                        lines.push(format!("  {:.4} : {:.1}%", pk.mz, pk.rel_intensity));
                    }
                    lines.push("Adducts:".to_string());
                    for ad in sim.adducts.iter().take(8) {
                        lines.push(format!("  {} = {:.4}", ad.name, ad.mz));
                    }
                    tool_text_result(&lines.join("\n"), false)
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "retrosynthesis_suggest" => {
            let smi = tool_try!(req_str("smiles"));
            match smiles_to_molecule(smi) {
                Ok(mut mol) => {
                    clean_up_structure_preserving_stereo(&mut mol, &[], 14.40);
                    let hits = chiralcraft_doc::suggest_disconnections(&mol, 14.40);
                    if hits.is_empty() {
                        tool_text_result("No acyclic strategic disconnections suggested.", false)
                    } else {
                        let lines: Vec<String> = hits
                            .iter()
                            .enumerate()
                            .map(|(i, h)| format!("{}. {} (score {}) -> {} | Reagents: {}", i + 1, h.reaction_name, h.score, h.synthons_summary, h.reagents))
                            .collect();
                        tool_text_result(&lines.join("\n"), false)
                    }
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "predict_spectroscopy" => {
            let smi = tool_try!(req_str("smiles"));
            match smiles_to_molecule(smi) {
                Ok(mol) => {
                    let ir = chiralcraft_chem::predict_ir_spectrum(&mol);
                    let uv = chiralcraft_chem::predict_uv_vis(&mol);
                    let cosy = chiralcraft_chem::predict_2d_nmr(&mol, chiralcraft_chem::Nmr2dKind::Cosy);
                    let hsqc = chiralcraft_chem::predict_2d_nmr(&mol, chiralcraft_chem::Nmr2dKind::Hsqc);
                    let hmbc = chiralcraft_chem::predict_2d_nmr(&mol, chiralcraft_chem::Nmr2dKind::Hmbc);
                    let txt = format!(
                        "{}\nUV-Vis: λmax ≈ {:.0} nm (ε ≈ {:.0}), {} — {}\n2D NMR: {} COSY cross-peaks, {} HSQC cross-peaks, {} HMBC cross-peaks",
                        ir.report_text, uv.lambda_max_nm, uv.epsilon_est, uv.transition, uv.perceived_color_name,
                        cosy.peaks.len(), hsqc.peaks.len(), hmbc.peaks.len()
                    );
                    tool_text_result(&txt, false)
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "analyze_organometallic" => {
            let smi = tool_try!(req_str("smiles"));
            match smiles_to_molecule(smi) {
                Ok(mol) => {
                    let reps = chiralcraft_chem::analyze_organometallic_complexes(&mol);
                    if reps.is_empty() {
                        tool_text_result("No d-block transition metal centers found.", false)
                    } else {
                        let lines: Vec<String> = reps
                            .iter()
                            .map(|r| format!("{} (Group {}): {}e-, ox {:+}, d^{}, ML{}X{}, {} — {}", r.metal_symbol, r.group_number, r.total_valence_electrons, r.oxidation_state, r.d_electrons, r.l_ligands, r.x_ligands, r.predicted_geometry, r.rule_status))
                            .collect();
                        tool_text_result(&lines.join("\n"), false)
                    }
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "export_latex" => {
            let smi = tool_try!(req_str("smiles"));
            match smiles_to_molecule(smi) {
                Ok(mut mol) => {
                    clean_up_structure_preserving_stereo(&mut mol, &[], 14.40);
                    let cf = chiralcraft_doc::molecule_to_chemfig(&mol);
                    let mut doc = InteractiveDocument::new_saved_seed("tex", DocumentSettings::acs_document_1996());
                    doc.scene.molecules.push(mol);
                    let tikz = chiralcraft_doc::document_to_tikz(&doc);
                    tool_text_result(&format!("{cf}\n\n{tikz}"), false)
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "generate_si_procedure" => {
            let smi = tool_try!(req_str("smiles"));
            let cname = tool_try!(opt_str("name")).unwrap_or("Target Compound");
            let solv = tool_try!(opt_str("solvent")).unwrap_or("THF");
            let yld = match args.and_then(|a| a.get("yield_pct")) {
                None | Some(JsonValue::Null) => 90.0,
                Some(JsonValue::Number(n)) if n.is_finite() && *n > 0.0 && *n <= 100.0 => *n,
                _ => {
                    return Ok(tool_text_result(
                        "Invalid yield_pct: expected a finite number in (0, 100]",
                        true,
                    ));
                }
            };
            match smiles_to_molecule(smi) {
                Ok(mol) => {
                    let si = chiralcraft_doc::generate_si_experimental_block(&mol, cname, &[], solv, 5.0, "80 °C", "12 h", yld);
                    tool_text_result(&si, false)
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "export_quantum_input" => {
            let smi = tool_try!(req_str("smiles"));
            let mut spec = chiralcraft_formats::QuantumJobSpec::default();
            let prog_str = tool_try!(opt_str("program")).unwrap_or("orca").to_ascii_lowercase();
            spec.program = match prog_str.as_str() {
                "gaussian" | "gjf" => chiralcraft_formats::QuantumProgram::Gaussian,
                "xtb" => chiralcraft_formats::QuantumProgram::Xtb,
                "orca" => chiralcraft_formats::QuantumProgram::Orca,
                other => {
                    return Ok(tool_text_result(
                        &format!("Invalid program '{other}': expected 'orca', 'gaussian', or 'xtb'"),
                        true,
                    ));
                }
            };
            if let Some(m) = tool_try!(opt_str("method")) { spec.method = m.to_string(); }
            if let Some(b) = tool_try!(opt_str("basis")) { spec.basis = b.to_string(); }
            if let Some(s) = tool_try!(opt_str("solvent")) { spec.solvent = s.to_string(); }
            match smiles_to_molecule(smi) {
                Ok(mut mol) => {
                    clean_up_structure_preserving_stereo(&mut mol, &[], 14.40);
                    let lifted = chiralcraft_doc::lift_molecule_2d_to_3d(&mol);
                    let deck = chiralcraft_formats::export_quantum_input(&lifted, &spec);
                    tool_text_result(&deck, false)
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "parse_quantum_output" => {
            let path = tool_try!(req_str("path"));
            match fs::read_to_string(path)
                .map_err(|e| e.to_string())
                .and_then(|s| chiralcraft_formats::parse_quantum_output(&s))
            {
                Ok(rep) => {
                    let mut top_modes: Vec<&chiralcraft_formats::QuantumIrMode> = rep
                        .ir_modes
                        .iter()
                        .filter(|m| !m.is_imaginary)
                        .collect();
                    top_modes.sort_by(|a, b| {
                        b.intensity_km_mol
                            .partial_cmp(&a.intensity_km_mol)
                            .unwrap_or(std::cmp::Ordering::Equal)
                    });
                    let mode_lines: Vec<String> = top_modes
                        .iter()
                        .take(8)
                        .map(|m| format!("  Mode #{}: {:.1} cm^-1 (Int {:.1} km/mol)", m.mode_index, m.wavenumber_cm1, m.intensity_km_mol))
                        .collect();
                    let txt = format!(
                        "Program: {} | Converged: {}\nSCF Energy (Eh): {:?}\nHOMO (eV): {:?} | LUMO (eV): {:?} | Gap (eV): {:?}\nDipole (Debye): {:?}\nIR Modes: {} (Imaginary: {})\n{}",
                        rep.program,
                        rep.converged,
                        rep.energy_hartree,
                        rep.homo_ev,
                        rep.lumo_ev,
                        rep.homo_lumo_gap_ev,
                        rep.dipole_debye,
                        rep.ir_modes.len().max(rep.ir_frequencies_cm1.len()),
                        rep.imaginary_mode_count,
                        mode_lines.join("\n")
                    );
                    tool_text_result(&txt, false)
                }
                Err(e) => tool_text_result(&format!("Quantum parse error: {e}"), true),
            }
        }
        "parse_jcamp_ir" => {
            let path = tool_try!(req_str("path"));
            let compare_smi = tool_try!(opt_str("compare_smiles"));
            match fs::read_to_string(path)
                .map_err(|e| e.to_string())
                .and_then(|s| chiralcraft_formats::parse_experimental_ir_file(path, &s))
            {
                Ok(spec) => {
                    let abs = spec.ir_absorbance_curve();
                    let peaks = chiralcraft_chem::pick_ir_peaks(&abs, 0.12, 10);
                    let pk_str: Vec<String> = peaks.iter().map(|p| format!("{:.0} cm^-1", p.wavenumber_cm1)).collect();
                    let mut txt = format!(
                        "Title: {} | IR: {} | Points: {}\nTop Experimental Peaks: {}",
                        spec.title,
                        spec.is_infrared(),
                        spec.raw_points.len(),
                        pk_str.join(", ")
                    );
                    if let Some(smi) = compare_smi {
                        match smiles_to_molecule(smi) {
                            Ok(mol) => {
                                let ir = chiralcraft_chem::predict_ir_spectrum(&mol);
                                let params = chiralcraft_chem::IrRenderParams::default();
                                let calc_abs = ir.simulate_absorbance(&params, 400);
                                let cmp = chiralcraft_chem::compare_ir_spectra(&calc_abs, &abs, 400.0, 4000.0);
                                txt.push_str(&format!(
                                    "\nComparison vs '{}' (Rule IR): HQI = {:.1}% | Pearson r = {:.3}",
                                    smi, cmp.hqi_pct, cmp.pearson_r
                                ));
                            }
                            Err(e) => {
                                return Ok(tool_text_result(
                                    &format!("Invalid compare_smiles '{smi}': {e}"),
                                    true,
                                ));
                            }
                        }
                    }
                    tool_text_result(&txt, false)
                }
                Err(e) => tool_text_result(&format!("Experimental IR parse error: {e}"), true),
            }
        }
        "run_xtb_ir" => {
            let smi = tool_try!(req_str("smiles"));
            let method_str = tool_try!(opt_str("method")).unwrap_or("gfn2").to_ascii_lowercase();
            let backend = match method_str.as_str() {
                "gfnff" | "gfn-ff" => crate::quantum_runner::QcRunBackend::XtbGfnFf,
                "gfn2" | "gfn2-xtb" => crate::quantum_runner::QcRunBackend::XtbGfn2,
                other => {
                    return Ok(tool_text_result(
                        &format!("Invalid xTB method '{other}': expected 'gfn2' or 'gfnff'"),
                        true,
                    ));
                }
            };
            let mut spec = chiralcraft_formats::QuantumJobSpec::default();
            if let Some(s) = tool_try!(opt_str("solvent")) {
                spec.solvent = s.to_string();
            }
            let cfg = crate::config_dock::UserConfig::load();
            let bins = crate::quantum_runner::detect_qc_binaries(&cfg.xtb_path, &cfg.orca_path, &cfg.gaussian_path);
            let Some(xtb_bin) = bins.xtb_path else {
                return Ok(tool_text_result("xtb binary not found on PATH. Install via `conda install -c conda-forge xtb` or export an input deck with `export_quantum_input`.", true));
            };
            match smiles_to_molecule(smi) {
                Ok(mut mol) => {
                    clean_up_structure_preserving_stereo(&mut mol, &[], 14.40);
                    let lifted = chiralcraft_doc::lift_molecule_2d_to_3d(&mol);
                    let cancel = std::sync::atomic::AtomicBool::new(false);
                    match crate::quantum_runner::run_qc_job_blocking(
                        backend,
                        &lifted,
                        format!("{smi}|{backend:?}"),
                        &spec,
                        &xtb_bin,
                        &cancel,
                    ) {
                        Ok(out) => {
                            let scale = out.ir_prediction.default_scale_factor;
                            let mut lines = vec![format!(
                                "{} completed in {:.1}s | Modes: {} | Imaginary: {}\n{}",
                                out.ir_prediction.source.label(),
                                out.elapsed_secs,
                                out.ir_prediction.bands.len(),
                                out.ir_prediction.imaginary_count,
                                out.ir_prediction.format_report(scale)
                            )];
                            for b in out.ir_prediction.bands.iter().take(12) {
                                lines.push(format!(
                                    "  {:.1} cm^-1 (Int {:.1} km/mol, {}) — {}",
                                    b.scaled_wavenumber(scale),
                                    b.intensity_km_mol.unwrap_or(0.0),
                                    b.strength,
                                    b.assignment
                                ));
                            }
                            tool_text_result(&lines.join("\n"), false)
                        }
                        Err(e) => tool_text_result(&format!("xTB run failed: {e}"), true),
                    }
                }
                Err(e) => tool_text_result(&format!("Invalid SMILES: {e}"), true),
            }
        }
        "substructure_search" => {
            let query_str = tool_try!(req_str("query"));
            let target_smi = tool_try!(opt_str("smiles"));
            let lib_path = tool_try!(opt_str("library_path"));
            let lipinski_only = tool_try!(opt_bool("lipinski_only", false));
            let no_pains_only = tool_try!(opt_bool("no_pains_only", false));
            if target_smi.is_none() && lib_path.is_none() {
                return Ok(tool_text_result(
                    "Provide at least one of 'smiles' or 'library_path' to search.",
                    true,
                ));
            }
            let smarts = match parse_smarts_query(query_str) {
                Ok(sq) => sq,
                Err(e) => return Ok(tool_text_result(&format!("Invalid substructure query: {e}"), true)),
            };
            let mut sections: Vec<String> = Vec::new();
            if let Some(smi) = target_smi {
                match smiles_to_molecule(smi) {
                    Ok(mol) => {
                        let hits = find_smarts_matches(&mol, &smarts);
                        if hits.is_empty() {
                            sections.push(format!("Target SMILES '{smi}': NO MATCH for '{query_str}'"));
                        } else {
                            let labels: Vec<String> = hits
                                .iter()
                                .map(|&ai| {
                                    let sym = get_element(mol.atoms[ai].z)
                                        .map(|e| e.symbol)
                                        .unwrap_or("?");
                                    format!("{sym}#{ai}")
                                })
                                .collect();
                            sections.push(format!(
                                "Target SMILES '{smi}': MATCHED {} atom(s) for '{query_str}': {}",
                                hits.len(),
                                labels.join(", ")
                            ));
                        }
                    }
                    Err(e) => return Ok(tool_text_result(&format!("Invalid target SMILES: {e}"), true)),
                }
            }
            if let Some(path) = lib_path {
                match load_screening_library(path, 14.40) {
                    Ok(recs) => {
                        let total = recs.len();
                        let mut matched_lines: Vec<String> = Vec::new();
                        for r in &recs {
                            if lipinski_only && !r.medchem.lipinski_pass {
                                continue;
                            }
                            if no_pains_only && !r.medchem.alerts.is_empty() {
                                continue;
                            }
                            if has_smarts(&r.molecule, &smarts) {
                                matched_lines.push(format!(
                                    "  #{:03} {} | {} | MW {:.1} | LogP {:.2} | QED {:.2} | Alerts {} | {}",
                                    r.index,
                                    r.title,
                                    r.formula,
                                    r.medchem.mw,
                                    r.medchem.log_p,
                                    r.medchem.qed,
                                    r.medchem.alerts.len(),
                                    r.smiles
                                ));
                            }
                        }
                        let header = format!(
                            "Library '{path}': {} of {total} compound(s) matched '{query_str}'",
                            matched_lines.len()
                        );
                        if matched_lines.is_empty() {
                            sections.push(header);
                        } else {
                            sections.push(format!("{header}\n{}", matched_lines.join("\n")));
                        }
                    }
                    Err(e) => return Ok(tool_text_result(&format!("Library load error: {e}"), true)),
                }
            }
            tool_text_result(&sections.join("\n\n"), false)
        }
        "green_chemistry_metrics" => {
            let react_arr = match args.and_then(|a| a.get("reactant_smiles")) {
                Some(JsonValue::Array(arr)) if !arr.is_empty() => arr,
                Some(JsonValue::Array(_)) => {
                    return Ok(tool_text_result(
                        "Invalid argument 'reactant_smiles': must contain at least one SMILES string",
                        true,
                    ));
                }
                Some(_) => {
                    return Ok(tool_text_result(
                        "Invalid argument 'reactant_smiles': expected array of strings",
                        true,
                    ));
                }
                None => {
                    return Ok(tool_text_result(
                        "Missing required argument: reactant_smiles",
                        true,
                    ));
                }
            };
            let prod_smi = tool_try!(req_str("product_smiles"));
            let scale_mmol = match args.and_then(|a| a.get("scale_mmol")) {
                None | Some(JsonValue::Null) => 1.0,
                Some(JsonValue::Number(v)) if v.is_finite() && *v > 0.0 => *v,
                Some(_) => {
                    return Ok(tool_text_result(
                        "Invalid argument 'scale_mmol': expected positive number",
                        true,
                    ));
                }
            };
            let yield_pct = match args.and_then(|a| a.get("yield_pct")) {
                None | Some(JsonValue::Null) => 100.0,
                Some(JsonValue::Number(v)) if v.is_finite() && (0.0..=100.0).contains(v) => *v,
                Some(_) => {
                    return Ok(tool_text_result(
                        "Invalid argument 'yield_pct': expected number in 0..=100",
                        true,
                    ));
                }
            };
            let equivs: Vec<f64> = match args.and_then(|a| a.get("equivalents")) {
                None | Some(JsonValue::Null) => vec![1.0; react_arr.len()],
                Some(JsonValue::Array(arr)) => {
                    let mut out = Vec::with_capacity(arr.len());
                    for v in arr {
                        match v {
                            JsonValue::Number(n) if n.is_finite() && *n > 0.0 => out.push(*n),
                            _ => {
                                return Ok(tool_text_result(
                                    "Invalid argument 'equivalents': expected array of positive numbers",
                                    true,
                                ));
                            }
                        }
                    }
                    out
                }
                Some(_) => {
                    return Ok(tool_text_result(
                        "Invalid argument 'equivalents': expected array of numbers",
                        true,
                    ));
                }
            };
            let mut rows: Vec<StoichiometryRow> = Vec::with_capacity(react_arr.len() + 1);
            let mut total_reactant_mg = 0.0_f64;
            for (idx, item) in react_arr.iter().enumerate() {
                let Some(rsmi) = item.as_str() else {
                    return Ok(tool_text_result(
                        "Invalid argument 'reactant_smiles': every element must be a string",
                        true,
                    ));
                };
                let mol = match smiles_to_molecule(rsmi) {
                    Ok(m) => m,
                    Err(e) => {
                        return Ok(tool_text_result(
                            &format!("Invalid reactant SMILES #{}: {e}", idx + 1),
                            true,
                        ));
                    }
                };
                let rep = compute_analysis_report(&mol);
                let eq = equivs.get(idx).copied().unwrap_or(1.0);
                let mmol = scale_mmol * eq;
                let mass_mg = mmol * rep.mol_weight;
                total_reactant_mg += mass_mg;
                if !mmol.is_finite() || !mass_mg.is_finite() || !total_reactant_mg.is_finite() {
                    return Ok(tool_text_result(
                        "Scale/equivalents overflowed finite mass range",
                        true,
                    ));
                }
                rows.push(StoichiometryRow {
                    mol_idx: idx,
                    label: format!("Reactant {}", idx + 1),
                    role: "Reactant".to_string(),
                    formula: rep.formula,
                    mw: rep.mol_weight,
                    equivalents: eq,
                    mmol,
                    mass_mg,
                    density_g_ml: 0.0,
                    volume_ul: 0.0,
                    yield_pct: 100.0,
                });
            }
            let pmol = match smiles_to_molecule(prod_smi) {
                Ok(m) => m,
                Err(e) => {
                    return Ok(tool_text_result(
                        &format!("Invalid product SMILES: {e}"),
                        true,
                    ));
                }
            };
            let prep = compute_analysis_report(&pmol);
            let prod_mass_mg = scale_mmol * prep.mol_weight;
            let actual_prod_mg = prod_mass_mg * (yield_pct / 100.0);
            if !prod_mass_mg.is_finite() || !actual_prod_mg.is_finite() {
                return Ok(tool_text_result(
                    "Scale/equivalents overflowed finite mass range",
                    true,
                ));
            }
            rows.push(StoichiometryRow {
                mol_idx: react_arr.len(),
                label: "Product".to_string(),
                role: "Product".to_string(),
                formula: prep.formula.clone(),
                mw: prep.mol_weight,
                equivalents: 1.0,
                mmol: scale_mmol,
                mass_mg: prod_mass_mg,
                density_g_ml: 0.0,
                volume_ul: 0.0,
                yield_pct,
            });
            let gc = compute_green_chem_metrics(&rows, yield_pct);
            if !gc.atom_economy_pct.is_none_or(f64::is_finite)
                || !gc.reaction_mass_efficiency_pct.is_none_or(f64::is_finite)
                || !gc.e_factor.is_none_or(f64::is_finite)
            {
                return Ok(tool_text_result(
                    "Scale/equivalents overflowed finite mass range",
                    true,
                ));
            }
            let ae_str = gc
                .atom_economy_pct
                .map(|v| format!("{v:.2}%"))
                .unwrap_or_else(|| "N/A".to_string());
            let rme_str = gc
                .reaction_mass_efficiency_pct
                .map(|v| format!("{v:.2}%"))
                .unwrap_or_else(|| "N/A".to_string());
            let ef_str = gc
                .e_factor
                .map(|v| format!("{v:.3}"))
                .unwrap_or_else(|| "N/A".to_string());
            let pmi_str = gc
                .e_factor
                .map(|v| format!("{:.3}", v + 1.0))
                .unwrap_or_else(|| "N/A".to_string());
            let summary = format!(
                "Product: {} (MW {:.2}) | Sum Reactants MW: {:.2} | Scale: {:.3} mmol | Yield: {:.1}%\n\
                 Atom Economy (AE): {ae_str}\n\
                 Reaction Mass Efficiency (RME): {rme_str}\n\
                 Sheldon E-Factor: {ef_str}\n\
                 Process Mass Intensity (PMI): {pmi_str}",
                prep.formula, prep.mol_weight, gc.reactants_mw_sum, scale_mmol, yield_pct
            );
            tool_text_result(&summary, false)
        }
        other => return Err(format!("Unknown tool: {other}")),
    })
}

fn handle_mcp_request_bytes(buf: &[u8]) -> Option<String> {
    match std::str::from_utf8(buf) {
        Ok(line) => handle_mcp_request(line),
        Err(e) => Some(rpc_err(None, -32700, &format!("Parse error: invalid UTF-8 ({e})"))),
    }
}

/// Runs the line-delimited JSON-RPC 2.0 MCP server on stdin/stdout (`chiralcraft --mcp`).
pub fn run_mcp_stdio_server() {
    let stdin = io::stdin();
    let mut stdout = io::stdout();
    let mut input = stdin.lock();
    let mut buf = Vec::new();
    loop {
        buf.clear();
        // read_until (not lines()) so one non-UTF-8 line yields a parse error instead of killing the server
        match input.read_until(b'\n', &mut buf) {
            Ok(0) | Err(_) => break,
            Ok(_) => {}
        }
        if let Some(reply) = handle_mcp_request_bytes(&buf) {
            let _ = writeln!(stdout, "{reply}");
            let _ = stdout.flush();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mcp_protocol_initialize_list_and_tools() {
        let init = handle_mcp_request(r#"{"jsonrpc":"2.0","id":1,"method":"initialize","params":{}}"#).unwrap();
        assert!(!init.contains('\n'), "MCP NDJSON responses must be single-line");
        assert!(init.contains("\"chiralcraft\"") && init.contains("protocolVersion"));
        assert!(JsonValue::parse(&init).is_ok());

        let list = handle_mcp_request(r#"{"jsonrpc":"2.0","id":2,"method":"tools/list"}"#).unwrap();
        assert!(!list.contains('\n'), "tools/list must be single-line NDJSON");
        let parsed = JsonValue::parse(&list).expect("tools/list must be valid JSON");
        let tools = parsed.get("result").and_then(|r| r.get("tools")).and_then(|t| t.as_array()).unwrap();
        assert_eq!(tools.len(), 21, "All 21 MCP tools must be exposed");

        let analyze = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"analyze_smiles","arguments":{"smiles":"CCO"}}}"#,
        ).unwrap();
        assert!(!analyze.contains('\n') && JsonValue::parse(&analyze).is_ok());
        assert!(analyze.contains("C2H6O") && analyze.contains("ethanol") && analyze.contains("LFQSCWFLJHTTHZ-UHFFFAOYSA-N"));

        // Verify substructure_search on single SMILES (SMARTS-lite) & library file
        let sub_hit = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":30,"method":"tools/call","params":{"name":"substructure_search","arguments":{"query":"C(=O)[OH]","smiles":"CC(=O)Oc1ccccc1C(=O)O"}}}"#,
        ).unwrap();
        assert!(sub_hit.contains("MATCHED 3 atom(s)"), "expected 3-atom carboxylic acid match: {sub_hit}");
        let sub_miss = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":31,"method":"tools/call","params":{"name":"substructure_search","arguments":{"query":"C(=O)[OH]","smiles":"CC(=O)OC"}}}"#,
        ).unwrap();
        assert!(sub_miss.contains("NO MATCH"), "ester must not match C(=O)[OH]: {sub_miss}");

        let tmp_lib = std::env::temp_dir().join(format!("chiralcraft-mcp-lib-{}.smi", std::process::id()));
        fs::write(
            &tmp_lib,
            "CC(=O)Oc1ccccc1C(=O)O\tAspirin\nClc1ccccc1\tChlorobenzene\nCCO\tEthanol\n",
        ).unwrap();
        let sub_lib_req = format!(
            r#"{{"jsonrpc":"2.0","id":32,"method":"tools/call","params":{{"name":"substructure_search","arguments":{{"query":"[F,Cl,Br,I]","library_path":"{}"}}}}}}"#,
            json_escape(&tmp_lib.to_string_lossy())
        );
        let sub_lib = handle_mcp_request(&sub_lib_req).unwrap();
        let _ = fs::remove_file(&tmp_lib);
        assert!(sub_lib.contains("1 of 3 compound(s) matched") && sub_lib.contains("Chlorobenzene"), "library SMARTS filter failed: {sub_lib}");

        // Verify green_chemistry_metrics (Salicylic acid + Ac2O -> Aspirin, 80% yield)
        let gc_resp = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":33,"method":"tools/call","params":{"name":"green_chemistry_metrics","arguments":{"reactant_smiles":["O=C(O)c1ccccc1O","CC(=O)OC(=O)C"],"product_smiles":"CC(=O)Oc1ccccc1C(=O)O","yield_pct":80}}}"#,
        ).unwrap();
        assert!(gc_resp.contains("Atom Economy (AE): 75.00%") && gc_resp.contains("Reaction Mass Efficiency (RME): 60.00%") && gc_resp.contains("Sheldon E-Factor: 0.667") && gc_resp.contains("Process Mass Intensity (PMI): 1.667"), "unexpected green chem output: {gc_resp}");

        let gc_bad = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":34,"method":"tools/call","params":{"name":"green_chemistry_metrics","arguments":{"reactant_smiles":[],"product_smiles":"CCO"}}}"#,
        ).unwrap();
        assert!(gc_bad.contains("\"isError\":true"));

        let svg = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"render_editable_svg","arguments":{"smiles":"c1ccccc1","stylesheet":"Nature","dark_ink":true}}}"#,
        ).unwrap();
        assert!(!svg.contains('\n') && JsonValue::parse(&svg).is_ok());
        assert!(svg.contains("chiralcraft:document") && svg.contains("#F2F5F9"));

        // Verify parse_jcamp_ir end-to-end with HQI comparison
        let tmp_jdx = std::env::temp_dir().join(format!("chiralcraft-mcp-ir-{}.jdx", std::process::id()));
        let sample_jdx = "##TITLE=Test Ketone IR\n##DATA TYPE=INFRARED SPECTRUM\n##XUNITS=1/CM\n##YUNITS=TRANSMITTANCE\n##FIRSTX=4000\n##LASTX=400\n##NPOINTS=5\n##XYDATA=(X++(Y..Y))\n4000 0.98 0.95 0.15 0.92 0.97\n##END=\n";
        fs::write(&tmp_jdx, sample_jdx).unwrap();
        let jdx_req = format!(
            r#"{{"jsonrpc":"2.0","id":5,"method":"tools/call","params":{{"name":"parse_jcamp_ir","arguments":{{"path":"{}","compare_smiles":"CC(=O)C"}}}}}}"#,
            json_escape(&tmp_jdx.to_string_lossy())
        );
        let jdx_resp = handle_mcp_request(&jdx_req).unwrap();
        assert!(!jdx_resp.contains('\n') && JsonValue::parse(&jdx_resp).is_ok());
        assert!(jdx_resp.contains("Test Ketone IR") && jdx_resp.contains("HQI ="));

        let bad_cmp_req = format!(
            r#"{{"jsonrpc":"2.0","id":6,"method":"tools/call","params":{{"name":"parse_jcamp_ir","arguments":{{"path":"{}","compare_smiles":"[invalid_smiles"}}}}}}"#,
            json_escape(&tmp_jdx.to_string_lossy())
        );
        let bad_cmp_resp = handle_mcp_request(&bad_cmp_req).unwrap();
        let _ = fs::remove_file(&tmp_jdx);
        assert!(bad_cmp_resp.contains("\"isError\":true"), "invalid compare_smiles must error: {bad_cmp_resp}");
    }

    #[test]
    fn test_mcp_jsonrpc_validation_and_search_mode() {
        // Missing / wrong jsonrpc -> -32600
        let r1 = handle_mcp_request(r#"{"id":1,"method":"ping"}"#).unwrap();
        assert!(r1.contains("-32600"), "missing jsonrpc must fail: {r1}");
        let r2 = handle_mcp_request(r#"{"jsonrpc":"1.0","id":1,"method":"ping"}"#).unwrap();
        assert!(r2.contains("-32600"), "wrong jsonrpc must fail: {r2}");

        // Invalid id types (bool/object/array) -> -32600
        for bad in [
            r#"{"jsonrpc":"2.0","id":true,"method":"ping"}"#,
            r#"{"jsonrpc":"2.0","id":{},"method":"ping"}"#,
            r#"{"jsonrpc":"2.0","id":[],"method":"ping"}"#,
        ] {
            let resp = handle_mcp_request(bad).unwrap();
            assert!(resp.contains("-32600"), "invalid id {bad} must fail: {resp}");
        }

        // Invalid UTF-8 bytes -> -32700 Parse error
        let utf8_err = handle_mcp_request_bytes(&[0xff, 0xfe, b'\n']).unwrap();
        assert!(utf8_err.contains("-32700"), "invalid UTF-8 must emit -32700: {utf8_err}");

        // Wrong-type optional args -> isError: true
        let bad_bool = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":10,"method":"tools/call","params":{"name":"render_editable_svg","arguments":{"smiles":"CCO","transparent":"yes"}}}"#,
        ).unwrap();
        assert!(bad_bool.contains("\"isError\":true"), "non-bool transparent must error: {bad_bool}");

        let bad_nuc = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":11,"method":"tools/call","params":{"name":"predict_nmr","arguments":{"smiles":"CCO","nucleus":13}}}"#,
        ).unwrap();
        assert!(bad_nuc.contains("\"isError\":true"), "non-string nucleus must error: {bad_nuc}");

        // search_chem_db exposes `mode` in schema and rejects invalid/non-string mode with isError: true
        assert!(tools_list_json().contains(r#""mode":{"type":"string","enum":["name_or_id","smiles","similarity","substructure"]}"#));
        let bad_mode = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":12,"method":"tools/call","params":{"name":"search_chem_db","arguments":{"query":"CCO","mode":"bogus"}}}"#,
        ).unwrap();
        assert!(bad_mode.contains("\"isError\":true"), "invalid mode string must error: {bad_mode}");
        let bad_mode_type = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":13,"method":"tools/call","params":{"name":"search_chem_db","arguments":{"query":"CCO","mode":42}}}"#,
        ).unwrap();
        assert!(bad_mode_type.contains("\"isError\":true"), "non-string mode must error: {bad_mode_type}");
    }

    #[test]
    fn test_green_chemistry_metrics_rejects_mass_overflow() {
        let resp = handle_mcp_request(
            r#"{"jsonrpc":"2.0","id":35,"method":"tools/call","params":{"name":"green_chemistry_metrics","arguments":{"reactant_smiles":["CCO"],"product_smiles":"CC=O","scale_mmol":1e307}}}"#,
        )
        .unwrap();
        assert!(
            resp.contains("\"isError\":true")
                && resp.contains("Scale/equivalents overflowed finite mass range"),
            "overflowing scale_mmol must return isError: true: {resp}"
        );
    }
}
