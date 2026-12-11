//! Computational Chemistry Bridge: ORCA (`.inp`/`.out`), Gaussian (`.gjf`/`.log`),
//! xTB (`GFN2-xTB` / `GFN-FF` `vibspectrum` & `g98.out`), and Molden (`.molden`).
//!
//! - Exports ready-to-run DFT / semi-empirical input decks directly from any 2D/3D `ChemMolecule`
//!   with automatic explicit-H 3D placement and UFF pre-optimization.
//! - Parses completed ORCA `.out`, Gaussian `.log`, xTB `g98.out` / `vibspectrum`, and Molden `.molden`
//!   files to extract optimized 3D coordinates, SCF energy (Hartree), HOMO/LUMO gap (eV), dipole moment (Debye),
//!   and full harmonic IR spectra (wavenumbers `cm⁻¹`, intensities `km/mol`, imaginary mode count,
//!   symmetry labels, and 3D Cartesian normal-mode displacement vectors).

use std::path::Path;

use chiralcraft_chem::{
    get_element, get_element_by_symbol, prepare_molecule_for_quantum, total_formal_charge,
    BondDisplay, CcVal, ChemAtom, ChemMolecule, IrBand, IrPrediction, IrSpectrumSource,
};

const PT_PER_ANG: f64 = 14.40 / 1.50;
const BOHR_TO_ANG: f64 = 0.529_177_210_9;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QuantumProgram {
    Orca,
    Gaussian,
    Xtb,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QuantumJobType {
    OptFreq,
    SinglePoint,
    TdDft,
    Nmr,
}

#[derive(Debug, Clone, PartialEq)]
pub struct QuantumJobSpec {
    pub program: QuantumProgram,
    pub method: String,
    pub basis: String,
    pub job_type: QuantumJobType,
    pub charge: i32,
    pub multiplicity: u32,
    pub solvent: String, // "None", "THF", "DCM", "Water", "DMSO", "MeCN", "Toluene"
    pub nprocs: u32,
    /// Automatically materialize implicit hydrogens in 3D before writing Cartesian coordinates.
    pub add_explicit_hydrogens: bool,
    /// Run a quick pure-Rust UFF-lite 3D relaxation before writing Cartesian coordinates.
    pub pre_optimize_uff: bool,
    /// xTB Hamiltonian level: `2` = GFN2-xTB (default), `1` = GFN1-xTB, `0` = GFN-FF.
    pub xtb_gfn_level: u8,
}

impl Default for QuantumJobSpec {
    fn default() -> Self {
        Self {
            program: QuantumProgram::Orca,
            method: "B3LYP".to_string(),
            basis: "def2-TZVP".to_string(),
            job_type: QuantumJobType::OptFreq,
            charge: 0,
            multiplicity: 1,
            solvent: "None".to_string(),
            nprocs: 4,
            add_explicit_hydrogens: true,
            pre_optimize_uff: true,
            xtb_gfn_level: 2,
        }
    }
}

#[inline]
fn eff_z(z: i32) -> i32 {
    match z {
        225 | 226 => 1,
        z => z.max(0),
    }
}

fn molecule_angstrom_coords_prepared(
    mol: &ChemMolecule,
    spec: &QuantumJobSpec,
) -> (Vec<(String, f64, f64, f64)>, i32, i32) {
    if mol.atoms.is_empty() {
        return (Vec::new(), spec.charge, 0);
    }
    let prep = prepare_molecule_for_quantum(mol, spec.add_explicit_hydrogens, spec.pre_optimize_uff);
    let m = &prep.molecule;
    let nf = m.atoms.len() as f64;
    let cx = m.atoms.iter().map(|a| a.x).sum::<f64>() / nf;
    let cy = m.atoms.iter().map(|a| a.y).sum::<f64>() / nf;
    let cz = m.atoms.iter().map(|a| a.z_coord).sum::<f64>() / nf;
    let mut sum_z = 0i32;
    let coords = m
        .atoms
        .iter()
        .map(|a| {
            sum_z += eff_z(a.z);
            let sym = match a.z {
                225 | 226 => "H",
                z => get_element(z).map(|e| e.symbol).unwrap_or("C"),
            }
            .to_string();
            (
                sym,
                (a.x - cx) / PT_PER_ANG,
                -(a.y - cy) / PT_PER_ANG,
                (a.z_coord - cz) / PT_PER_ANG,
            )
        })
        .collect();
    let charge = if spec.charge == 0 {
        total_formal_charge(m)
    } else {
        spec.charge
    };
    let n_elec = sum_z - charge;
    (coords, charge, n_elec)
}

/// Maps hyphenated Ahlrichs basis names to Gaussian's unhyphenated keywords.
fn gaussian_basis_keyword(basis: &str) -> String {
    let trimmed = basis.trim();
    match trimmed.to_ascii_lowercase().as_str() {
        "def2-tzvp" => "Def2TZVP".to_string(),
        "def2-svp" => "Def2SVP".to_string(),
        "def2-sv(p)" => "Def2SVPP".to_string(),
        "def2-tzvpp" => "Def2TZVPP".to_string(),
        "def2-qzvp" => "Def2QZVP".to_string(),
        "def2-qzvpp" => "Def2QZVPP".to_string(),
        _ => trimmed.to_string(),
    }
}

/// Returns `true` when D3BJ empirical dispersion should be appended to the method keyword.
fn should_add_d3bj(method: &str) -> bool {
    let up = method.trim().to_ascii_uppercase();
    if up.is_empty() {
        return false;
    }
    if up.contains("-D")
        || up.contains("D3")
        || up.contains("D4")
        || up.contains("-3C")
        || up.contains("WB97XD")
    {
        return false;
    }
    if up == "HF"
        || up == "RHF"
        || up == "UHF"
        || up.starts_with("MP2")
        || up.starts_with("RI-MP2")
        || up.starts_with("CCSD")
        || up.starts_with("DLPNO-CCSD")
        || up.starts_with("M06")
    {
        return false;
    }
    true
}

/// Ensures spin multiplicity parity matches the electron count so exported decks never abort.
fn resolve_multiplicity(n_elec: i32, requested: u32) -> u32 {
    let n = n_elec.max(0);
    let mult = requested.max(1);
    let unpaired = mult as i32 - 1;
    if unpaired <= n && (n - unpaired).rem_euclid(2) == 0 {
        mult
    } else if n % 2 == 0 {
        1
    } else {
        2
    }
}

/// Resolves a parity-valid spin multiplicity (`2S + 1`) for `mol` at `charge`, matching
/// `molecule_angstrom_coords_prepared` (`D`/`T` mapped to `Z = 1`). When `mol` already carries
/// explicit hydrogens (such as `prepare_molecule_for_quantum` output), counts the explicit atoms
/// directly; for skeletal heavy-atom-only drawings, also includes `CcVal::compute(mol)` implicit H.
pub fn resolve_molecule_multiplicity(
    mol: &ChemMolecule,
    charge: i32,
    requested_multiplicity: u32,
) -> u32 {
    let has_explicit_h = mol.atoms.iter().any(|a| matches!(a.z, 1 | 225 | 226));
    let mut sum_z: i32 = mol.atoms.iter().map(|a| eff_z(a.z)).sum();
    if !has_explicit_h {
        let val = CcVal::compute(mol);
        for i in 0..mol.atoms.len() {
            sum_z += i32::from(val.implicit_h(i));
        }
    }
    resolve_multiplicity(sum_z - charge, requested_multiplicity)
}

/// Case-insensitive element symbol lookup supporting isotopes (`D` => 225, `T` => 226) and atom labels like `C1`.
fn lookup_element_ci(raw: &str) -> Option<i32> {
    let letters: String = raw.trim().chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    if letters.is_empty() {
        return None;
    }
    if letters.eq_ignore_ascii_case("D") {
        return Some(225);
    }
    if letters.eq_ignore_ascii_case("T") {
        return Some(226);
    }
    let mut chars = letters.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let rest: String = chars.map(|c| c.to_ascii_lowercase()).collect();
    let norm = format!("{first}{rest}");
    get_element_by_symbol(&norm).map(|el| el.z)
}

/// Maps the UI solvent shorthand to the keyword each program actually recognises
/// (xTB ALPB has no `dcm`/`mecn`; Gaussian SCRF has no `DCM`/`MeCN`). Unknown names pass through.
fn solvent_keyword(solvent: &str, program: &str) -> String {
    let s = solvent.trim();
    let key = s.to_ascii_lowercase();
    let mapped = match (program, key.as_str()) {
        ("xtb", "dcm" | "dichloromethane") => "ch2cl2",
        ("xtb", "mecn" | "acetonitrile") => "acetonitrile",
        ("xtb", "tetrahydrofuran") => "thf",
        (_, "dcm") => "Dichloromethane",
        (_, "mecn") => "Acetonitrile",
        ("xtb", _) => return key,
        _ => return s.to_string(),
    };
    mapped.to_string()
}

/// Generates a ready-to-run **ORCA** `.inp` input deck.
pub fn export_orca_input(mol: &ChemMolecule, spec: &QuantumJobSpec) -> String {
    let (coords, charge, n_elec) = molecule_angstrom_coords_prepared(mol, spec);
    let mult = resolve_multiplicity(n_elec, spec.multiplicity);
    let job_kw = match spec.job_type {
        QuantumJobType::OptFreq => "Opt Freq",
        QuantumJobType::SinglePoint => "SP",
        QuantumJobType::TdDft => "SP",
        QuantumJobType::Nmr => "NMR",
    };
    let disp = if should_add_d3bj(&spec.method) { " D3BJ" } else { "" };
    let solv = if spec.solvent.eq_ignore_ascii_case("none") || spec.solvent.trim().is_empty() {
        String::new()
    } else {
        format!(" CPCM({})", solvent_keyword(&spec.solvent, "orca"))
    };
    let mut out = format!(
        "# Generated by ChiralCraft Quantum Bridge\n! {} {}{} {}{}\n%pal nprocs {} end\n%maxcore 2000\n",
        spec.method, spec.basis, disp, job_kw, solv, spec.nprocs.max(1)
    );
    if spec.job_type == QuantumJobType::TdDft {
        out.push_str("%tddft\n  nroots 15\n  tda false\nend\n");
    }
    out.push_str(&format!("\n* xyz {} {}\n", charge, mult));
    for (sym, x, y, z) in coords {
        out.push_str(&format!("  {:<3} {:12.6} {:12.6} {:12.6}\n", sym, x, y, z));
    }
    out.push_str("*\n");
    out
}

/// Generates a ready-to-run **Gaussian 16** `.gjf` input deck.
pub fn export_gaussian_input(mol: &ChemMolecule, spec: &QuantumJobSpec) -> String {
    let (coords, charge, n_elec) = molecule_angstrom_coords_prepared(mol, spec);
    let mult = resolve_multiplicity(n_elec, spec.multiplicity);
    let basis_kw = gaussian_basis_keyword(&spec.basis);
    let job_kw = match spec.job_type {
        QuantumJobType::OptFreq => "Opt Freq",
        QuantumJobType::SinglePoint => "SP",
        QuantumJobType::TdDft => "TD=(NStates=15)",
        QuantumJobType::Nmr => "NMR=GIAO",
    };
    let disp = if should_add_d3bj(&spec.method) {
        " EmpiricalDispersion=GD3BJ"
    } else {
        ""
    };
    let solv = if spec.solvent.eq_ignore_ascii_case("none") || spec.solvent.trim().is_empty() {
        String::new()
    } else {
        format!(" SCRF=(SMD,Solvent={})", solvent_keyword(&spec.solvent, "gaussian"))
    };
    let mut out = format!(
        "%nprocshared={}\n%mem=4GB\n#p {}/{}{} {}{}\n\nChiralCraft Generated Job\n\n{} {}\n",
        spec.nprocs.max(1),
        spec.method,
        basis_kw,
        disp,
        job_kw,
        solv,
        charge,
        mult
    );
    for (sym, x, y, z) in coords {
        out.push_str(&format!("  {:<3} {:12.6} {:12.6} {:12.6}\n", sym, x, y, z));
    }
    out.push('\n');
    out
}

/// Generates a ready-to-run **xTB (GFN2-xTB / GFN-FF)** `.xyz` coordinate block + CLI command header.
pub fn export_xtb_input(mol: &ChemMolecule, spec: &QuantumJobSpec) -> String {
    let (coords, charge, n_elec) = molecule_angstrom_coords_prepared(mol, spec);
    let mult = resolve_multiplicity(n_elec, spec.multiplicity);
    let task = match spec.job_type {
        QuantumJobType::OptFreq => "--ohess",
        QuantumJobType::SinglePoint => "--scc",
        QuantumJobType::TdDft | QuantumJobType::Nmr => "--opt",
    };
    let method_flag = match spec.xtb_gfn_level {
        0 => "--gfnff",
        1 => "--gfn 1",
        _ => "--gfn 2",
    };
    let solv = if spec.solvent.eq_ignore_ascii_case("none") || spec.solvent.trim().is_empty() {
        String::new()
    } else {
        format!(" --alpb {}", solvent_keyword(&spec.solvent, "xtb"))
    };
    let uhf = mult.saturating_sub(1);
    let mut out = format!(
        "{}\n# Run: xtb structure.xyz {} --chrg {} --uhf {} {}{}\n",
        coords.len(),
        method_flag,
        charge,
        uhf,
        task,
        solv
    );
    for (sym, x, y, z) in coords {
        out.push_str(&format!("{:<3} {:12.6} {:12.6} {:12.6}\n", sym, x, y, z));
    }
    out
}

pub fn export_quantum_input(mol: &ChemMolecule, spec: &QuantumJobSpec) -> String {
    match spec.program {
        QuantumProgram::Orca => export_orca_input(mol, spec),
        QuantumProgram::Gaussian => export_gaussian_input(mol, spec),
        QuantumProgram::Xtb => export_xtb_input(mol, spec),
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct QuantumIrMode {
    pub mode_index: usize,
    pub wavenumber_cm1: f64,
    /// Physical IR intensity in `km/mol` (0.0 if inactive or unavailable).
    pub intensity_km_mol: f64,
    pub symmetry: Option<String>,
    pub is_imaginary: bool,
    /// Cartesian normal-mode displacements `[dx, dy, dz]` per atom (aligned with `optimized_molecule.atoms`).
    pub displacements: Vec<[f64; 3]>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct QuantumOutputReport {
    pub program: String,
    pub converged: bool,
    pub energy_hartree: Option<f64>,
    pub homo_ev: Option<f64>,
    pub lumo_ev: Option<f64>,
    pub homo_lumo_gap_ev: Option<f64>,
    pub dipole_debye: Option<f64>,
    pub ir_frequencies_cm1: Vec<f64>,
    pub ir_modes: Vec<QuantumIrMode>,
    pub imaginary_mode_count: usize,
    pub optimized_molecule: Option<ChemMolecule>,
}

fn atom_mass(z: i32) -> f64 {
    match z {
        225 => 2.014,
        226 => 3.016,
        _ => get_element(z).map(|e| e.atomic_weight()).unwrap_or(12.011),
    }
}

fn describe_normal_mode(
    mode: &QuantumIrMode,
    opt_mol: Option<&ChemMolecule>,
    parent_heavy_map: Option<&[Option<usize>]>,
) -> (String, Vec<usize>, Vec<(usize, f64)>) {
    let mut atom_weights: Vec<(usize, f64)> = Vec::new();
    let mut canvas_indices: Vec<usize> = Vec::new();
    let mut detail = String::new();

    if let Some(mol) = opt_mol {
        if mode.displacements.len() == mol.atoms.len() && !mol.atoms.is_empty() {
            let mut raw_ke = Vec::with_capacity(mol.atoms.len());
            let mut total_ke = 0.0_f64;
            for (i, d) in mode.displacements.iter().enumerate() {
                let m = atom_mass(mol.atoms[i].z);
                let ke = m * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
                raw_ke.push((i, ke));
                total_ke += ke;
            }
            if total_ke > 1e-12 {
                for (i, ke) in &mut raw_ke {
                    *ke /= total_ke;
                    let _ = i;
                }
                raw_ke.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
                atom_weights = raw_ke.iter().take(6).copied().collect();

                // Map top contributing atoms back to 2D canvas heavy atoms when available
                let mut seen = std::collections::BTreeSet::new();
                for &(ai, w) in &raw_ke {
                    if w < 0.08 && !canvas_indices.is_empty() {
                        break;
                    }
                    let mapped = parent_heavy_map
                        .and_then(|pm| pm.get(ai).copied().flatten())
                        .unwrap_or_else(|| {
                            // If atom is H/D/T, map to its bonded heavy neighbor
                            if matches!(mol.atoms[ai].z, 1 | 225 | 226) {
                                mol.bonds
                                    .iter()
                                    .find_map(|b| {
                                        if b.begin_atom == ai {
                                            Some(b.end_atom)
                                        } else if b.end_atom == ai {
                                            Some(b.begin_atom)
                                        } else {
                                            None
                                        }
                                    })
                                    .unwrap_or(ai)
                            } else {
                                ai
                            }
                        });
                    if seen.insert(mapped) {
                        canvas_indices.push(mapped);
                    }
                    if canvas_indices.len() >= 4 {
                        break;
                    }
                }

                // Human-readable dominant group summary from top 2 atoms
                let sym_of = |idx: usize| -> &'static str {
                    match mol.atoms[idx].z {
                        225 => "D",
                        226 => "T",
                        z => get_element(z).map(|e| e.symbol).unwrap_or("X"),
                    }
                };
                if raw_ke.len() >= 2 {
                    let (a0, w0) = raw_ke[0];
                    let (a1, w1) = raw_ke[1];
                    let bonded = mol
                        .bonds
                        .iter()
                        .any(|b| (b.begin_atom == a0 && b.end_atom == a1) || (b.begin_atom == a1 && b.end_atom == a0));
                    let pct = ((w0 + w1) * 100.0).round() as i32;
                    if bonded {
                        let kind = if mode.wavenumber_cm1 >= 1500.0 {
                            "stretch"
                        } else if mode.wavenumber_cm1 >= 1000.0 {
                            "stretch/bend"
                        } else {
                            "bend/wag"
                        };
                        detail = format!(
                            "{}{}–{}{} {} ({}%)",
                            sym_of(a0),
                            a0 + 1,
                            sym_of(a1),
                            a1 + 1,
                            kind,
                            pct
                        );
                    } else {
                        detail = format!(
                            "{}{} ({:.0}%), {}{} ({:.0}%)",
                            sym_of(a0),
                            a0 + 1,
                            w0 * 100.0,
                            sym_of(a1),
                            a1 + 1,
                            w1 * 100.0
                        );
                    }
                } else if let Some(&(a0, w0)) = raw_ke.first() {
                    detail = format!("{}{} ({:.0}%)", sym_of(a0), a0 + 1, w0 * 100.0);
                }
            }
        }
    }

    let label = if mode.is_imaginary {
        if detail.is_empty() {
            format!("Imaginary Mode #{} (TS / saddle)", mode.mode_index)
        } else {
            format!("Imaginary Mode #{} · {detail}", mode.mode_index)
        }
    } else if detail.is_empty() {
        match &mode.symmetry {
            Some(sym) => format!("Harmonic Mode #{} ({sym})", mode.mode_index),
            None => format!("Harmonic Mode #{}", mode.mode_index),
        }
    } else {
        format!("Mode #{} · {detail}", mode.mode_index)
    };

    (label, canvas_indices, atom_weights)
}

impl QuantumOutputReport {
    /// Converts parsed quantum vibrational modes into a full `IrPrediction` ready for FT-IR Studio
    /// plotting, HQI comparison, 2D canvas highlighting, and 3D normal-mode animation.
    pub fn to_ir_prediction(
        &self,
        parent_heavy_map: Option<&[Option<usize>]>,
    ) -> Option<IrPrediction> {
        if self.ir_modes.is_empty() && self.ir_frequencies_cm1.is_empty() {
            return None;
        }
        let source = match self.program.as_str() {
            "ORCA" => IrSpectrumSource::OrcaDft,
            "Gaussian" => IrSpectrumSource::GaussianDft,
            "xTB (GFN-FF)" => IrSpectrumSource::XtbGfnFf,
            "xTB" | "GFN2-xTB" => IrSpectrumSource::XtbGfn2,
            "Molden" => IrSpectrumSource::Molden,
            _ => IrSpectrumSource::OrcaDft,
        };
        let default_scale = source.recommended_scale_factor();

        let modes: Vec<QuantumIrMode> = if !self.ir_modes.is_empty() {
            self.ir_modes.clone()
        } else {
            self.ir_frequencies_cm1
                .iter()
                .enumerate()
                .map(|(k, &f)| QuantumIrMode {
                    mode_index: k + 1,
                    wavenumber_cm1: f,
                    intensity_km_mol: 25.0,
                    symmetry: None,
                    is_imaginary: f < 0.0,
                    displacements: Vec::new(),
                })
                .collect()
        };

        let max_int = modes
            .iter()
            .filter(|m| !m.is_imaginary && m.wavenumber_cm1 >= 200.0)
            .map(|m| m.intensity_km_mol)
            .fold(0.0_f64, f64::max);
        let has_real_int = max_int > 1e-6;

        let mut bands = Vec::with_capacity(modes.len());
        let mut imag_cnt = 0usize;
        for m in &modes {
            if m.is_imaginary {
                imag_cnt += 1;
            }
            let norm_int = if m.is_imaginary {
                0.0
            } else if has_real_int {
                (m.intensity_km_mol / max_int).clamp(0.0, 1.0)
            } else {
                0.55
            };
            let strength = if m.is_imaginary {
                "imag"
            } else if norm_int >= 0.70 {
                "vs"
            } else if norm_int >= 0.40 {
                "s"
            } else if norm_int >= 0.15 {
                "m"
            } else {
                "w"
            };
            let (assignment, atom_indices, atom_weights) =
                describe_normal_mode(m, self.optimized_molecule.as_ref(), parent_heavy_map);
            bands.push(IrBand {
                wavenumber_cm1: m.wavenumber_cm1,
                intensity: norm_int,
                intensity_km_mol: if has_real_int {
                    Some(m.intensity_km_mol)
                } else {
                    None
                },
                width_cm1: 9.0,
                strength: strength.to_string(),
                assignment,
                symmetry: m.symmetry.clone(),
                is_imaginary: m.is_imaginary,
                mode_index: Some(m.mode_index),
                atom_indices,
                atom_weights,
                normal_mode_vectors: if m.displacements.is_empty() {
                    None
                } else {
                    Some(m.displacements.clone())
                },
            });
        }

        // Sort real bands high -> low cm^-1, placing imaginary modes first for immediate visibility
        bands.sort_by(|a, b| {
            match (a.is_imaginary, b.is_imaginary) {
                (true, false) => std::cmp::Ordering::Less,
                (false, true) => std::cmp::Ordering::Greater,
                _ => b
                    .wavenumber_cm1
                    .partial_cmp(&a.wavenumber_cm1)
                    .unwrap_or(std::cmp::Ordering::Equal),
            }
        });

        let mut pred = IrPrediction {
            source,
            bands,
            imaginary_count: imag_cnt.max(self.imaginary_mode_count),
            default_scale_factor: default_scale,
            report_text: String::new(),
            mode_geometry_3d: self.optimized_molecule.clone(),
        };
        pred.report_text = pred.format_report(default_scale);
        Some(pred)
    }
}

fn coords_to_3d_mol(raw: &[(i32, f64, f64, f64)]) -> Option<ChemMolecule> {
    if raw.is_empty() {
        return None;
    }
    let mut xyz = format!("{}\nQuantum Optimized Geometry\n", raw.len());
    for &(z, x, y, zc) in raw {
        let sym = match z {
            225 => "D",
            226 => "T",
            _ => get_element(z).map(|e| e.symbol).unwrap_or("C"),
        };
        xyz.push_str(&format!("{sym} {x:.6} {y:.6} {zc:.6}\n"));
    }
    crate::xyz_to_molecule(&xyz).ok()
}

/// Parses a TURBOMOLE / xTB `vibspectrum` file.
pub fn parse_xtb_vibspectrum(text: &str) -> Result<Vec<QuantumIrMode>, String> {
    let mut modes = Vec::new();
    let mut in_block = false;
    for line in text.lines() {
        let t = line.trim();
        if t.starts_with("$vibrational spectrum") {
            in_block = true;
            continue;
        }
        if !in_block {
            continue;
        }
        if t.starts_with("$end") {
            break;
        }
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let toks: Vec<&str> = t.split_whitespace().collect();
        // Format: "  7   a     1635.42    72.45   YES    YES" OR without symmetry "  7  1635.42  72.45  YES  YES"
        if toks.len() >= 3 {
            let Ok(idx) = toks[0].parse::<usize>() else {
                continue;
            };
            let (sym, wn, inten) = if let Ok(f) = toks[1].parse::<f64>() {
                let int_v = toks.get(2).and_then(|s| s.parse::<f64>().ok()).unwrap_or(0.0);
                (None, f, int_v)
            } else if toks.len() >= 4 {
                let Ok(f) = toks[2].parse::<f64>() else {
                    continue;
                };
                let int_v = toks[3].parse::<f64>().unwrap_or(0.0);
                (Some(toks[1].to_string()), f, int_v)
            } else {
                continue;
            };
            if wn.abs() < 1e-2 {
                continue; // skip 6 translational/rotational zero modes
            }
            modes.push(QuantumIrMode {
                mode_index: idx,
                wavenumber_cm1: wn,
                intensity_km_mol: inten.max(0.0),
                symmetry: sym,
                is_imaginary: wn < 0.0,
                displacements: Vec::new(),
            });
        }
    }
    if modes.is_empty() {
        Err("No vibrational modes found in vibspectrum".to_string())
    } else {
        Ok(modes)
    }
}

/// Parses a Molden vibrational file (`molden.input` / `.molden`) with `[FREQ]`, `[INT]`, `[FR-COORD]`, `[FR-NORM-COORD]`.
pub fn parse_molden_vibrations(text: &str) -> Result<QuantumOutputReport, String> {
    let lines: Vec<&str> = text.lines().collect();
    let mut freqs: Vec<f64> = Vec::new();
    let mut ints: Vec<f64> = Vec::new();
    let mut fr_coords: Vec<(i32, f64, f64, f64)> = Vec::new();
    let mut atoms_coords: Vec<(i32, f64, f64, f64)> = Vec::new();
    let mut mode_vecs: Vec<Vec<[f64; 3]>> = Vec::new();

    #[derive(PartialEq)]
    enum Sec {
        None,
        Freq,
        Int,
        FrCoord,
        AtomsAngs,
        AtomsAu,
        FrNormCoord,
    }
    let mut sec = Sec::None;
    let mut cur_vec: Vec<[f64; 3]> = Vec::new();
    let mut in_vib = false;

    for raw in &lines {
        let t = raw.trim();
        if t.is_empty() {
            continue;
        }
        if t.starts_with('[') {
            if in_vib && !cur_vec.is_empty() {
                mode_vecs.push(std::mem::take(&mut cur_vec));
                in_vib = false;
            }
            let up = t.to_ascii_uppercase();
            sec = if up.starts_with("[FREQ]") {
                Sec::Freq
            } else if up.starts_with("[INT]") {
                Sec::Int
            } else if up.starts_with("[FR-COORD]") {
                Sec::FrCoord
            } else if up.starts_with("[ATOMS]") {
                if up.contains("ANGS") {
                    Sec::AtomsAngs
                } else {
                    Sec::AtomsAu
                }
            } else if up.starts_with("[FR-NORM-COORD]") {
                Sec::FrNormCoord
            } else {
                Sec::None
            };
            continue;
        }
        match sec {
            Sec::Freq => {
                if let Ok(v) = t.split_whitespace().next().unwrap_or("").parse::<f64>() {
                    freqs.push(v);
                }
            }
            Sec::Int => {
                if let Ok(v) = t.split_whitespace().next().unwrap_or("").parse::<f64>() {
                    ints.push(v);
                }
            }
            Sec::FrCoord => {
                let toks: Vec<&str> = t.split_whitespace().collect();
                if toks.len() >= 4 {
                    if let (Some(z), Ok(x), Ok(y), Ok(zc)) = (
                        lookup_element_ci(toks[0]),
                        toks[1].parse::<f64>(),
                        toks[2].parse::<f64>(),
                        toks[3].parse::<f64>(),
                    ) {
                        // Molden [FR-COORD] is in Bohr (a.u.)
                        fr_coords.push((z, x * BOHR_TO_ANG, y * BOHR_TO_ANG, zc * BOHR_TO_ANG));
                    }
                }
            }
            Sec::AtomsAngs | Sec::AtomsAu => {
                let toks: Vec<&str> = t.split_whitespace().collect();
                if toks.len() >= 6 {
                    if let (Some(z), Ok(x), Ok(y), Ok(zc)) = (
                        toks[2].parse::<i32>().ok().or_else(|| lookup_element_ci(toks[0])),
                        toks[3].parse::<f64>(),
                        toks[4].parse::<f64>(),
                        toks[5].parse::<f64>(),
                    ) {
                        let s = if sec == Sec::AtomsAu { BOHR_TO_ANG } else { 1.0 };
                        atoms_coords.push((z, x * s, y * s, zc * s));
                    }
                }
            }
            Sec::FrNormCoord => {
                if t.to_ascii_lowercase().starts_with("vibration") {
                    if in_vib && !cur_vec.is_empty() {
                        mode_vecs.push(std::mem::take(&mut cur_vec));
                    }
                    in_vib = true;
                    continue;
                }
                let toks: Vec<&str> = t.split_whitespace().collect();
                if toks.len() >= 3 {
                    if let (Ok(dx), Ok(dy), Ok(dz)) = (
                        toks[0].parse::<f64>(),
                        toks[1].parse::<f64>(),
                        toks[2].parse::<f64>(),
                    ) {
                        cur_vec.push([dx, dy, dz]);
                    }
                }
            }
            Sec::None => {}
        }
    }
    if in_vib && !cur_vec.is_empty() {
        mode_vecs.push(cur_vec);
    }
    if freqs.is_empty() {
        return Err("No [FREQ] vibrational modes found in Molden file".to_string());
    }

    let mut ir_modes = Vec::new();
    let mut ir_freqs = Vec::new();
    let mut imag_cnt = 0usize;
    for (k, &f) in freqs.iter().enumerate() {
        if f.abs() < 1e-2 {
            continue;
        }
        let is_imag = f < 0.0;
        if is_imag {
            imag_cnt += 1;
        } else {
            ir_freqs.push(f);
        }
        ir_modes.push(QuantumIrMode {
            mode_index: k + 1,
            wavenumber_cm1: f,
            intensity_km_mol: ints.get(k).copied().unwrap_or(0.0).max(0.0),
            symmetry: None,
            is_imaginary: is_imag,
            displacements: mode_vecs.get(k).cloned().unwrap_or_default(),
        });
    }

    let coords = if !fr_coords.is_empty() { fr_coords } else { atoms_coords };
    Ok(QuantumOutputReport {
        program: "Molden".to_string(),
        converged: true,
        energy_hartree: None,
        homo_ev: None,
        lumo_ev: None,
        homo_lumo_gap_ev: None,
        dipole_debye: None,
        ir_frequencies_cm1: ir_freqs,
        ir_modes,
        imaginary_mode_count: imag_cnt,
        optimized_molecule: coords_to_3d_mol(&coords),
    })
}

/// Parses an ORCA `.out`, Gaussian `.log`, xTB `g98.out`/`vibspectrum`/stdout, Molden `.molden`,
/// or ORCA/Gaussian `.inp`/`.gjf` file into a `QuantumOutputReport`.
pub fn parse_quantum_output(text: &str) -> Result<QuantumOutputReport, String> {
    if text.contains("[Molden Format]") || (text.contains("[FREQ]") && text.contains("[FR-NORM-COORD]")) {
        return parse_molden_vibrations(text);
    }
    if text.contains("$vibrational spectrum") {
        let modes = parse_xtb_vibspectrum(text)?;
        let imag_cnt = modes.iter().filter(|m| m.is_imaginary).count();
        let freqs = modes
            .iter()
            .filter(|m| !m.is_imaginary)
            .map(|m| m.wavenumber_cm1)
            .collect();
        return Ok(QuantumOutputReport {
            program: "xTB".to_string(),
            converged: true,
            energy_hartree: None,
            homo_ev: None,
            lumo_ev: None,
            homo_lumo_gap_ev: None,
            dipole_debye: None,
            ir_frequencies_cm1: freqs,
            ir_modes: modes,
            imaginary_mode_count: imag_cnt,
            optimized_molecule: None,
        });
    }

    let is_xtb = text.contains("x T B")
        || text.contains("xtb version")
        || text.contains("xtb output")
        || text.contains("xtb:")
        || text.contains("GFN2-xTB")
        || text.contains("GFN-FF")
        || text.contains("xtb --");
    let is_orca = text.contains("* O   R   C   A *")
        || text.contains("FINAL SINGLE POINT ENERGY")
        || text.contains("CARTESIAN COORDINATES (ANGSTROEM)")
        || text.contains("* xyz");
    let is_gauss = text.contains("Gaussian, Inc.")
        || text.contains("Gaussian 98")
        || text.contains("SCF Done:")
        || text.contains("Standard orientation:")
        || text.contains("Frequencies --")
        || text.contains("#p ");

    let program = if is_xtb {
        if text.contains("GFN-FF") || text.contains("--gfnff") {
            "xTB (GFN-FF)".to_string()
        } else {
            "xTB".to_string()
        }
    } else if is_orca {
        "ORCA".to_string()
    } else if is_gauss {
        "Gaussian".to_string()
    } else {
        "Quantum Output".to_string()
    };

    let mut converged = text.contains("ORCA TERMINATED NORMALLY")
        || text.contains("Normal termination of Gaussian")
        || text.contains("normal termination of xtb")
        || text.contains("HURRAY");
    let mut energy_hartree: Option<f64> = None;
    let mut homo_ev: Option<f64> = None;
    let mut lumo_ev: Option<f64> = None;
    let mut homo_lumo_gap_override: Option<f64> = None;
    let mut dipole_debye: Option<f64> = None;
    let mut ir_freqs: Vec<f64> = Vec::new();
    let mut last_coords: Vec<(i32, f64, f64, f64)> = Vec::new();

    // ORCA structured vibrational data
    let mut orca_vib_freqs: std::collections::BTreeMap<usize, (f64, bool)> = std::collections::BTreeMap::new();
    let mut orca_ir_ints: std::collections::BTreeMap<usize, (f64, f64)> = std::collections::BTreeMap::new();
    let mut orca_norm_cols: std::collections::BTreeMap<usize, Vec<f64>> = std::collections::BTreeMap::new();
    let mut saw_orca_vib_banner = false;
    // Gaussian / xTB g98.out structured vibrational modes
    let mut gauss_modes: Vec<QuantumIrMode> = Vec::new();
    let mut in_gauss_occ = false;

    let lines: Vec<&str> = text.lines().collect();
    // Gaussian `.gjf`/`.com` input: the route (`#...`) is the first line after optional `%` Link-0 lines.
    let gjf_route_idx = if text.contains("orientation:") || text.contains("* xyz") {
        None
    } else {
        lines
            .iter()
            .position(|l| {
                let t = l.trim();
                !(t.is_empty() || t.starts_with('%'))
            })
            .filter(|&k| lines[k].trim_start().starts_with('#'))
    };
    let mut i = 0usize;
    while i < lines.len() {
        let line = lines[i].trim();

        if Some(i) == gjf_route_idx {
            // Route section, blank, title section, blank, "charge mult", Cartesian atoms, blank.
            let mut j = i;
            for _ in 0..2 {
                while j < lines.len() && !lines[j].trim().is_empty() {
                    j += 1;
                }
                j += 1;
            }
            let cm_ok = lines.get(j).is_some_and(|l| {
                let t: Vec<&str> = l.split(|c: char| c.is_whitespace() || c == ',').filter(|s| !s.is_empty()).collect();
                t.len() >= 2 && t[0].parse::<i32>().is_ok() && t[1].parse::<i32>().is_ok()
            });
            if cm_ok {
                let mut block = Vec::new();
                j += 1;
                while j < lines.len() && !lines[j].trim().is_empty() {
                    let toks: Vec<&str> = lines[j]
                        .split(|c: char| c.is_whitespace() || c == ',')
                        .filter(|s| !s.is_empty())
                        .collect();
                    // "C x y z" or "C 0 x y z" (freeze flag); labels like "C1"/"C(Fragment=1)" allowed.
                    if toks.len() == 4 || toks.len() == 5 {
                        let z = toks[0].parse::<i32>().ok().or_else(|| lookup_element_ci(toks[0]));
                        let n = toks.len();
                        if let (Some(z), Ok(x), Ok(y), Ok(zc)) = (
                            z,
                            toks[n - 3].parse::<f64>(),
                            toks[n - 2].parse::<f64>(),
                            toks[n - 1].parse::<f64>(),
                        ) {
                            if z > 0 {
                                block.push((z, x, y, zc));
                            }
                        }
                    }
                    j += 1;
                }
                if !block.is_empty() {
                    last_coords = block;
                }
            }
        }

        // 1. Final SCF Energy (ORCA, Gaussian, xTB)
        if let Some(rest) = line.strip_prefix("FINAL SINGLE POINT ENERGY") {
            if let Some(v) = rest.split_whitespace().next().and_then(|s| s.parse::<f64>().ok()) {
                energy_hartree = Some(v);
            }
        } else if line.starts_with("SCF Done:") {
            if let Some(after_eq) = line.split('=').nth(1) {
                if let Some(v) = after_eq.split_whitespace().next().and_then(|s| s.parse::<f64>().ok()) {
                    energy_hartree = Some(v);
                }
            }
        } else if line.contains("TOTAL ENERGY") && line.contains("Eh") {
            let toks: Vec<&str> = line.split_whitespace().collect();
            for w in toks.windows(2) {
                if w[1] == "Eh" {
                    if let Ok(v) = w[0].parse::<f64>() {
                        energy_hartree = Some(v);
                    }
                }
            }
        } else if line.contains("HOMO-LUMO GAP") && line.contains("eV") {
            let toks: Vec<&str> = line.split_whitespace().collect();
            for w in toks.windows(2) {
                if w[1] == "eV" {
                    if let Ok(v) = w[0].parse::<f64>() {
                        homo_lumo_gap_override = Some(v);
                    }
                }
            }
        }

        // 2. Dipole Moment (Debye)
        if line.starts_with("Magnitude (Debye)") {
            if let Some(v) = line.split(':').nth(1).and_then(|s| s.trim().parse::<f64>().ok()) {
                dipole_debye = Some(v);
            }
        } else if line.contains("Tot=") && line.contains("X=") && line.contains("Y=") {
            if let Some(after) = line.split("Tot=").nth(1) {
                if let Some(v) = after.split_whitespace().next().and_then(|s| s.parse::<f64>().ok()) {
                    dipole_debye = Some(v);
                }
            }
        } else if line.starts_with("full:") && line.split_whitespace().count() == 5 {
            // xTB dipole line: "full:  0.000  0.000  1.854  1.854" (x y z a.u. + tot Debye).
            // The quadrupole "full:" row has 6 components and must not overwrite the dipole.
            if let Some(last) = line.split_whitespace().last().and_then(|s| s.parse::<f64>().ok()) {
                dipole_debye = Some(last);
            }
        }

        // 3. ORCA Orbital Energies block
        if line == "ORBITAL ENERGIES" {
            let mut j = i + 1;
            let mut prev_occ_ev = None;
            while j < lines.len() {
                let l = lines[j].trim();
                if l.is_empty() && prev_occ_ev.is_some() {
                    break;
                }
                let toks: Vec<&str> = l.split_whitespace().collect();
                if toks.len() >= 4 && toks[0].parse::<usize>().is_ok() {
                    if let (Ok(occ), Ok(ev)) = (toks[1].parse::<f64>(), toks[3].parse::<f64>()) {
                        if occ > 0.5 {
                            prev_occ_ev = Some(ev);
                        } else if prev_occ_ev.is_some() {
                            homo_ev = prev_occ_ev;
                            lumo_ev = Some(ev);
                            break;
                        }
                    }
                }
                j += 1;
            }
        }

        // 4. Gaussian Alpha occ./virt. eigenvalues (Hartree -> eV * 27.211386)
        // Reset lumo_ev whenever a new SCF cycle's occupied block begins so Opt Freq always uses final HOMO & final LUMO!
        if line.starts_with("Alpha  occ. eigenvalues --") {
            if !in_gauss_occ {
                lumo_ev = None;
                in_gauss_occ = true;
            }
            if let Some(last) = line
                .split("--")
                .nth(1)
                .and_then(|s| s.split_whitespace().last())
                .and_then(|v| v.parse::<f64>().ok())
            {
                homo_ev = Some(last * 27.211_386);
            }
        } else if line.starts_with("Alpha virt. eigenvalues --") {
            in_gauss_occ = false;
            if lumo_ev.is_none() {
                if let Some(first) = line
                    .split("--")
                    .nth(1)
                    .and_then(|s| s.split_whitespace().next())
                    .and_then(|v| v.parse::<f64>().ok())
                {
                    lumo_ev = Some(first * 27.211_386);
                }
            }
        } else if !line.is_empty() {
            in_gauss_occ = false;
        }

        // 5a. ORCA VIBRATIONAL FREQUENCIES block
        if line == "VIBRATIONAL FREQUENCIES" {
            orca_vib_freqs.clear();
            saw_orca_vib_banner = true;
            let mut j = i + 1;
            let mut seen_any = false;
            while j < lines.len() {
                let l = lines[j].trim();
                if l.is_empty() && seen_any {
                    break;
                }
                if l.contains("cm**-1") && l.contains(':') {
                    if let Some((left, right)) = l.split_once(':') {
                        if let (Ok(idx), Some(f)) = (
                            left.trim().parse::<usize>(),
                            right.split_whitespace().next().and_then(|s| s.parse::<f64>().ok()),
                        ) {
                            seen_any = true;
                            if f.abs() > 1e-2 {
                                let imag = f < 0.0 || l.contains("imaginary");
                                orca_vib_freqs.insert(idx, (f, imag));
                            }
                        }
                    }
                }
                j += 1;
            }
        }

        // 5b. ORCA IR SPECTRUM block (supports ORCA 4/5/6 column layouts)
        if line == "IR SPECTRUM" {
            orca_ir_ints.clear();
            let mut j = i + 1;
            let mut int_col_after_colon: Option<usize> = None;
            let mut seen_rows = false;
            while j < lines.len() {
                let l = lines[j].trim();
                if l.is_empty() && seen_rows {
                    break;
                }
                if l.starts_with("Mode") && (l.contains("freq") || l.contains("Int")) {
                    // Strip parenthesized unit tokens like "(cm**-1)" or "(km/mol)" before computing column index
                    let hdr_toks: Vec<&str> = l
                        .split_whitespace()
                        .filter(|t| !(t.starts_with('(') && t.ends_with(')')))
                        .collect();
                    if let Some(pos) = hdr_toks.iter().position(|&t| t == "Int" || t.starts_with("Int(")) {
                        int_col_after_colon = Some(pos.saturating_sub(1));
                    } else if l.contains("eps") && l.contains("T**2") {
                        int_col_after_colon = Some(2);
                    } else {
                        int_col_after_colon = Some(1);
                    }
                    j += 1;
                    continue;
                }
                if let Some((left, right)) = l.split_once(':') {
                    if let Ok(mode_idx) = left.trim().parse::<usize>() {
                        let toks: Vec<&str> = right.split_whitespace().collect();
                        if let Some(freq) = toks.first().and_then(|s| s.parse::<f64>().ok()) {
                            let col = int_col_after_colon.unwrap_or_else(|| if toks.len() >= 4 { 2 } else { 1 });
                            let inten = toks
                                .get(col)
                                .and_then(|s| s.parse::<f64>().ok())
                                .unwrap_or(0.0)
                                .max(0.0);
                            orca_ir_ints.insert(mode_idx, (freq, inten));
                            seen_rows = true;
                        }
                    }
                }
                j += 1;
            }
        }

        // 5c. ORCA NORMAL MODES matrix (3N x 3N column blocks)
        if line == "NORMAL MODES" {
            orca_norm_cols.clear();
            let mut j = i + 1;
            // Skip descriptive header lines until first column-index row (all integers)
            while j < lines.len() && j < i + 12 {
                let l = lines[j].trim();
                let toks: Vec<&str> = l.split_whitespace().collect();
                if !toks.is_empty() && toks.iter().all(|t| t.parse::<usize>().is_ok()) {
                    break;
                }
                j += 1;
            }
            let mut cur_cols: Vec<usize> = Vec::new();
            while j < lines.len() {
                let l = lines[j].trim();
                if l.is_empty() {
                    if !orca_norm_cols.is_empty() {
                        // Peek ahead across blank line(s): multi-block ORCA NORMAL MODES may have a blank line
                        // before the next all-integer column header (e.g. "6 7 8 9 10 11")
                        let mut k = j + 1;
                        while k < lines.len() && lines[k].trim().is_empty() {
                            k += 1;
                        }
                        let next_is_col_hdr = lines
                            .get(k)
                            .map(|nl| {
                                let nt: Vec<&str> = nl.trim().split_whitespace().collect();
                                !nt.is_empty() && nt.iter().all(|t| t.parse::<usize>().is_ok())
                            })
                            .unwrap_or(false);
                        if !next_is_col_hdr {
                            break;
                        }
                    }
                    j += 1;
                    continue;
                }
                if l.starts_with("---") || l.starts_with("IR SPECTRUM") || l.starts_with("THERMO") {
                    break;
                }
                let toks: Vec<&str> = l.split_whitespace().collect();
                if !toks.is_empty() && toks.iter().all(|t| t.parse::<usize>().is_ok()) {
                    cur_cols = toks.iter().filter_map(|t| t.parse::<usize>().ok()).collect();
                    j += 1;
                    continue;
                }
                if !cur_cols.is_empty() && toks.len() >= 2 {
                    if let Ok(row_idx) = toks[0].parse::<usize>() {
                        if row_idx > 300_000 {
                            break;
                        }
                        for (c_off, &col_id) in cur_cols.iter().enumerate() {
                            if let Some(val) = toks.get(1 + c_off).and_then(|s| s.parse::<f64>().ok()) {
                                // ORCA prints rows 0..3N contiguously; only accept the next/an existing
                                // row so a hostile row index cannot force a huge zero-filled allocation
                                // per column id.
                                let entry = orca_norm_cols.entry(col_id).or_default();
                                if row_idx < entry.len() {
                                    entry[row_idx] = val;
                                } else if row_idx == entry.len() {
                                    entry.push(val);
                                }
                            }
                        }
                    } else {
                        break;
                    }
                }
                j += 1;
            }
        }

        // 5d. Gaussian / xTB g98.out Frequencies + IR Inten + Atom AN X Y Z normal modes
        // Reset on each new Harmonic frequencies header (multi-Hessian logs).
        if line.starts_with("Harmonic frequencies (cm**-1)") {
            gauss_modes.clear();
            ir_freqs.clear();
        }
        // Exclude "Frequencies ---" (3 dashes from Gaussian Freq=HPModes) to prevent double-counting.
        if line.starts_with("Frequencies --") && !line.starts_with("Frequencies ---") {
            let mut block_syms: Vec<Option<String>> = Vec::new();
            if i > 0 {
                let prev = lines[i - 1].trim();
                let ptoks: Vec<&str> = prev.split_whitespace().collect();
                if !ptoks.is_empty()
                    && ptoks.len() <= 3
                    && ptoks.iter().all(|t| t.chars().all(|c| c.is_ascii_alphanumeric() || c == '\'' || c == '"'))
                {
                    block_syms = ptoks.into_iter().map(|s| Some(s.to_string())).collect();
                }
            }
            let block_freqs: Vec<f64> = line
                .split("--")
                .nth(1)
                .map(|r| {
                    r.split_whitespace()
                        .filter_map(|t| t.parse::<f64>().ok())
                        .collect()
                })
                .unwrap_or_default();
            let k_modes = block_freqs.len();
            if k_modes == 0 {
                i += 1;
                continue;
            }
            let mut block_ints = vec![0.0_f64; k_modes];
            let mut block_disps: Vec<Vec<[f64; 3]>> = vec![Vec::new(); k_modes];

            let mut j = i + 1;
            let mut in_atom_table = false;
            while j < lines.len() {
                let l = lines[j].trim();
                if l.starts_with("Frequencies --") || l.starts_with("Thermochemistry") || l.starts_with("-------------------") {
                    break;
                }
                if l.starts_with("IR Inten") {
                    if let Some(rest) = l.split("--").nth(1) {
                        for (m_i, tok) in rest.split_whitespace().enumerate() {
                            if m_i < k_modes {
                                if let Ok(v) = tok.parse::<f64>() {
                                    block_ints[m_i] = v.max(0.0);
                                }
                            }
                        }
                    }
                } else if l.starts_with("Atom") && l.contains("AN") && l.contains('X') {
                    in_atom_table = true;
                } else if in_atom_table {
                    let toks: Vec<&str> = l.split_whitespace().collect();
                    // Row: "1   8   0.00  0.00  0.07   0.00  0.00 -0.05 ..."
                    if toks.len() >= 2 + 3 * k_modes && toks[0].parse::<usize>().is_ok() && toks[1].parse::<i32>().is_ok() {
                        for m_i in 0..k_modes {
                            let base = 2 + 3 * m_i;
                            if let (Ok(dx), Ok(dy), Ok(dz)) = (
                                toks[base].parse::<f64>(),
                                toks[base + 1].parse::<f64>(),
                                toks[base + 2].parse::<f64>(),
                            ) {
                                block_disps[m_i].push([dx, dy, dz]);
                            }
                        }
                    } else if l.is_empty() || toks.len() < 5 {
                        in_atom_table = false;
                        if block_disps.first().is_some_and(|v| !v.is_empty()) {
                            break;
                        }
                    }
                }
                j += 1;
            }

            for m_i in 0..k_modes {
                let f = block_freqs[m_i];
                if f.abs() < 1e-2 {
                    continue;
                }
                let idx = gauss_modes.len() + 1;
                if f > 20.0 {
                    ir_freqs.push(f);
                }
                gauss_modes.push(QuantumIrMode {
                    mode_index: idx,
                    wavenumber_cm1: f,
                    intensity_km_mol: block_ints[m_i],
                    symmetry: block_syms.get(m_i).cloned().flatten(),
                    is_imaginary: f < 0.0,
                    displacements: std::mem::take(&mut block_disps[m_i]),
                });
            }
        } else if line.contains("cm**-1") && line.contains(':') && !saw_orca_vib_banner {
            // Standalone ORCA snippet (like unit tests without VIBRATIONAL FREQUENCIES banner)
            if let Some((left, after)) = line.split_once(':') {
                if let (Ok(idx), Some(f)) = (
                    left.trim().parse::<usize>(),
                    after.split_whitespace().next().and_then(|s| s.parse::<f64>().ok()),
                ) {
                    if f.abs() > 1e-2 {
                        let imag = f < 0.0 || line.contains("imaginary");
                        orca_vib_freqs.insert(idx, (f, imag));
                        if f > 20.0 {
                            ir_freqs.push(f);
                        }
                    }
                }
            }
        }

        // 6. Cartesian Coordinates blocks (ORCA CARTESIAN COORDINATES / * xyz / Gaussian Standard orientation)
        if line == "CARTESIAN COORDINATES (ANGSTROEM)" {
            let mut block = Vec::new();
            let mut j = i + 2;
            while j < lines.len() {
                let l = lines[j].trim();
                if l.is_empty() || l.starts_with("---") {
                    break;
                }
                let toks: Vec<&str> = l.split_whitespace().collect();
                if toks.len() >= 4 {
                    if let (Some(z), Ok(x), Ok(y), Ok(zc)) = (
                        lookup_element_ci(toks[0]),
                        toks[1].parse::<f64>(),
                        toks[2].parse::<f64>(),
                        toks[3].parse::<f64>(),
                    ) {
                        block.push((z, x, y, zc));
                    }
                }
                j += 1;
            }
            if !block.is_empty() {
                last_coords = block;
            }
        } else if line.starts_with("* xyz") {
            let mut block = Vec::new();
            let mut j = i + 1;
            while j < lines.len() {
                let l = lines[j].trim();
                if l == "*" || l.is_empty() {
                    break;
                }
                let toks: Vec<&str> = l.split_whitespace().collect();
                if toks.len() >= 4 {
                    if let (Some(z), Ok(x), Ok(y), Ok(zc)) = (
                        lookup_element_ci(toks[0]),
                        toks[1].parse::<f64>(),
                        toks[2].parse::<f64>(),
                        toks[3].parse::<f64>(),
                    ) {
                        block.push((z, x, y, zc));
                    }
                }
                j += 1;
            }
            if !block.is_empty() {
                last_coords = block;
            }
        } else if line == "Standard orientation:" || line == "Input orientation:" {
            let mut block = Vec::new();
            let mut j = i + 5;
            while j < lines.len() {
                let l = lines[j].trim();
                if l.starts_with("---") || l.is_empty() {
                    break;
                }
                let toks: Vec<&str> = l.split_whitespace().collect();
                if toks.len() >= 5 {
                    let n = toks.len().min(6);
                    if let (Ok(z), Ok(x), Ok(y), Ok(zc)) = (
                        toks[1].parse::<i32>(),
                        toks[n - 3].parse::<f64>(),
                        toks[n - 2].parse::<f64>(),
                        toks[n - 1].parse::<f64>(),
                    ) {
                        block.push((z, x, y, zc));
                    }
                }
                j += 1;
            }
            if !block.is_empty() {
                last_coords = block;
            }
        }

        i += 1;
    }

    // Assemble final structured `ir_modes`
    let mut ir_modes: Vec<QuantumIrMode> = Vec::new();
    if !gauss_modes.is_empty() {
        ir_modes = gauss_modes;
    } else if !orca_vib_freqs.is_empty() || !orca_ir_ints.is_empty() {
        let mut all_ids: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
        all_ids.extend(orca_vib_freqs.keys().copied());
        all_ids.extend(orca_ir_ints.keys().copied());
        let natoms = last_coords.len();
        for mode_id in all_ids {
            let (wn, imag) = orca_vib_freqs
                .get(&mode_id)
                .copied()
                .or_else(|| orca_ir_ints.get(&mode_id).map(|&(f, _)| (f, f < 0.0)))
                .unwrap_or((0.0, false));
            if wn.abs() < 1e-2 {
                continue;
            }
            let inten = orca_ir_ints.get(&mode_id).map(|&(_, v)| v).unwrap_or(0.0);
            let displacements = orca_norm_cols
                .get(&mode_id)
                .and_then(|flat| {
                    if natoms > 0 && flat.len() >= 3 * natoms {
                        Some(
                            (0..natoms)
                                .map(|a| [flat[3 * a], flat[3 * a + 1], flat[3 * a + 2]])
                                .collect(),
                        )
                    } else if flat.len() >= 3 && flat.len() % 3 == 0 {
                        Some(flat.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect())
                    } else {
                        None
                    }
                })
                .unwrap_or_default();
            if !imag && wn > 20.0 && !ir_freqs.iter().any(|&x| (x - wn).abs() < 1e-3) {
                ir_freqs.push(wn);
            }
            ir_modes.push(QuantumIrMode {
                mode_index: mode_id,
                wavenumber_cm1: wn,
                intensity_km_mol: inten,
                symmetry: None,
                is_imaginary: imag,
                displacements,
            });
        }
    }

    let imaginary_mode_count = ir_modes.iter().filter(|m| m.is_imaginary).count();
    let optimized_molecule = coords_to_3d_mol(&last_coords);
    if optimized_molecule.is_none()
        && energy_hartree.is_none()
        && homo_ev.is_none()
        && ir_modes.is_empty()
    {
        return Err("Unrecognized or empty ORCA/Gaussian/xTB/Molden quantum file".to_string());
    }
    let text_low = text.to_ascii_lowercase();
    let has_err = text_low.contains("error termination")
        || text_low.contains("not converge")
        || text_low.contains("aborting the run")
        || text.contains("ERROR");
    if (energy_hartree.is_some() || !ir_modes.is_empty()) && !converged && !has_err {
        converged = true;
    }
    let homo_lumo_gap_ev = homo_lumo_gap_override.or_else(|| match (homo_ev, lumo_ev) {
        (Some(h), Some(l)) => Some(l - h),
        _ => None,
    });

    Ok(QuantumOutputReport {
        program,
        converged,
        energy_hartree,
        homo_ev,
        lumo_ev,
        homo_lumo_gap_ev,
        dipole_debye,
        ir_frequencies_cm1: ir_freqs,
        ir_modes,
        imaginary_mode_count,
        optimized_molecule,
    })
}

/// Parses a completed xTB `--ohess` working directory, combining `g98.out` (preferred for full
/// normal-mode displacements + intensities + geometry), `molden.input`, `vibspectrum`, `xtbopt.xyz`,
/// and stdout log into a unified `QuantumOutputReport`.
pub fn parse_xtb_workdir(dir: &Path, stdout_text: &str, is_gfnff: bool) -> Result<QuantumOutputReport, String> {
    let mut rep = if let Ok(g98) = std::fs::read_to_string(dir.join("g98.out")) {
        parse_quantum_output(&g98)?
    } else if let Ok(molden) = std::fs::read_to_string(dir.join("molden.input")) {
        parse_molden_vibrations(&molden)?
    } else if let Ok(vib) = std::fs::read_to_string(dir.join("vibspectrum")) {
        parse_quantum_output(&vib)?
    } else {
        parse_quantum_output(stdout_text)?
    };

    rep.program = if is_gfnff {
        "xTB (GFN-FF)".to_string()
    } else {
        "xTB".to_string()
    };

    // Enrich with optimized geometry from xtbopt.xyz if missing
    if rep.optimized_molecule.is_none() {
        if let Ok(opt_xyz) = std::fs::read_to_string(dir.join("xtbopt.xyz")) {
            if let Ok(m) = crate::xyz_to_molecule(&opt_xyz) {
                rep.optimized_molecule = Some(m);
            }
        }
    }
    // Enrich with SCF energy / HOMO-LUMO gap / dipole from stdout
    if let Ok(std_rep) = parse_quantum_output(stdout_text) {
        if rep.energy_hartree.is_none() {
            rep.energy_hartree = std_rep.energy_hartree;
        }
        if rep.homo_lumo_gap_ev.is_none() {
            rep.homo_lumo_gap_ev = std_rep.homo_lumo_gap_ev;
        }
        if rep.dipole_debye.is_none() {
            rep.dipole_debye = std_rep.dipole_debye;
        }
        rep.converged = rep.converged || std_rep.converged;
    }
    Ok(rep)
}

/// Convenience helper for loading an `.out`/`.log`/`.inp`/`.gjf`/`.molden` file directly as a `ChemMolecule`.
pub fn quantum_file_to_molecule(text: &str) -> Result<ChemMolecule, String> {
    let rep = parse_quantum_output(text)?;
    rep.optimized_molecule
        .ok_or_else(|| "No Cartesian geometry found in quantum file".to_string())
}

// Keep unused imports silent if any
#[allow(dead_code)]
fn _touch_types() -> (BondDisplay, ChemAtom) {
    (BondDisplay::Solid, ChemAtom::new(1, 6))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::smiles_to_molecule;

    #[test]
    fn test_audit_solvent_keywords_gjf_roundtrip_and_hostile_outputs() {
        let m = smiles_to_molecule("CCO").unwrap();
        let mut spec = QuantumJobSpec::default();
        spec.solvent = "DCM".to_string();
        assert!(export_xtb_input(&m, &spec).contains("--alpb ch2cl2"));
        assert!(export_gaussian_input(&m, &spec).contains("Solvent=Dichloromethane"));
        assert!(export_orca_input(&m, &spec).contains("CPCM(Dichloromethane)"));
        spec.solvent = "MeCN".to_string();
        assert!(export_xtb_input(&m, &spec).contains("--alpb acetonitrile"));
        spec.solvent = "Water".to_string();
        assert!(export_xtb_input(&m, &spec).contains("--alpb water"));
        assert!(export_gaussian_input(&m, &spec).contains("Solvent=Water"));

        // Our own .gjf must load back as a geometry (9 atoms for ethanol incl. explicit H).
        let gjf = export_gaussian_input(&m, &QuantumJobSpec::default());
        let back = quantum_file_to_molecule(&gjf).expect("gjf geometry");
        assert_eq!(back.atoms.len(), 9);
        let gjf2 = "%chk=a.chk\n#p HF/STO-3G SP\n\ntitle\n\n0 1\nO1 0 0.0 0.0 0.1173\n1,0.0,0.7572,-0.4692\nH 0.0 -0.7572 -0.4692\n\n";
        assert_eq!(quantum_file_to_molecule(gjf2).unwrap().atoms.len(), 3);

        // xTB: the quadrupole "full:" row (6 comps) must not overwrite the dipole.
        let xtb = "xtb version 6.6\nmolecular dipole:\n x y z tot (Debye)\n q only: 0.0 0.0 0.0\n   full:  0.000  0.000  0.729  1.854\nmolecular quadrupole (traceless):\n   full:  1.0 2.0 3.0 4.0 5.0 6.0\n          | TOTAL ENERGY             -5.070544 Eh   |\n";
        let rep = parse_quantum_output(xtb).unwrap();
        assert_eq!(rep.dipole_debye, Some(1.854));

        // Hostile: a "Frequencies --" line without numbers must not hang.
        let hang = "Gaussian, Inc.\n Frequencies --  \n SCF Done:  E(RB3LYP) =  -76.4  A.U.\n";
        assert!(parse_quantum_output(hang).is_ok());

        // Hostile: huge ORCA normal-mode row index with many columns must not allocate GBs.
        let mut hostile = String::from("NORMAL MODES\n------------\n\n");
        let cols: Vec<String> = (0..2000).map(|c| c.to_string()).collect();
        hostile.push_str(&cols.join(" "));
        hostile.push('\n');
        hostile.push_str("299999 ");
        hostile.push_str(&vec!["0.1"; 2000].join(" "));
        hostile.push_str("\n\nFINAL SINGLE POINT ENERGY -1.0\n");
        assert!(parse_quantum_output(&hostile).is_ok());
    }

    #[test]
    fn test_orca_and_gaussian_export_adds_explicit_h_and_parses_ir_modes() {
        let m = smiles_to_molecule("CCO").unwrap();
        let spec = QuantumJobSpec::default();
        let inp = export_orca_input(&m, &spec);
        assert!(inp.contains("! B3LYP def2-TZVP") && inp.contains("* xyz 0 1"));
        // Ethanol must have 3 heavy + 6 explicit H = 9 coordinate lines!
        let h_lines = inp.lines().filter(|l| l.trim_start().starts_with("H ")).count();
        assert_eq!(h_lines, 6, "ORCA deck must include all 6 explicit H atoms:\n{inp}");

        let gjf = export_gaussian_input(&m, &spec);
        assert!(gjf.contains("#p B3LYP/Def2TZVP"));
        assert_eq!(gjf.lines().filter(|l| l.trim_start().starts_with("H ")).count(), 6);

        let xtb = export_xtb_input(&m, &spec);
        assert!(xtb.starts_with("9\n") && xtb.contains("--gfn 2"));

        let sample_orca_out = "\
                                 * O   R   C   A *
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000    0.000000    0.117300
  H      0.000000    0.757200   -0.469200
  H      0.000000   -0.757200   -0.469200

ORBITAL ENERGIES
----------------
  NO   OCC          E(Eh)            E(eV)
   4   2.0000      -0.312500        -8.5036
   5   0.0000       0.045000         1.2245

FINAL SINGLE POINT ENERGY       -76.432198765
Magnitude (Debye)      :      1.85420

VIBRATIONAL FREQUENCIES
-----------------------
   5:       -42.10 cm**-1 ***imaginary mode***
   6:      1635.42 cm**-1
   7:      3812.15 cm**-1

NORMAL MODES
------------
                  6           7
      0       0.000000    0.000000
      1       0.000000    0.000000
      2       0.070000    0.050000
      3       0.000000    0.000000
      4       0.430000    0.580000
      5      -0.550000   -0.400000
      6       0.000000    0.000000
      7      -0.430000   -0.580000
      8      -0.550000   -0.400000

IR SPECTRUM
-----------
 Mode   freq       eps      Int      T**2         TX        TY        TZ
----------------------------------------------------------------------------
   6:   1635.42   0.012400   71.40  0.004400  ( 0.000000  0.000000 -0.066332)
   7:   3812.15   0.009100   45.20  0.001200  ( 0.000000  0.034641  0.000000)

                             ****ORCA TERMINATED NORMALLY****
";
        let rep = parse_quantum_output(sample_orca_out).expect("parse ORCA out");
        assert_eq!(rep.program, "ORCA");
        assert!(rep.converged);
        assert!((rep.energy_hartree.unwrap() + 76.432198765).abs() < 1e-6);
        assert!((rep.homo_lumo_gap_ev.unwrap() - 9.7281).abs() < 1e-3);
        assert!((rep.dipole_debye.unwrap() - 1.8542).abs() < 1e-3);
        assert_eq!(rep.imaginary_mode_count, 1);
        assert_eq!(rep.ir_modes.len(), 3);
        let m6 = rep.ir_modes.iter().find(|m| m.mode_index == 6).unwrap();
        assert!((m6.intensity_km_mol - 71.40).abs() < 1e-2);
        assert_eq!(m6.displacements.len(), 3);

        let ir_pred = rep.to_ir_prediction(None).expect("convert to IrPrediction");
        assert_eq!(ir_pred.imaginary_count, 1);
        assert_eq!(ir_pred.source, IrSpectrumSource::OrcaDft);
        assert!(ir_pred.mode_geometry_3d.is_some());
        assert!(ir_pred.bands.iter().any(|b| b.normal_mode_vectors.is_some()));
    }

    #[test]
    fn test_gaussian_g98_xtb_vibspectrum_and_molden_parsers() {
        let g98 = "\
 Gaussian 98: xtb output
 Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic     Atomic              Coordinates (Angstroms)
 Number     Number      Type              X           Y           Z
 ---------------------------------------------------------------------
    1          8           0        0.000000    0.000000    0.117300
    2          1           0        0.000000    0.757200   -0.469200
    3          1           0        0.000000   -0.757200   -0.469200
 ---------------------------------------------------------------------
                      1                      2
                     A1                     B2
 Frequencies --   1595.10                3755.80
 Red. masses --      1.08                   1.04
 IR Inten    --     68.50                  42.10
 Atom AN      X      Y      Z        X      Y      Z
   1   8     0.00   0.00   0.07     0.00   0.07   0.00
   2   1     0.00   0.43  -0.55     0.00  -0.55   0.43
   3   1     0.00  -0.43  -0.55     0.00  -0.55  -0.43
 Normal termination of Gaussian 98.
";
        let rep = parse_quantum_output(g98).expect("parse g98");
        assert_eq!(rep.ir_modes.len(), 2);
        assert_eq!(rep.ir_modes[0].symmetry.as_deref(), Some("A1"));
        assert!((rep.ir_modes[0].intensity_km_mol - 68.50).abs() < 1e-2);
        assert_eq!(rep.ir_modes[0].displacements.len(), 3);

        let vib = "\
$vibrational spectrum
# mode   symmetry   wave number   IR intensity    selection rules
#                      cm**(-1)      (km/mol)       IR     RAMAN
     1                   0.00          0.00000      -        -
     7       a        1610.50         64.20000     YES      YES
     8       b        3680.10         38.90000     YES      YES
$end
";
        let vrep = parse_quantum_output(vib).expect("parse vibspectrum");
        assert_eq!(vrep.program, "xTB");
        assert_eq!(vrep.ir_modes.len(), 2);
        assert!((vrep.ir_modes[0].intensity_km_mol - 64.2).abs() < 1e-2);

        let molden = "\
[Molden Format]
[FREQ]
1615.0
3720.0
[INT]
70.5
41.0
[FR-COORD]
O 0.0 0.0 0.22
H 0.0 1.43 -0.88
H 0.0 -1.43 -0.88
[FR-NORM-COORD]
vibration 1
0.0 0.0 0.07
0.0 0.43 -0.55
0.0 -0.43 -0.55
vibration 2
0.0 0.07 0.0
0.0 -0.55 0.43
0.0 -0.55 -0.43
";
        let mrep = parse_quantum_output(molden).expect("parse molden");
        assert_eq!(mrep.program, "Molden");
        assert_eq!(mrep.ir_modes.len(), 2);
        assert_eq!(mrep.ir_modes[0].displacements.len(), 3);
        assert!(mrep.optimized_molecule.is_some());
        // Direct xTB g98.out import should detect program = "xTB"
        assert_eq!(rep.program, "xTB");
    }

    #[test]
    fn test_orca_multiblock_normal_modes_with_blank_lines_and_gaussian_hpmodes() {
        // Multi-block ORCA NORMAL MODES separated by a blank line + parenthesized (cm**-1) IR header
        let orca_multi = "\
* O   R   C   A *
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000    0.000000    0.117300
  H      0.000000    0.757200   -0.469200
  H      0.000000   -0.757200   -0.469200

VIBRATIONAL FREQUENCIES
-----------------------
   0:         0.00 cm**-1
   6:      1635.42 cm**-1

NORMAL MODES
------------
                  0           1
      0       0.000000    0.000000
      1       0.000000    0.000000
      2       0.000000    0.000000

                  6
      0       0.000000
      1       0.000000
      2       0.070000
      3       0.000000
      4       0.430000
      5      -0.550000
      6       0.000000
      7      -0.430000
      8      -0.550000

IR SPECTRUM
-----------
 Mode   freq (cm**-1)   eps   Int (km/mol)   T**2
----------------------------------------------------
   6:   1635.42        0.01   75.25          0.0044
";
        let orep = parse_quantum_output(orca_multi).expect("parse multi-block ORCA");
        assert_eq!(orep.ir_modes.len(), 1);
        assert!((orep.ir_modes[0].intensity_km_mol - 75.25).abs() < 1e-2);
        assert_eq!(orep.ir_modes[0].displacements.len(), 3);
        assert!((orep.ir_modes[0].displacements[1][1] - 0.43).abs() < 1e-4);

        // Gaussian HPModes ("Frequencies ---") followed by standard ("Frequencies --") must NOT double-count
        let gauss_hp = "\
 Gaussian, Inc.
 Frequencies ---   1600.1234
 Frequencies --    1600.12
 IR Inten    --      65.40
 Atom AN      X      Y      Z
   1   8     0.00   0.00   0.07
   2   1     0.00   0.43  -0.55
   3   1     0.00  -0.43  -0.55
 Normal termination of Gaussian 16.
";
        let grep = parse_quantum_output(gauss_hp).expect("parse Gaussian HPModes");
        assert_eq!(grep.program, "Gaussian");
        assert_eq!(grep.ir_modes.len(), 1, "HPModes triple-dash header must not duplicate standard modes");
        assert!((grep.ir_modes[0].intensity_km_mol - 65.40).abs() < 1e-2);
    }

    #[test]
    fn test_quantum_audit_basis_parity_isotopes_5col_and_multi_hessian() {
        // #51: Gaussian Ahlrichs basis mapping
        assert_eq!(gaussian_basis_keyword("def2-TZVP"), "Def2TZVP");
        assert_eq!(gaussian_basis_keyword("def2-svp"), "Def2SVP");
        assert_eq!(gaussian_basis_keyword("def2-SV(P)"), "Def2SVPP");
        assert_eq!(gaussian_basis_keyword("def2-TZVPP"), "Def2TZVPP");
        assert_eq!(gaussian_basis_keyword("def2-QZVP"), "Def2QZVP");
        assert_eq!(gaussian_basis_keyword("def2-QZVPP"), "Def2QZVPP");
        assert_eq!(gaussian_basis_keyword("6-311+G(d,p)"), "6-311+G(d,p)");

        // #50 & #52: Deuterium/Tritium export as H with eff_z=1, masses 2.014/3.016, and parity fix
        assert!((atom_mass(225) - 2.014).abs() < 1e-6);
        assert!((atom_mass(226) - 3.016).abs() < 1e-6);
        let mut d2o = ChemMolecule::new();
        d2o.add_atom(ChemAtom::new(1, 8));
        d2o.add_atom(ChemAtom::new(2, 225));
        d2o.add_atom(ChemAtom::new(3, 226));
        let mut spec = QuantumJobSpec::default();
        spec.add_explicit_hydrogens = false;
        spec.pre_optimize_uff = false;
        spec.multiplicity = 2; // invalid for 10 electrons -> must adjust to 1
        let orca_d2o = export_orca_input(&d2o, &spec);
        assert!(orca_d2o.contains("* xyz 0 1"));
        assert_eq!(orca_d2o.lines().filter(|l| l.trim_start().starts_with("H ")).count(), 2);
        let gauss_d2o = export_gaussian_input(&d2o, &spec);
        assert!(gauss_d2o.contains("\n0 1\n"));
        let xtb_d2o = export_xtb_input(&d2o, &spec);
        assert!(xtb_d2o.contains("--uhf 0"));

        // Radical (odd electron count: CH3 -> 9 electrons) with requested mult=1 -> must adjust to 2
        let mut ch3 = ChemMolecule::new();
        ch3.add_atom(ChemAtom::new(1, 6));
        ch3.add_atom(ChemAtom::new(2, 1));
        ch3.add_atom(ChemAtom::new(3, 1));
        ch3.add_atom(ChemAtom::new(4, 1));
        spec.multiplicity = 1;
        assert!(export_orca_input(&ch3, &spec).contains("* xyz 0 2"));
        assert!(export_gaussian_input(&ch3, &spec).contains("\n0 2\n"));
        assert!(export_xtb_input(&ch3, &spec).contains("--uhf 1"));

        // #88: Dispersion omitted for already-dispersed / non-BJ methods
        spec.method = "wB97X-D3".to_string();
        assert!(!export_orca_input(&d2o, &spec).contains("D3BJ"));
        assert!(!export_gaussian_input(&d2o, &spec).contains("EmpiricalDispersion=GD3BJ"));
        spec.method = "HF".to_string();
        assert!(!export_orca_input(&d2o, &spec).contains("D3BJ"));
        assert!(!export_gaussian_input(&d2o, &spec).contains("EmpiricalDispersion=GD3BJ"));
        spec.method = "M06-2X".to_string();
        assert!(!export_orca_input(&d2o, &spec).contains("D3BJ"));

        // #53: 5-column G98/xTB Standard orientation + case-insensitive elements + D/T preservation
        let g98_5col = "\
 Gaussian 98: xtb output
 Standard orientation:
 --------------------------------------------------
 Center   Atomic         Coordinates (Angstroms)
 Number   Number         X           Y           Z
 --------------------------------------------------
    1        8      0.000000    0.000000    0.117300
    2        1      0.000000    0.757200   -0.469200
    3        1      0.000000   -0.757200   -0.469200
 --------------------------------------------------
";
        let m5 = quantum_file_to_molecule(g98_5col).expect("5-col g98 geometry");
        assert_eq!(m5.atoms.len(), 3);
        assert_eq!(m5.atoms[0].z, 8);

        let orca_ci = "* xyz 0 1\nCL 0.0 0.0 0.0\nd 1.27 0.0 0.0\n*\n";
        let mci = quantum_file_to_molecule(orca_ci).expect("ci orca xyz");
        assert_eq!((mci.atoms[0].z, mci.atoms[1].z), (17, 225));

        // #88: Standalone ORCA snippet without banner parses ALL modes
        let snippet = "6: 1635.42 cm**-1\n7: 3657.05 cm**-1\n8: 3755.90 cm**-1\n";
        let srep = parse_quantum_output(snippet).expect("standalone snippet");
        assert_eq!(srep.ir_modes.len(), 3);

        // #88: Multi-Hessian ORCA and Gaussian logs keep only the final Hessian
        let multi_orca = "\
* O   R   C   A *
VIBRATIONAL FREQUENCIES
-----------------------
   6:      1500.00 cm**-1
   7:      3500.00 cm**-1

VIBRATIONAL FREQUENCIES
-----------------------
   6:      1635.42 cm**-1
";
        let morep = parse_quantum_output(multi_orca).expect("multi-hessian orca");
        assert_eq!(morep.ir_modes.len(), 1);
        assert!((morep.ir_modes[0].wavenumber_cm1 - 1635.42).abs() < 1e-2);

        let multi_gauss = "\
 Gaussian, Inc.
 Harmonic frequencies (cm**-1), IR intensities (KM/Mole)
 Frequencies --   1500.00   3500.00
 Harmonic frequencies (cm**-1), IR intensities (KM/Mole)
 Frequencies --   1635.42
 Normal termination of Gaussian 16.
";
        let mgrep = parse_quantum_output(multi_gauss).expect("multi-hessian gauss");
        assert_eq!(mgrep.ir_modes.len(), 1);
        assert!((mgrep.ir_modes[0].wavenumber_cm1 - 1635.42).abs() < 1e-2);
    }

    #[test]
    fn test_resolve_molecule_multiplicity_matches_prepared_export() {
        // D/T water (10 electrons): requested mult=2 must adjust to 1
        let mut dto = ChemMolecule::new();
        dto.add_atom(ChemAtom::new(1, 8));
        dto.add_atom(ChemAtom::new(2, 225));
        dto.add_atom(ChemAtom::new(3, 226));
        assert_eq!(resolve_molecule_multiplicity(&dto, 0, 2), 1);

        // Explicit-H CH3 radical (9 electrons): requested mult=1 must adjust to 2
        let mut ch3 = ChemMolecule::new();
        ch3.add_atom(ChemAtom::new(1, 6));
        ch3.add_atom(ChemAtom::new(2, 1));
        ch3.add_atom(ChemAtom::new(3, 1));
        ch3.add_atom(ChemAtom::new(4, 1));
        assert_eq!(resolve_molecule_multiplicity(&ch3, 0, 1), 2);
        // CH3+ cation (8 electrons): requested mult=1 stays 1
        assert_eq!(resolve_molecule_multiplicity(&ch3, 1, 1), 1);

        // Skeletal NH3 (7 + 3 implicit H = 10 electrons) and prepared NH3 both resolve to 1
        let mut nh3 = ChemMolecule::new();
        nh3.add_atom(ChemAtom::new(1, 7));
        assert_eq!(resolve_molecule_multiplicity(&nh3, 0, 1), 1);
        let prep_nh3 = prepare_molecule_for_quantum(&nh3, true, false);
        assert_eq!(resolve_molecule_multiplicity(&prep_nh3.molecule, 0, 1), 1);

        // Skeletal [CH3] radical (6 + 3 implicit H = 9 electrons) and its prepared explicit-H form
        let mut skel_ch3 = ChemMolecule::new();
        let mut c = ChemAtom::new(1, 6);
        c.explicit_num_hydrogens = Some(3);
        skel_ch3.add_atom(c);
        assert_eq!(resolve_molecule_multiplicity(&skel_ch3, 0, 1), 2);
        let prep_ch3 = prepare_molecule_for_quantum(&skel_ch3, true, false);
        assert_eq!(resolve_molecule_multiplicity(&prep_ch3.molecule, 0, 1), 2);
    }
}
