//! 1:1 Rust parity implementation of `CoreChemistryCommon.dll` (`26.8.0.6327`).
//! Every constant, table lookup, floating-point instruction order, and bitmask
//! is bound to verified disassembly of `CoreChemistryCommon.dll`
//! (SHA-256 `2127f1b9bfc2add67c6b4dac5bad5645d8a96868852c6ee396a08e127e429fcd`).

use std::collections::{BTreeMap, BTreeSet};

pub mod forcefield;
pub mod inorganic_polymer;
pub mod isomers;
pub mod iupac_name;
pub mod medchem;
pub mod nmr;
pub mod properties;
pub mod spectroscopy;
pub use forcefield::{
    add_explicit_hydrogens_3d, measure_angle_deg, measure_dihedral_deg, measure_distance_angstrom,
    optimize_geometry_3d, prepare_molecule_for_quantum, total_formal_charge, ExplicitHResult,
    ForceFieldReport,
};
pub use inorganic_polymer::{
    analyze_organometallic_complexes, compute_polymer_metrics, transition_metal_group,
    CopolymerTopology, MetalComplexReport, PolymerReport,
};
pub use isomers::{
    apply_electron_push_arrow, compute_microspecies_at_ph, detect_ionizable_sites,
    enumerate_resonance_structures, enumerate_stereoisomers, enumerate_tautomers,
    net_charge_at_ph, IonizableSite, MicrospeciesResult, ResonanceContributor,
};
pub use iupac_name::{is_fallback_chemical_name, molecule_to_name, NameDictionary, BUILTIN_NAMES};
pub use medchem::{
    compute_adducts, compute_medchem_report, detect_structural_alerts, simulate_hrms, AdductEntry,
    AlertSeverity, HrmsSimulation, IsotopePeak, MedChemReport, StructuralAlert,
};
pub use nmr::{predict_13c_nmr, predict_1h_nmr, NmrPeak, NmrPrediction};
pub use properties::{compute_analysis_report, estimate_chemical_properties, AnalysisReport, ChemicalProperties};
pub use spectroscopy::{
    absorbance_to_transmittance_pct, compare_ir_spectra, pick_ir_peaks, predict_2d_nmr,
    predict_ir_spectrum, predict_uv_vis, transmittance_pct_to_absorbance, IrBackend, IrBand,
    IrComparisonMetrics, IrLineShape, IrPeak, IrPrediction, IrRenderParams, IrSpectrumSource,
    IrYAxis, Nmr2dCrossPeak, Nmr2dKind, Nmr2dPrediction, RuleBasedIrBackend, UvVisPrediction,
};
#[cfg(feature = "ml-ir")]
pub use spectroscopy::MlIrModelHook;

pub use chiralcraft_tables::{
    cs_real_num_kundef, electron_mass_factor, ElementRecord, IsotopeRecord, PseudoAtomRecord,
    ShippedNickAtom, ShippedNickBond, ShippedNickname, CAN_BE_AROMATIC_JUMP_INDEX,
    CS_REAL_NUM_KUNDEF_BITS, DEFAULT_VALENCE_TABLE, ELECTRON_MASS_FACTOR_BITS, ELEMENTS, ISOTOPES,
    PSEUDO_ATOMS, ROUND_HALF_BITS, SHIPPED_NICKNAMES,
};

// ============================================================================
// 1. csRealNum (VA 0x1800b70d0, 0x1800b70e0, 0x180bd9370, 0x180484850)
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CsRealNum {
    pub val: f64,
    pub tolerance: f64,
}

impl CsRealNum {
    pub const fn new(val: f64, tolerance: f64) -> Self {
        Self { val, tolerance }
    }

    pub fn undefined() -> Self {
        Self {
            val: cs_real_num_kundef(),
            tolerance: 0.0,
        }
    }

    /// Matches `?IsDefined@csRealNum@@QEBA_NXZ` at VA `0x180484850`:
    /// returns `false` only on ordered equality (`comisd` ZF=1, PF=0) with `kUNDEF` (`3229572.43`).
    #[inline]
    pub fn is_defined(&self) -> bool {
        let u = cs_real_num_kundef();
        if self.val.is_nan() {
            true
        } else {
            self.val != u
        }
    }
}

// ============================================================================
// 2. csPeriodicTable & csElement (VA 0x18047dc90, 0x1800b7700, 0x1800b89d0, 0x18047eac0)
// ============================================================================

#[inline]
pub fn get_element(z: i32) -> Option<&'static ElementRecord> {
    if (1..=118).contains(&z) {
        Some(&ELEMENTS[(z - 1) as usize])
    } else {
        None
    }
}

pub fn get_element_by_symbol(sym: &str) -> Option<&'static ElementRecord> {
    ELEMENTS.iter().find(|e| e.symbol == sym)
}

pub fn get_pseudo_atom(z: i32) -> Option<&'static PseudoAtomRecord> {
    if (220..=245).contains(&z) {
        Some(&PSEUDO_ATOMS[(z - 220) as usize])
    } else {
        None
    }
}

pub fn get_pseudo_atom_by_symbol(sym: &str) -> Option<&'static PseudoAtomRecord> {
    PSEUDO_ATOMS.iter().find(|p| p.symbol == sym)
}

/// Returns the slice of `ISOTOPES` belonging to element `z` (`1..=118`).
pub fn get_element_isotopes(z: i32) -> &'static [IsotopeRecord] {
    if !(1..=118).contains(&z) {
        return &[];
    }
    let start = ISOTOPES.partition_point(|iso| iso.z < z);
    let end = ISOTOPES.partition_point(|iso| iso.z <= z);
    &ISOTOPES[start..end]
}

/// Matches `?GetIsotope@csElement@cs@@QEBAPEBVcsIsotope@2@H@Z` at VA `0x18047dc90`:
/// Walks the element's isotope records and returns the first record where
/// `floor(record.mass + 0.5)` converted via `cvttsd2si` (`as i32`) equals `mass_number`.
pub fn get_isotope(z: i32, mass_number: i32) -> Option<&'static IsotopeRecord> {
    let half = f64::from_bits(ROUND_HALF_BITS);
    for rec in get_element_isotopes(z) {
        let rounded = (rec.mass() + half).floor() as i32;
        if rounded == mass_number {
            return Some(rec);
        }
    }
    None
}

/// Matches `?GetExactMass@csElement@cs@@QEBA?AVcsRealNum@@XZ` at VA `0x1800b7700`:
/// - Empty isotope list -> returns `(atomic_weight, 0.0)`.
/// - Single isotope record -> returns `(rec[0].mass, 0.0)`.
/// - Multiple records -> starts with `rec[0]`; a later record replaces the candidate
///   only if `later.abundance > candidate.abundance` (strictly greater; ties keep first).
pub fn get_element_exact_mass(z: i32) -> CsRealNum {
    let Some(elem) = get_element(z) else {
        return CsRealNum::undefined();
    };
    let isos = get_element_isotopes(z);
    if isos.is_empty() {
        return CsRealNum::new(elem.atomic_weight(), 0.0);
    }
    let mut best = &isos[0];
    for iso in &isos[1..] {
        if iso.abundance() > best.abundance() {
            best = iso;
        }
    }
    if best.abundance() <= 0.0 {
        let aw = elem.atomic_weight();
        if aw > 0.0 {
            let mut closest = &isos[0];
            let mut best_diff = (closest.mass() - aw).abs();
            for iso in &isos[1..] {
                let diff = (iso.mass() - aw).abs();
                if diff < best_diff {
                    best_diff = diff;
                    closest = iso;
                }
            }
            return CsRealNum::new(closest.mass(), 0.0);
        }
        return CsRealNum::new(aw, 0.0);
    }
    CsRealNum::new(best.mass(), 0.0)
}

/// Matches `?CanInferImplicitHydrogen@csPeriodicTable@cs@@SA_NH@Z` at VA `0x1800b89d0`:
/// True iff `Z in {1, 6, 7, 8, 9, 14, 15, 16}` (`H, C, N, O, F, Si, P, S`).
#[inline]
pub fn can_infer_implicit_hydrogen(z: i32) -> bool {
    z == 1 || (6..=9).contains(&z) || (14..=16).contains(&z)
}

/// Matches `?DefaultValence@csPeriodicTable@cs@@SAHH@Z` at VA `0x18047eac0`:
/// Looks up `DEFAULT_VALENCE_TABLE[z]` for `1 <= z <= 103`, else `0`.
#[inline]
pub fn default_valence(z: i32) -> i32 {
    if (1..=103).contains(&z) {
        DEFAULT_VALENCE_TABLE[z as usize]
    } else {
        0
    }
}

/// Matches `0x180296340` -> `?GetIntendedValence@csPeriodicTable@cs@@SAHHH@Z` (`0x18047ea30`)
/// -> `csValenceList` round-up (`0x18047d420`):
/// - `128..=218` (`(z - 0x80) <= 0x5a`) -> `0`
/// - `220..=245` (`(z - 0xdc) <= 0x19`) -> `PSEUDO_ATOMS[z - 220].valence`
/// - `1..=118`:
///   - if `allowed_valences` is empty -> `0`
///   - if `required <= preferred_valence` -> `preferred_valence`
///   - else smallest `v in allowed_valences` with `v >= required`
///   - else `allowed_valences.last()` (max allowed valence)
pub fn get_intended_valence(z: i32, required: i32) -> i32 {
    if (128..=218).contains(&z) {
        return 0;
    }
    if (220..=245).contains(&z) {
        return PSEUDO_ATOMS[(z - 220) as usize].valence;
    }
    let Some(elem) = get_element(z) else {
        return 0;
    };
    if elem.allowed_valences.is_empty() {
        return 0;
    }
    if required <= elem.preferred_valence {
        return elem.preferred_valence;
    }
    for &v in elem.allowed_valences {
        if v >= required {
            return v;
        }
    }
    *elem.allowed_valences.last().unwrap()
}

// ============================================================================
// 3. csFormulaProperties (VA 0x18047a010, 0x180478d90, 0x180477aa0)
// ============================================================================

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnalyzedElementKey {
    pub z: i32,
    pub symbol: String,
    pub isotope: i32,
}

impl Ord for AnalyzedElementKey {
    /// Matches `std::less<AnalyzedElement>` inlined at `0x180479e90`–`0x180479ed8`:
    /// orders by symbol string (`record+0x38`) primary, `isotope` (`+0x14`) secondary.
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        if self.z == other.z && self.symbol == other.symbol {
            self.isotope.cmp(&other.isotope)
        } else {
            match self.symbol.cmp(&other.symbol) {
                std::cmp::Ordering::Equal => self.isotope.cmp(&other.isotope),
                ord => ord,
            }
        }
    }
}

impl PartialOrd for AnalyzedElementKey {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Debug, Clone)]
pub struct CsFormulaProperties {
    elements_map: BTreeMap<AnalyzedElementKey, f64>,
    other_nodes_map: BTreeMap<String, f64>,
    total_charge: f64,
    total_radical: f64,
    exact_mass_cache: Option<CsRealNum>,
    /// `this+0xb2`: isotope-fallback grouping flag byte.
    pub flag_b2: u8,
    /// `this+0xb4`: minimum numeral width (signed int32; `<= 0` omits unity `1`).
    pub min_numeral_width_b4: i32,
}

impl Default for CsFormulaProperties {
    fn default() -> Self {
        Self::new()
    }
}

impl CsFormulaProperties {
    pub fn new() -> Self {
        Self {
            elements_map: BTreeMap::new(),
            other_nodes_map: BTreeMap::new(),
            total_charge: 0.0,
            total_radical: 0.0,
            exact_mass_cache: None,
            flag_b2: 0,
            min_numeral_width_b4: 0,
        }
    }

    /// Matches `Invalidate` at VA `0x180478120` (vtable slot `+0x48`).
    #[inline]
    pub fn invalidate(&mut self) {
        self.exact_mass_cache = None;
    }

    /// Matches `Clear` at VA `0x1804780a0` (`file 0x4774a0`).
    pub fn clear(&mut self) {
        self.elements_map.clear();
        self.other_nodes_map.clear();
        self.total_charge = 0.0;
        self.total_radical = 0.0;
        self.invalidate();
    }

    #[inline]
    pub fn total_charge(&self) -> f64 {
        self.total_charge
    }

    #[inline]
    pub fn total_radical(&self) -> f64 {
        self.total_radical
    }

    /// Matches `?IncrementCharge@csFormulaProperties@cs@@UEAAXN@Z` at VA `0x180164660`.
    pub fn increment_charge(&mut self, delta: f64) {
        self.total_charge += delta;
        self.invalidate();
    }

    /// Matches `?IncrementRadical@csFormulaProperties@cs@@UEAAXN@Z` at VA `0x180164160`.
    pub fn increment_radical(&mut self, delta: f64) {
        self.total_radical += delta;
        self.invalidate();
    }

    /// Matches numeric `IncrementAtom` at file offset `0x477d10`.
    pub fn increment_atom(&mut self, z: i32, isotope: i32, count: f64) -> bool {
        let Some(elem) = get_element(z) else {
            return false;
        };
        let key = AnalyzedElementKey {
            z,
            symbol: elem.symbol.to_string(),
            isotope,
        };
        *self.elements_map.entry(key).or_insert(0.0) += count;
        self.invalidate();
        true
    }

    /// Matches string `IncrementAtom` at file offset `0x477fa0`.
    pub fn increment_other_node(&mut self, label: &str, count: f64) {
        *self.other_nodes_map.entry(label.to_string()).or_insert(0.0) += count;
        self.invalidate();
    }

    /// Matches `?AddFormula@csFormulaProperties@cs@@QEAAXAEBV12@N@Z` at VA `0x1804785d0`.
    pub fn add_formula(&mut self, other: &CsFormulaProperties, scale: f64) {
        for (k, &v) in &other.elements_map {
            *self.elements_map.entry(k.clone()).or_insert(0.0) += v * scale;
        }
        for (k, &v) in &other.other_nodes_map {
            *self.other_nodes_map.entry(k.clone()).or_insert(0.0) += v * scale;
        }
        self.increment_charge(other.total_charge * scale);
        self.increment_radical(other.total_radical * scale);
        self.invalidate();
    }

    /// Matches `?GetExactMass@csFormulaProperties@cs@@QEBAAEBVcsRealNum@@XZ` at VA `0x18047a010`.
    pub fn get_exact_mass(&mut self) -> CsRealNum {
        if let Some(cached) = self.exact_mass_cache {
            return cached;
        }
        let u = cs_real_num_kundef();
        let mut acc_val = 0.0_f64;
        let mut acc_tol = 0.0_f64;

        for (key, &c) in &self.elements_map {
            let selected = if key.isotope != 0 {
                if let Some(iso) = get_isotope(key.z, key.isotope) {
                    CsRealNum::new(iso.mass(), 0.0)
                } else {
                    get_element_exact_mass(key.z)
                }
            } else {
                get_element_exact_mass(key.z)
            };

            let m = selected.val;
            let t = selected.tolerance;

            let (p, tp) = if (!m.is_nan() && m == u) || (!c.is_nan() && c == u) {
                (u, 0.0)
            } else {
                // Exact instruction order at 0x18047a0e0-0x18047a0fc:
                // abs(m) * +0.0, then abs(c) * t, then sum tp, then p = m * c
                let term1 = f64::from_bits(m.to_bits() & 0x7fff_ffff_ffff_ffff) * 0.0;
                let term2 = f64::from_bits(c.to_bits() & 0x7fff_ffff_ffff_ffff) * t;
                let tp = term1 + term2;
                let p = m * c;
                (p, tp)
            };

            if (!acc_val.is_nan() && acc_val == u) || (!p.is_nan() && p == u) {
                acc_val = u;
                acc_tol = 0.0;
            } else {
                // Exact instruction order at 0x18047a121-0x18047a12f:
                acc_tol = tp + acc_tol;
                acc_val = acc_val + p;
            }
        }

        let result = if !acc_val.is_nan() && acc_val == u {
            CsRealNum::new(u, 0.0)
        } else {
            // Toggle sign bit of total_charge (`xorpd` with 0x8000000000000000)
            let neg_charge = f64::from_bits(self.total_charge.to_bits() ^ 0x8000_0000_0000_0000);
            let delta = neg_charge * electron_mass_factor();
            if !delta.is_nan() && delta == u {
                CsRealNum::new(u, 0.0)
            } else {
                CsRealNum::new(acc_val + delta, acc_tol + 0.0)
            }
        };

        self.exact_mass_cache = Some(result);
        result
    }

    /// Matches `GetFormula` at VA `0x180478d90` and count formatter at VA `0x180477aa0`:
    /// Hill system (C=6 first, H=1 second, then remaining elements in map order).
    pub fn get_formula(&self) -> String {
        let mut out = String::new();
        // Hill system: C then H only when carbon is present; otherwise all symbols alphabetical (HCl -> ClH).
        let has_c = self.has_carbon();

        // 1. Carbon (Z == 6)
        for (k, &cnt) in &self.elements_map {
            if k.z == 6 {
                Self::format_element_count(k, &mut out, cnt, self.min_numeral_width_b4, self.flag_b2);
            }
        }
        // 2. Hydrogen (Z == 1)
        for (k, &cnt) in &self.elements_map {
            if has_c && k.z == 1 {
                Self::format_element_count(k, &mut out, cnt, self.min_numeral_width_b4, self.flag_b2);
            }
        }
        // 3. All other elements (Z != 1 && Z != 6) in lexicographical symbol + isotope order
        for (k, &cnt) in &self.elements_map {
            if k.z != 6 && (k.z != 1 || !has_c) {
                Self::format_element_count(k, &mut out, cnt, self.min_numeral_width_b4, self.flag_b2);
            }
        }
        // 4. Other nodes map
        for (label, &cnt) in &self.other_nodes_map {
            if cnt > 0.0 {
                out.push_str(label);
                if cnt != 1.0 || self.min_numeral_width_b4 > 0 {
                    Self::append_formatted_number(&mut out, cnt, self.min_numeral_width_b4);
                }
            }
        }

        out
    }

    fn has_carbon(&self) -> bool {
        self.elements_map.iter().any(|(k, &cnt)| k.z == 6 && cnt > 0.0)
    }

    fn format_element_count(
        key: &AnalyzedElementKey,
        out: &mut String,
        count: f64,
        opt_width: i32,
        flag_b2: u8,
    ) {
        // 1. Non-positive or NaN count emits nothing (0x180477af3)
        if !(count > 0.0) {
            return;
        }

        let mut sym_to_emit = key.symbol.as_str();
        let mut isotope_prefix: Option<i32> = None;
        let mut needs_paren = false;

        // 6. Explicit isotope substitution (0x180477b10-0x180477b95)
        if key.isotope != 0 {
            if let Some(iso) = get_isotope(key.z, key.isotope) {
                if !iso.symbol.is_empty() {
                    sym_to_emit = iso.symbol;
                } else {
                    isotope_prefix = Some(key.isotope);
                    if flag_b2 == 0 {
                        if let Some(last_ch) = out.chars().last() {
                            if !last_ch.is_whitespace() && !matches!(last_ch, '(' | '[' | '{') {
                                needs_paren = true;
                            }
                        }
                    }
                }
            } else {
                isotope_prefix = Some(key.isotope);
                if flag_b2 == 0 {
                    if let Some(last_ch) = out.chars().last() {
                        if !last_ch.is_whitespace() && !matches!(last_ch, '(' | '[' | '{') {
                            needs_paren = true;
                        }
                    }
                }
            }
        }

        if needs_paren {
            out.push('(');
        }
        if let Some(mass_num) = isotope_prefix {
            out.push_str(&mass_num.to_string());
        }
        out.push_str(sym_to_emit);
        if needs_paren {
            out.push(')');
        }

        // 3. Unity omission when count == 1.0 and signed opt_width <= 0 (0x180477c08-0x180477c17)
        if count == 1.0 && opt_width <= 0 {
            return;
        }

        Self::append_formatted_number(out, count, opt_width);
    }

    /// Populates `CsFormulaProperties` directly from a `ChemMolecule`, adding explicit atoms,
    /// isotopes, formal charges, and inferred implicit hydrogens (`CcVal::compute`).
    pub fn from_molecule(mol: &ChemMolecule) -> Self {
        mol.compute_formula_properties()
    }

    /// Standard average molecular weight (IUPAC atomic weights, or explicit isotope mass where specified).
    pub fn get_molecular_weight(&self) -> f64 {
        let mut total = 0.0;
        for (k, &cnt) in &self.elements_map {
            if cnt <= 0.0 {
                continue;
            }
            let unit_mass = if k.isotope != 0 {
                get_isotope(k.z, k.isotope)
                    .map(|iso| iso.mass())
                    .unwrap_or_else(|| get_element(k.z).map(|el| el.atomic_weight()).unwrap_or(0.0))
            } else {
                get_element(k.z).map(|el| el.atomic_weight()).unwrap_or(0.0)
            };
            total += cnt * unit_mass;
        }
        total - self.total_charge * electron_mass_factor()
    }

    /// Mass-to-charge ratio (`m/z`): exact mass divided by `max(1, |net_charge|)`.
    pub fn get_m_over_z(&mut self) -> f64 {
        let q = self.total_charge.abs();
        let em = self.get_exact_mass().val;
        if q >= 1.0 {
            em / q
        } else {
            em
        }
    }

    /// Elemental analysis mass percentages ordered in Hill system order (`C`, `H`, remaining alphabetical).
    pub fn get_elemental_analysis(&self) -> Vec<(String, f64)> {
        let mw = self.get_molecular_weight();
        if mw <= 0.0 {
            return Vec::new();
        }
        let mut by_sym: BTreeMap<(u8, String), f64> = BTreeMap::new();
        let has_c = self.has_carbon();
        for (k, &cnt) in &self.elements_map {
            if cnt <= 0.0 {
                continue;
            }
            let unit_mass = if k.isotope != 0 {
                get_isotope(k.z, k.isotope)
                    .map(|iso| iso.mass())
                    .unwrap_or_else(|| get_element(k.z).map(|el| el.atomic_weight()).unwrap_or(0.0))
            } else {
                get_element(k.z).map(|el| el.atomic_weight()).unwrap_or(0.0)
            };
            let order_bucket = match k.z {
                6 => 0u8,
                1 if has_c => 1u8,
                _ => 2u8,
            };
            let sym = if k.isotope != 0 {
                get_isotope(k.z, k.isotope)
                    .filter(|iso| !iso.symbol.is_empty())
                    .map(|iso| iso.symbol.to_string())
                    .unwrap_or_else(|| k.symbol.clone())
            } else {
                k.symbol.clone()
            };
            *by_sym.entry((order_bucket, sym)).or_insert(0.0) += cnt * unit_mass;
        }
        by_sym
            .into_iter()
            .map(|((_, sym), mass)| (sym, (mass / mw) * 100.0))
            .collect()
    }

    /// Formats elemental analysis percentages matching ChiralCraft (`"C, 92.26; H, 7.74"`).
    pub fn format_elemental_analysis(&self) -> String {
        self.get_elemental_analysis()
            .into_iter()
            .map(|(sym, pct)| format!("{sym}, {pct:.2}"))
            .collect::<Vec<_>>()
            .join("; ")
    }

    fn append_formatted_number(out: &mut String, count: f64, opt_width: i32) {
        let trunc = count as i64;
        if (count - (trunc as f64)) == 0.0 && trunc >= 0 {
            let s = trunc.to_string();
            let min_w = opt_width.max(0) as usize;
            if s.len() < min_w {
                for _ in 0..(min_w - s.len()) {
                    out.push('0');
                }
            }
            out.push_str(&s);
        } else {
            let s = format!("{:.6}", count)
                .trim_end_matches('0')
                .trim_end_matches('.')
                .to_string();
            let min_w = opt_width.max(0) as usize;
            if s.len() < min_w {
                for _ in 0..(min_w - s.len()) {
                    out.push('0');
                }
            }
            out.push_str(&s);
        }
    }
}

// ============================================================================
// 4. Molecule Graph & ccVal Engine (VA 0x180200a50, 0x180201550, 0x1802021b0)
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BondDisplay {
    Solid,
    Dash,
    Hash,
    WedgedHashBegin,
    WedgedHashEnd,
    Bold,
    WedgeBegin,
    WedgeEnd,
    Wavy,
    HollowWedgeBegin,
    HollowWedgeEnd,
    Dative,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ChemAtom {
    pub id: u32,
    /// Atomic number (`1..=118`), pseudo-atom (`220..=245`), or `0` (query/unspecified).
    pub z: i32,
    pub isotope: i32,
    pub charge: i32,
    /// `0` = none, `1` = doublet/monoradical (1e), `2` = singlet (2e), `3` = triplet (2e),
    /// matching CoreChemistry `ccAtom+0x34` in `AnalyzeAtomsExpectedValence` (`0x180201a15`).
    pub radical: i32,
    /// Explicit valence override (`None` = unset, `Some(v)` = override `v`).
    pub valence_override: Option<i32>,
    /// CDXML `NumHydrogens` attribute when explicitly authored/perceived (`None` = unspecified).
    pub explicit_num_hydrogens: Option<i32>,
    pub is_query: bool,
    pub is_unspecified_label: bool,
    pub visible: bool,
    pub ignore_warnings: bool,
    pub label: Option<String>,
    pub x: f64,
    pub y: f64,
    pub z_coord: f64,
}

impl ChemAtom {
    pub fn new(id: u32, z: i32) -> Self {
        Self {
            id,
            z,
            isotope: 0,
            charge: 0,
            radical: 0,
            valence_override: None,
            explicit_num_hydrogens: None,
            is_query: false,
            is_unspecified_label: false,
            visible: true,
            ignore_warnings: false,
            label: None,
            x: 0.0,
            y: 0.0,
            z_coord: 0.0,
        }
    }

    /// Maps radical code (`+0x34`) as in `AnalyzeAtomsExpectedValence`: `1->1, 2->2, 3->2, else 0`.
    #[inline]
    pub fn radical_electrons(&self) -> i32 {
        match self.radical {
            1 => 1,
            2 | 3 => 2,
            _ => 0,
        }
    }

    /// Clamps charge (`+0x30`) as in `AnalyzeAtomsExpectedValence` (`> 0xffd -> 0`).
    #[inline]
    pub fn clamped_charge(&self) -> i32 {
        if self.charge.unsigned_abs() > 0xffd {
            0
        } else {
            self.charge
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct ChemBond {
    pub id: u32,
    pub begin_atom: usize,
    pub end_atom: usize,
    /// Bond order code (`1` = single, `2` = double, `3` = triple, `4` = quadruple,
    /// `6` = aromatic/delocalized, `5`/`7`/`8`/`9+` = dative/hydrogen/any/other).
    pub order: i32,
    pub display: BondDisplay,
    pub visible: bool,
    pub ignore_warnings: bool,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct ChemMolecule {
    pub atoms: Vec<ChemAtom>,
    pub bonds: Vec<ChemBond>,
    pub has_3d_coords: bool,
}

impl ChemMolecule {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_atom(&mut self, atom: ChemAtom) -> usize {
        let idx = self.atoms.len();
        self.atoms.push(atom);
        idx
    }

    pub fn add_bond(&mut self, id: u32, begin_atom: usize, end_atom: usize, order: i32, display: BondDisplay) -> usize {
        let idx = self.bonds.len();
        self.bonds.push(ChemBond {
            id,
            begin_atom,
            end_atom,
            order,
            display,
            visible: true,
            ignore_warnings: false,
        });
        idx
    }

    pub fn neighbors(&self, atom_idx: usize) -> Vec<(usize, usize)> {
        let n = self.atoms.len();
        let mut out = Vec::new();
        if atom_idx >= n {
            return out;
        }
        for (bi, b) in self.bonds.iter().enumerate() {
            if b.begin_atom >= n || b.end_atom >= n || b.begin_atom == b.end_atom {
                continue;
            }
            if b.begin_atom == atom_idx {
                out.push((b.end_atom, bi));
            } else if b.end_atom == atom_idx {
                out.push((b.begin_atom, bi));
            }
        }
        out
    }

    /// Computes molecular formula + exact mass using `ccVal` implicit hydrogens + `CsFormulaProperties`.
    pub fn compute_formula_properties(&self) -> CsFormulaProperties {
        let val = CcVal::compute(self);
        let mut fp = CsFormulaProperties::new();
        let mut total_charge = 0;
        let mut total_radical = 0;
        for (i, atom) in self.atoms.iter().enumerate() {
            total_charge += atom.clamped_charge();
            total_radical += atom.radical_electrons();
            if (1..=118).contains(&atom.z) {
                fp.increment_atom(atom.z, atom.isotope, 1.0);
            } else if atom.z == 225 {
                // Deuterium pseudo-atom -> H isotope 2
                fp.increment_atom(1, 2, 1.0);
            } else if atom.z == 226 {
                // Tritium pseudo-atom -> H isotope 3
                fp.increment_atom(1, 3, 1.0);
            }
            let imp_h = val.implicit_h(i);
            if imp_h > 0 {
                fp.increment_atom(1, 0, imp_h as f64);
            }
        }
        if total_charge != 0 {
            fp.increment_charge(total_charge as f64);
        }
        if total_radical != 0 {
            fp.increment_radical(total_radical as f64);
        }
        fp
    }
}

#[inline]
pub fn is_metal_or_metalloid(z: i32) -> bool {
    (3..=4).contains(&z)
        || (11..=13).contains(&z)
        || (19..=32).contains(&z)
        || (37..=51).contains(&z)
        || (55..=84).contains(&z)
        || (87..=118).contains(&z)
}

#[inline]
pub fn is_chalcogen_like(z: i32) -> bool {
    matches!(z, 8 | 16 | 34 | 52 | 84)
}

#[inline]
pub fn is_pnictogen_or_b(z: i32) -> bool {
    matches!(z, 5 | 7 | 15 | 33 | 51)
}

#[inline]
pub fn is_pnictogen(z: i32) -> bool {
    matches!(z, 7 | 15 | 33 | 51 | 83)
}

#[inline]
pub fn is_halogen(z: i32) -> bool {
    matches!(z, 9 | 17 | 35 | 53 | 85)
}

#[inline]
pub fn is_alkali(z: i32) -> bool {
    matches!(z, 3 | 11 | 19 | 37 | 55 | 87)
}

#[inline]
pub fn is_alkaline_earth(z: i32) -> bool {
    matches!(z, 4 | 12 | 20 | 38 | 56 | 88)
}

#[inline]
pub fn is_noble_gas(z: i32) -> bool {
    matches!(z, 2 | 10 | 18 | 36 | 54 | 86)
}

#[inline]
pub fn period_bucket(z: i32) -> i32 {
    if z <= 2 {
        0
    } else if z <= 10 {
        1
    } else if z <= 18 {
        2
    } else if z <= 36 {
        3
    } else if z <= 54 {
        4
    } else if z <= 88 {
        5
    } else if z <= 124 {
        6
    } else {
        -1
    }
}

/// Matches `0x180200db0` in `CoreChemistryCommon.dll`:
/// Validates whether `(z, eff_charge)` forms a supported main-group isoelectronic state.
pub fn is_valid_isoelectronic_state(z: i32, eff_charge: i32, req_base: i32) -> bool {
    if eff_charge == 0 {
        return true;
    }
    if !(1..=118).contains(&z) || eff_charge > 0xffd {
        return false;
    }
    if eff_charge > 0 {
        if is_halogen(z) && (eff_charge > 1 || req_base >= 3) {
            return false;
        }
    } else if is_alkali(z) || is_alkaline_earth(z) {
        return false;
    }
    let iso_z = z - eff_charge;
    if period_bucket(z) != period_bucket(iso_z) && !is_noble_gas(iso_z) {
        return false;
    }
    // Reject transition metals, lanthanides, and actinides
    !((21..=30).contains(&z)
        || (39..=48).contains(&z)
        || (57..=80).contains(&z)
        || (89..=118).contains(&z))
}

/// Matches `0x180201430` in `CoreChemistryCommon.dll`:
/// Detects bridging H or halogen (e.g. B-H-B in diborane or Al-Cl-Al).
fn is_bridging_h_or_halogen(mol: &ChemMolecule, atom_idx: usize) -> bool {
    let atom = &mol.atoms[atom_idx];
    if atom.clamped_charge() != 0 {
        return false;
    }
    let ovr_raw = atom.valence_override.map(|v| v + 1).unwrap_or(0);
    let ok_elem = (atom.z == 1 && ovr_raw < 3) || (is_halogen(atom.z) && ovr_raw == 2);
    if !ok_elem {
        return false;
    }
    let nbrs = mol.neighbors(atom_idx);
    if nbrs.len() != 2 {
        return false;
    }
    nbrs.iter().all(|&(nbr, _)| {
        let nz = mol.atoms[nbr].z;
        nz == 5 || is_metal_or_metalloid(nz)
    })
}

/// Matches `0x180201390` in `CoreChemistryCommon.dll`:
/// Returns true when atom has an aromatic bond and is not standard C/O/S (or is Si).
fn is_aromatic_non_standard_heteroatom(mol: &ChemMolecule, atom_idx: usize) -> bool {
    let z = mol.atoms[atom_idx].z;
    if matches!(z, 6 | 8 | 16) {
        return false;
    }
    mol.neighbors(atom_idx)
        .into_iter()
        .any(|(_, bi)| mol.bonds[bi].order == 6)
}

#[derive(Debug, Clone)]
pub struct CcVal {
    pub sbo: Vec<i32>,
    pub expected_valence: Vec<i32>,
    pub expected_valence_a_priori: Vec<i32>,
    pub implicit_h_counts: Vec<u8>,
    pub explicit_h_counts: Vec<u8>,
    pub explicit_dative_out: Vec<u8>,
    pub explicit_dative_in: Vec<u8>,
    pub total_dative_out: Vec<u8>,
    pub total_dative_in: Vec<u8>,
    pub indeterminate_valence: Vec<bool>,
}

impl CcVal {
    /// Runs `CountExplicitDativeBonds` (`0x180200950`), `ComputeSbo` (`0x180200a50`),
    /// `AnalyzeAtomsExpectedValence` (`0x180201550`), `ComputeHCount` (`0x1802021b0`),
    /// and `IdentifyTacitDativeBonds` (`0x1802029d0`) across all atoms in `mol`.
    pub fn compute(mol: &ChemMolecule) -> Self {
        let n = mol.atoms.len();
        let mut sbo = vec![0; n];
        let mut expected_valence = vec![0; n];
        let mut expected_valence_a_priori = vec![0; n];
        let mut implicit_h_counts = vec![0; n];
        let mut explicit_h_counts = vec![0; n];
        let mut explicit_dative_out = vec![0u8; n];
        let mut explicit_dative_in = vec![0u8; n];
        let mut total_dative_out = vec![0u8; n];
        let mut total_dative_in = vec![0u8; n];
        let mut indeterminate_valence = vec![false; n];

        // 0. CountExplicitDativeBonds (0x180200950)
        for b in &mol.bonds {
            if b.order == 5 {
                if b.begin_atom < n {
                    explicit_dative_out[b.begin_atom] = explicit_dative_out[b.begin_atom].saturating_add(1);
                    total_dative_out[b.begin_atom] = total_dative_out[b.begin_atom].saturating_add(1);
                }
                if b.end_atom < n {
                    explicit_dative_in[b.end_atom] = explicit_dative_in[b.end_atom].saturating_add(1);
                    total_dative_in[b.end_atom] = total_dative_in[b.end_atom].saturating_add(1);
                }
            }
        }

        // 1. ComputeSbo (0x180200a50)
        for i in 0..n {
            let mut sum = 0i32;
            let mut has_non_chalcogen_arom = false;
            let nbrs = mol.neighbors(i);
            for &(nbr, bi) in &nbrs {
                let ord = mol.bonds[bi].order;
                match ord {
                    1..=4 => sum += ord,
                    5 | 8 => sum += 1,
                    6 => {
                        sum += 1;
                        let nbr_iso_z = mol.atoms[nbr].z - mol.atoms[nbr].clamped_charge();
                        if !is_chalcogen_like(nbr_iso_z) {
                            has_non_chalcogen_arom = true;
                        }
                    }
                    _ => sum += 1,
                }
            }

            let atom = &mol.atoms[i];
            let iso_z = atom.z - atom.clamped_charge();
            let ovr_raw = atom.valence_override.map(|v| v.saturating_add(1)).unwrap_or(0);

            if has_non_chalcogen_arom {
                let is_explicit_nh = atom.explicit_num_hydrogens.map(|nh| nh >= 1).unwrap_or(false);
                if ovr_raw == sum + 1 {
                    if sum == 5
                        && nbrs
                            .iter()
                            .any(|&(_, bi)| (2..=4).contains(&mol.bonds[bi].order))
                    {
                        sum = 4;
                    }
                } else if is_explicit_nh && is_pnictogen_or_b(iso_z) && sum == 2 {
                    // Explicit pyrrole-like [nH]: two aromatic single bonds + 1 H (no extra Kekulé double bond)
                } else if (sum == 2 || sum == 4 || sum >= 6) && is_chalcogen_like(iso_z) {
                    if sum == 2 {
                        if iso_z != 8 && (ovr_raw == 5 || ovr_raw == 7) {
                            sum += 1;
                        }
                    } else if sum == 4 {
                        if iso_z != 8 && ovr_raw == 7 {
                            sum += 1;
                        }
                    } else {
                        sum += 1;
                    }
                } else if (sum == 3 || sum >= 5) && is_pnictogen_or_b(iso_z) {
                    if nbrs.iter().any(|&(nbr, _)| is_bridging_h_or_halogen(mol, nbr)) {
                        sum += 1;
                    } else if sum == 3 && iso_z != 7 && ovr_raw == 6 {
                        sum += 1;
                    }
                } else {
                    // Non-chalcogen with sum in {1, 2, 4} or non-pnictogen with sum >= 3: +1 Kekulé valence
                    sum += 1;
                }
            }
            sbo[i] = sum;
        }

        // 2. AnalyzeAtomsExpectedValence (0x180201550) & ComputeAtomsExpectedValence (0x180202150)
        for i in 0..n {
            let atom = &mol.atoms[i];
            let z = atom.z;
            let b1 = explicit_dative_out[i] as i32;
            let b2 = explicit_dative_in[i] as i32;
            let d_chg = b1 - b2;
            let ovr = atom.valence_override.unwrap_or(0).max(0);
            let req_base = sbo[i].max(ovr);
            let chg = atom.clamped_charge();
            let eff_chg = chg + d_chg;
            let iso_z = z - eff_chg;
            let rad = atom.radical_electrons();
            let in_pt = (1..=118).contains(&z);
            let is_metal = in_pt && is_metal_or_metalloid(z);

            let mut ev;
            if (128..=218).contains(&z) {
                if sbo[i] < iso_z && ovr > 0 {
                    indeterminate_valence[i] = true;
                }
                ev = req_base;
            } else if z <= 0 || atom.is_query {
                ev = req_base;
            } else {
                let mut use_intended_path = is_valid_isoelectronic_state(z, eff_chg, req_base);
                if use_intended_path && eff_chg != 0 && is_metal {
                    let ok_metal = if is_alkali(z) {
                        eff_chg == 1 && req_base == 0
                    } else if is_alkaline_earth(z) {
                        (eff_chg == 1 || eff_chg == 2) && (eff_chg + req_base == 2)
                    } else {
                        false
                    };
                    if !ok_metal {
                        use_intended_path = false;
                    }
                }

                if use_intended_path {
                    let required = req_base + rad;
                    let mut intended = if iso_z <= 0 {
                        0
                    } else {
                        let mut iv = get_intended_valence(iso_z, required);
                        if eff_chg != 0
                            && required != iv
                            && (iso_z % 2 == 0)
                            && is_noble_gas(iso_z)
                        {
                            iv = 0;
                        }
                        iv
                    };

                    // Element-specific special-case branches (0x180201a50..0x180201cb0)
                    if required > intended && in_pt {
                        if z == 5 && req_base > 3 {
                            if mol
                                .neighbors(i)
                                .into_iter()
                                .any(|(nbr, _)| is_bridging_h_or_halogen(mol, nbr))
                            {
                                intended = req_base;
                            }
                        } else if z == 13 && req_base == 4 {
                            if mol
                                .neighbors(i)
                                .into_iter()
                                .any(|(nbr, _)| is_metal_or_metalloid(mol.atoms[nbr].z))
                            {
                                intended = 4;
                            }
                        } else if is_bridging_h_or_halogen(mol, i) {
                            intended = 2;
                        } else if (z == 5 || is_metal) && (required - intended) == 1 {
                            if mol
                                .neighbors(i)
                                .into_iter()
                                .any(|(nbr, _)| is_bridging_h_or_halogen(mol, nbr))
                            {
                                intended += 1;
                            }
                        }
                    }

                    let diff = intended - rad;
                    if diff >= 0 {
                        ev = diff;
                    } else if atom.valence_override.is_some() {
                        ev = diff;
                    } else {
                        ev = 0;
                    }

                    // Track redundant/indeterminate valence override (0x180201daa..0x180201f55)
                    if ovr > 0 {
                        let sbo_intended = get_intended_valence(iso_z, sbo[i] + rad);
                        if intended == sbo_intended
                            && b1 == 0
                            && b2 == 0
                            && !is_metal
                            && !is_aromatic_non_standard_heteroatom(mol, i)
                        {
                            indeterminate_valence[i] = true;
                        }
                    }
                    ev = ev.max(req_base);
                } else {
                    // Fallback when charged/isoelectronic state is unsupported
                    let pb = period_bucket(z);
                    if pb > 2 && is_halogen(z) && eff_chg >= 2 && eff_chg <= req_base {
                        indeterminate_valence[i] = true;
                    }
                    ev = req_base;
                }
            }

            expected_valence[i] = ev;
            expected_valence_a_priori[i] = if atom.valence_override.is_some() {
                ovr
            } else {
                ev
            };
        }

        // 3. ComputeHCount (0x1802021b0)
        for i in 0..n {
            let atom = &mol.atoms[i];
            let mut exp_h = 0u8;
            for &(nbr, _) in &mol.neighbors(i) {
                let nz = mol.atoms[nbr].z;
                if nz == 1 || nz == 225 || nz == 226 {
                    exp_h = exp_h.saturating_add(1);
                }
            }
            let z = atom.z;
            let imp_h = if let Some(nh) = atom.explicit_num_hydrogens {
                nh.saturating_sub(i32::from(exp_h)).clamp(0, 255) as u8
            } else if (1..=118).contains(&z) || z == 222 || z == 225 || z == 226 {
                expected_valence[i].saturating_sub(sbo[i]).clamp(0, 255) as u8
            } else {
                0
            };
            explicit_h_counts[i] = exp_h;
            implicit_h_counts[i] = imp_h;
        }

        // 4. IdentifyTacitDativeBonds (0x1802029d0) for double-bonded hypervalent pnictogens/chalcogens
        for i in 0..n {
            let z = mol.atoms[i].z;
            let eligible = is_pnictogen_or_b(z)
                || is_chalcogen_like(z)
                || is_metal_or_metalloid(z)
                || matches!(z, 6 | 14);
            if !eligible {
                continue;
            }
            for &(nbr, bi) in &mol.neighbors(i) {
                if mol.bonds[bi].order != 2 {
                    continue;
                }
                let nz = mol.atoms[nbr].z;
                let nbr_val = (implicit_h_counts[nbr] as i32) + sbo[nbr];
                let tacit = (is_pnictogen(nz) && nbr_val >= 5) || (is_chalcogen_like(nz) && nbr_val >= 4);
                if tacit {
                    total_dative_out[nbr] = total_dative_out[nbr].saturating_add(1);
                    total_dative_in[i] = total_dative_in[i].saturating_add(1);
                }
            }
        }

        Self {
            sbo,
            expected_valence,
            expected_valence_a_priori,
            implicit_h_counts,
            explicit_h_counts,
            explicit_dative_out,
            explicit_dative_in,
            total_dative_out,
            total_dative_in,
            indeterminate_valence,
        }
    }

    #[inline]
    pub fn implicit_h(&self, atom_idx: usize) -> u8 {
        self.implicit_h_counts[atom_idx]
    }

    #[inline]
    pub fn explicit_h(&self, atom_idx: usize) -> u8 {
        self.explicit_h_counts[atom_idx]
    }

    #[inline]
    pub fn total_h(&self, atom_idx: usize) -> u8 {
        self.implicit_h_counts[atom_idx].saturating_add(self.explicit_h_counts[atom_idx])
    }
}

// ============================================================================
// 5. ccAromaticityInfo (VA 0x1801cf790, 0x1801cf030, 0x1801cc850)
// ============================================================================

/// Matches `ccAromaticityInfo::CanBeAromatic` at VA `0x1801cf790` (RVA `0x1cf7c8` 80-byte table):
/// Returns `true` iff `z in {5, 6, 7, 8, 14, 15, 16, 32, 33, 34, 51, 52, 83, 84}`
/// (`B, C, N, O, Si, P, S, Ge, As, Se, Sb, Te, Bi, Po`).
#[inline]
pub fn can_be_aromatic(z: i32) -> bool {
    if (5..=84).contains(&z) {
        CAN_BE_AROMATIC_JUMP_INDEX[(z - 5) as usize] == 0
    } else {
        false
    }
}

#[derive(Debug, Clone)]
pub struct CcAromaticityInfo {
    pub cyclically_alternating_bonds: BTreeSet<usize>,
    pub aromatic_atoms: BTreeSet<usize>,
    pub aromatic_bonds: BTreeSet<usize>,
    pub antiaromatic_bonds: BTreeSet<usize>,
}

impl CcAromaticityInfo {
    /// Atom pi-electron capacity (`0, 1, 2`, or `None` if ineligible) matching
    /// the 7-way element switch in `alternating_scan` (`0x1801c9850`).
    fn atom_pi_capacity(
        mol: &ChemMolecule,
        val: &CcVal,
        atom_idx: usize,
        active_bonds: &BTreeSet<usize>,
    ) -> Option<usize> {
        let atom = &mol.atoms[atom_idx];
        let z = atom.z;
        if !can_be_aromatic(z) {
            return None;
        }
        let chg = atom.clamped_charge();
        let rad = atom.radical_electrons();
        let nbrs = mol.neighbors(atom_idx);

        let mut in_ring_active = 0usize;
        let mut ring_dbl = 0usize;
        let mut ring_arom = 0usize;
        let mut exo_dbl_hetero = 0usize;
        let mut has_triple = false;

        for &(nbr, bi) in &nbrs {
            let ord = mol.bonds[bi].order;
            if ord == 3 {
                has_triple = true;
            }
            if active_bonds.contains(&bi) {
                in_ring_active += 1;
                if ord == 2 {
                    ring_dbl += 1;
                } else if ord == 6 {
                    ring_arom += 1;
                }
            } else if ord == 2 && matches!(mol.atoms[nbr].z, 7 | 8 | 16) {
                exo_dbl_hetero += 1;
            }
        }
        if in_ring_active < 2 || has_triple || rad != 0 {
            return None;
        }
        let ring_dbl_or_arom = ring_dbl + ring_arom;
        let total_deg = nbrs.len() + (val.implicit_h(atom_idx) as usize);

        match z {
            // Case 0: Boron (B=5)
            5 => {
                if chg == 0 && total_deg <= 3 && ring_dbl == 0 {
                    Some(0)
                } else if chg == -1 && ring_dbl_or_arom >= 1 {
                    Some(1)
                } else {
                    None
                }
            }
            // Case 1 & 4: Carbon, Silicon, Germanium (C=6, Si=14, Ge=32)
            6 | 14 | 32 => {
                if ring_dbl_or_arom >= 1 && chg == 0 && exo_dbl_hetero == 0 {
                    Some(1)
                } else if exo_dbl_hetero >= 1 && chg == 0 && ring_dbl == 0 {
                    Some(0)
                } else if chg == 1 && total_deg <= 3 && ring_dbl == 0 {
                    Some(0)
                } else if chg == -1 && total_deg <= 3 && ring_dbl == 0 {
                    Some(2)
                } else {
                    None
                }
            }
            // Case 2 & 5: Pnictogens (N=7, P=15, As=33, Sb=51, Bi=83)
            7 | 15 | 33 | 51 | 83 => {
                if exo_dbl_hetero != 0 {
                    None
                } else if chg == 1 && ring_dbl_or_arom >= 1 {
                    Some(1)
                } else if chg == 0 && ring_dbl >= 1 {
                    Some(1)
                } else if chg == 0 && ring_arom >= 1 {
                    if total_deg == 3 {
                        Some(2)
                    } else if total_deg <= 2 {
                        Some(1)
                    } else {
                        None
                    }
                } else if chg == 0 && ring_dbl_or_arom == 0 && total_deg <= 3 {
                    Some(2)
                } else {
                    None
                }
            }
            // Case 3: Chalcogens (O=8, S=16, Se=34, Te=52, Po=84)
            8 | 16 | 34 | 52 | 84 => {
                if chg == 1 && ring_dbl_or_arom >= 1 {
                    Some(1)
                } else if chg == 0 && ring_dbl == 0 && total_deg <= 2 {
                    Some(2)
                } else {
                    None
                }
            }
            _ => None,
        }
    }

    /// Perceives cyclic alternating-bond (Kekulé) systems gated by `can_be_aromatic(z)`
    /// with iterative pruning (`0x1801caf80`) and 4n+2 (aromatic) vs 4n (antiaromatic) split.
    pub fn perceive(mol: &ChemMolecule) -> Self {
        let mut info = Self {
            cyclically_alternating_bonds: BTreeSet::new(),
            aromatic_atoms: BTreeSet::new(),
            aromatic_bonds: BTreeSet::new(),
            antiaromatic_bonds: BTreeSet::new(),
        };

        let val = CcVal::compute(mol);
        let mut active_bonds: BTreeSet<usize> = (0..mol.bonds.len()).collect();

        // Iterative k-core / eligibility pruning matching 0x1801caf80
        loop {
            let mut removed = Vec::new();
            for &bi in &active_bonds {
                let b = &mol.bonds[bi];
                if Self::atom_pi_capacity(mol, &val, b.begin_atom, &active_bonds).is_none()
                    || Self::atom_pi_capacity(mol, &val, b.end_atom, &active_bonds).is_none()
                {
                    removed.push(bi);
                }
            }
            if removed.is_empty() {
                break;
            }
            for bi in removed {
                active_bonds.remove(&bi);
            }
        }

        if active_bonds.is_empty() {
            return info;
        }

        let cycles = find_simple_cycles_subset(mol, &active_bonds, 18);
        for (cycle_atoms, cycle_bonds) in cycles {
            let all_explicit_arom = cycle_bonds.iter().all(|&bi| mol.bonds[bi].order == 6);
            let has_pi_bond = cycle_bonds
                .iter()
                .any(|&bi| matches!(mol.bonds[bi].order, 2 | 6));
            let mut has_empty_orbital_acceptor = false;
            let mut pi_electrons = 0usize;
            let mut valid = true;

            for &ai in &cycle_atoms {
                if let Some(cap) = Self::atom_pi_capacity(mol, &val, ai, &active_bonds) {
                    if cap == 0 {
                        has_empty_orbital_acceptor = true;
                    }
                    pi_electrons += cap;
                } else {
                    valid = false;
                    break;
                }
            }
            if !valid || (!has_pi_bond && !has_empty_orbital_acceptor) {
                continue;
            }

            if all_explicit_arom || (pi_electrons >= 2 && pi_electrons % 2 == 0) {
                if pi_electrons >= 2 && (pi_electrons % 4) == 2 {
                    for &bi in &cycle_bonds {
                        info.cyclically_alternating_bonds.insert(bi);
                        info.aromatic_bonds.insert(bi);
                    }
                    for &ai in &cycle_atoms {
                        info.aromatic_atoms.insert(ai);
                    }
                } else if pi_electrons >= 4 && (pi_electrons % 4) == 0 {
                    for &bi in &cycle_bonds {
                        info.cyclically_alternating_bonds.insert(bi);
                        info.antiaromatic_bonds.insert(bi);
                    }
                }
            }
        }

        // Remove any bond from antiaromatic_bonds if it is already part of an aromatic 4n+2 system
        for bi in &info.aromatic_bonds {
            info.antiaromatic_bonds.remove(bi);
        }

        info
    }

    #[inline]
    pub fn is_atom_aromatic(&self, atom_idx: usize) -> bool {
        self.aromatic_atoms.contains(&atom_idx)
    }

    #[inline]
    pub fn is_bond_aromatic(&self, bond_idx: usize) -> bool {
        self.aromatic_bonds.contains(&bond_idx)
    }

    #[inline]
    pub fn is_bond_cyclically_alternating(&self, bond_idx: usize) -> bool {
        self.cyclically_alternating_bonds.contains(&bond_idx)
    }
}

fn find_simple_cycles_subset(
    mol: &ChemMolecule,
    allowed_bonds: &BTreeSet<usize>,
    max_len: usize,
) -> Vec<(Vec<usize>, Vec<usize>)> {
    let mut results = Vec::new();
    let mut seen_bond_sets = BTreeSet::new();
    let n = mol.atoms.len();
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for &bi in allowed_bonds {
        if let Some(b) = mol.bonds.get(bi) {
            if b.begin_atom < n && b.end_atom < n && b.begin_atom != b.end_atom {
                adj[b.begin_atom].push((b.end_atom, bi));
                adj[b.end_atom].push((b.begin_atom, bi));
            }
        }
    }

    const MAX_CYCLES: usize = 256;
    const MAX_STEPS: usize = 20_000;
    let mut steps = 0usize;

    for start in 0..n {
        if adj[start].len() < 2 || results.len() >= MAX_CYCLES || steps >= MAX_STEPS {
            continue;
        }
        let mut stack: Vec<(usize, Vec<usize>, Vec<usize>)> = vec![(start, vec![start], Vec::new())];
        while let Some((curr, path_atoms, path_bonds)) = stack.pop() {
            steps += 1;
            if steps >= MAX_STEPS || results.len() >= MAX_CYCLES {
                break;
            }
            if path_atoms.len() > max_len {
                continue;
            }
            for &(nbr, bi) in &adj[curr] {
                if path_bonds.last() == Some(&bi) {
                    continue;
                }
                if nbr == start && path_atoms.len() >= 3 {
                    let mut c_bonds = path_bonds.clone();
                    c_bonds.push(bi);
                    let mut sorted_bonds = c_bonds.clone();
                    sorted_bonds.sort_unstable();
                    if seen_bond_sets.insert(sorted_bonds) {
                        results.push((path_atoms.clone(), c_bonds));
                    }
                } else if nbr > start && path_atoms.len() < max_len && !path_atoms.contains(&nbr) {
                    let mut next_atoms = path_atoms.clone();
                    next_atoms.push(nbr);
                    let mut next_bonds = path_bonds.clone();
                    next_bonds.push(bi);
                    stack.push((nbr, next_atoms, next_bonds));
                }
            }
        }
    }
    results
}

/// Converts `order == 6` delocalized aromatic bonds into valid alternating single (`1`) / double (`2`)
/// Kekulé bonds (analogous to `CoreChemistryCommon::ccKekulize`), returning `true` if a valid matching exists.
pub fn kekulize_aromatic_bonds(mol: &mut ChemMolecule) -> bool {
    kekulize_aromatic_bonds_excluding(mol, None)
}

/// Converts `order == 6` delocalized aromatic bonds into valid alternating single (`1`) / double (`2`)
/// Kekulé bonds while preventing `forbidden_double_bond` from being assigned `order == 2`
/// (it stays in the aromatic adjacency graph so its endpoints retain normal double-bond requirements,
/// and ends up as `order == 1` in any matching).
pub fn kekulize_aromatic_bonds_excluding(
    mol: &mut ChemMolecule,
    forbidden_double_bond: Option<usize>,
) -> bool {
    let arom_edges: Vec<usize> = mol
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(bi, b)| (b.order == 6).then_some(bi))
        .collect();
    if arom_edges.is_empty() {
        return true;
    }

    let val = CcVal::compute(mol);
    let n = mol.atoms.len();
    let mut needs_double = vec![false; n];
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for &bi in &arom_edges {
        let b = &mol.bonds[bi];
        if b.begin_atom < n && b.end_atom < n && b.begin_atom != b.end_atom {
            adj[b.begin_atom].push((b.end_atom, bi));
            adj[b.end_atom].push((b.begin_atom, bi));
        }
    }

    for i in 0..n {
        if adj[i].is_empty() {
            continue;
        }
        let z = mol.atoms[i].z;
        let chg = mol.atoms[i].clamped_charge();
        let has_exocyclic_double = mol
            .neighbors(i)
            .into_iter()
            .any(|(_, bi)| matches!(mol.bonds[bi].order, 2 | 3 | 4));
        if has_exocyclic_double {
            continue;
        }
        let ext_sbo: i32 = mol
            .neighbors(i)
            .into_iter()
            .filter(|&(_, bi)| mol.bonds[bi].order != 6)
            .map(|(_, bi)| match mol.bonds[bi].order {
                1..=4 => mol.bonds[bi].order,
                _ => 1,
            })
            .sum();
        let total_non_arom_deg = ext_sbo + i32::from(val.implicit_h_counts[i]);
        let atom_needs_dbl = match z {
            6 | 14 | 32 => {
                // Carbanion [c-] / carbocation [c+] in Cp-/tropylium donates 2/0 e- without a ring double bond if total deg == 1 and chg != 0
                if chg != 0 {
                    false
                } else {
                    total_non_arom_deg <= 1 && adj[i].len() >= 2
                }
            }
            7 | 15 | 33 => {
                if chg == 1 {
                    // Pyridinium [n+] / quinolizinium [n+] needs 1 double bond when total non-arom deg <= 1 (or bridgehead deg 3 with 0 ext)
                    (adj[i].len() == 2 && total_non_arom_deg <= 1)
                        || (adj[i].len() == 3 && total_non_arom_deg == 0)
                } else if chg == 0 {
                    adj[i].len() == 2 && total_non_arom_deg == 0
                } else {
                    false
                }
            }
            8 | 16 | 34 => chg == 1 && adj[i].len() == 2 && total_non_arom_deg == 0,
            _ => false,
        };
        needs_double[i] = atom_needs_dbl;
    }

    let nodes: Vec<usize> = (0..n).filter(|&i| needs_double[i]).collect();
    let mut matched_double = vec![false; mol.bonds.len()];
    let mut covered = vec![false; n];
    let mut steps = 0usize;

    fn backtrack(
        pos: usize,
        nodes: &[usize],
        adj: &[Vec<(usize, usize)>],
        needs_double: &[bool],
        forbidden_double_bond: Option<usize>,
        covered: &mut [bool],
        matched_double: &mut [bool],
        steps: &mut usize,
    ) -> bool {
        *steps += 1;
        if *steps > 50_000 {
            return false;
        }
        let mut p = pos;
        while p < nodes.len() && covered[nodes[p]] {
            p += 1;
        }
        if p == nodes.len() {
            return true;
        }
        let u = nodes[p];
        for &(v, bi) in &adj[u] {
            if Some(bi) != forbidden_double_bond && needs_double[v] && !covered[v] {
                covered[u] = true;
                covered[v] = true;
                matched_double[bi] = true;
                if backtrack(
                    p + 1,
                    nodes,
                    adj,
                    needs_double,
                    forbidden_double_bond,
                    covered,
                    matched_double,
                    steps,
                ) {
                    return true;
                }
                matched_double[bi] = false;
                covered[u] = false;
                covered[v] = false;
            }
        }
        false
    }

    if !backtrack(
        0,
        &nodes,
        &adj,
        &needs_double,
        forbidden_double_bond,
        &mut covered,
        &mut matched_double,
        &mut steps,
    ) {
        return false;
    }
    for &bi in &arom_edges {
        mol.bonds[bi].order = if matched_double[bi] { 2 } else { 1 };
    }
    true
}

/// Converts perceived aromatic ring bonds (`CcAromaticityInfo`) to `order == 6` (analogous to `ccDekekulize`),
/// returning the number of converted bonds.
pub fn dekekulize_aromatic_bonds(mol: &mut ChemMolecule) -> usize {
    let val = CcVal::compute(mol);
    let arom = CcAromaticityInfo::perceive(mol);
    // Preserve pyrrole-like [nH]/[pH] hydrogen count before removing Kekulé bond orders
    for &ai in &arom.aromatic_atoms {
        if let Some(a) = mol.atoms.get_mut(ai) {
            if matches!(a.z, 7 | 15 | 33) && a.clamped_charge() == 0 && a.explicit_num_hydrogens.is_none() {
                let total_h = val.implicit_h(ai).saturating_add(val.explicit_h(ai));
                if total_h > 0 {
                    a.explicit_num_hydrogens = Some(i32::from(total_h));
                }
            }
        }
    }
    let mut count = 0usize;
    for &bi in &arom.aromatic_bonds {
        if let Some(b) = mol.bonds.get_mut(bi) {
            if b.order != 6 {
                b.order = 6;
                count += 1;
            }
        }
    }
    count
}

// ============================================================================
// 6. ccStereoModel_Tet, ccStereoModel_Dbd, and ccStereoCIP
//    (VA 0x18036f670, 0x180379e30, 0x18037bde0, 0x1803918e0, 0x180392420, 0x180397870)
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TetrahedralSubs {
    pub centers: [i32; 4],
    pub subs: [i32; 4],
    pub bonds: [i32; 4],
}

/// Matches `ccStereoModel_Tet::CalcTetrahedralSubs` at VA `0x18036f670`:
/// Fills `centers` with `atom_idx`, `subs` and `bonds` up to `degree` (at most 4),
/// padding unused slots with `-1`.
pub fn calc_tetrahedral_subs(mol: &ChemMolecule, atom_idx: usize) -> TetrahedralSubs {
    let nbrs = mol.neighbors(atom_idx);
    let mut subs = [-1i32; 4];
    let mut bonds = [-1i32; 4];
    let centers = [atom_idx as i32; 4];
    for (slot, &(nbr, bi)) in nbrs.iter().take(4).enumerate() {
        subs[slot] = nbr as i32;
        bonds[slot] = bi as i32;
    }
    TetrahedralSubs {
        centers,
        subs,
        bonds,
    }
}

/// Matches `ccStereoModel_Tet::AnalyzeIn3D` at VA `0x180379e30`.
/// Returns `Some(1)` or `Some(2)` for valid 3D tetrahedral parity, or `None` if degenerate/flat.
pub fn analyze_tetrahedral_in_3d(mol: &ChemMolecule, atom_idx: usize, invert: bool) -> Option<u8> {
    if !mol.has_3d_coords {
        return None;
    }
    let ca = mol.atoms.get(atom_idx)?;
    let nbrs = mol.neighbors(atom_idx);
    if nbrs.len() < 3 || nbrs.len() > 4 {
        return None;
    }
    let has_multiple_bond = nbrs
        .iter()
        .any(|&(_, bi)| matches!(mol.bonds[bi].order, 2 | 3 | 4 | 6));
    if ca.z == 6 && has_multiple_bond {
        return None;
    }
    if nbrs.len() == 3 && has_multiple_bond {
        let chg = ca.clamped_charge();
        let has_lone_pair = (matches!(ca.z, 16 | 34 | 52) && chg == 0)
            || (matches!(ca.z, 15 | 33 | 51) && chg == -1);
        let has_imp_h = CcVal::compute(mol).implicit_h(atom_idx) >= 1;
        if !has_lone_pair && !has_imp_h {
            return None;
        }
    }
    let subs = calc_tetrahedral_subs(mol, atom_idx);
    if subs.subs[2] == -1 {
        return None;
    }
    let c = &mol.atoms[atom_idx];
    let mut vecs = [[0.0_f64; 3]; 4];
    for i in 0..3 {
        let s = &mol.atoms[subs.subs[i] as usize];
        let mut v = [c.x - s.x, c.y - s.y, c.z_coord - s.z_coord];
        if v[0].abs() <= 1e-10 && v[1].abs() <= 1e-10 && v[2].abs() <= 1e-10 {
            return None;
        }
        let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if len > 1e-10 {
            v[0] /= len;
            v[1] /= len;
            v[2] /= len;
        }
        vecs[i] = v;
    }
    if subs.subs[3] != -1 {
        let s = &mol.atoms[subs.subs[3] as usize];
        let mut v = [c.x - s.x, c.y - s.y, c.z_coord - s.z_coord];
        let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if len <= 1e-10 {
            return None;
        }
        v[0] /= len;
        v[1] /= len;
        v[2] /= len;
        vecs[3] = v;
    } else {
        let mut v = [
            -(vecs[0][0] + vecs[1][0] + vecs[2][0]),
            -(vecs[0][1] + vecs[1][1] + vecs[2][1]),
            -(vecs[0][2] + vecs[1][2] + vecs[2][2]),
        ];
        let len_sq = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        // Threshold 0.04 at VA 0x180c399e8
        if len_sq < 0.04 {
            return None;
        }
        let len = len_sq.sqrt();
        v[0] /= len;
        v[1] /= len;
        v[2] /= len;
        vecs[3] = v;
    }

    // Signed volume determinant of (v0 - v3, v1 - v3, v2 - v3)
    let a = [
        vecs[0][0] - vecs[3][0],
        vecs[0][1] - vecs[3][1],
        vecs[0][2] - vecs[3][2],
    ];
    let b = [
        vecs[1][0] - vecs[3][0],
        vecs[1][1] - vecs[3][1],
        vecs[1][2] - vecs[3][2],
    ];
    let d = [
        vecs[2][0] - vecs[3][0],
        vecs[2][1] - vecs[3][1],
        vecs[2][2] - vecs[3][2],
    ];
    let det = a[0] * (b[1] * d[2] - b[2] * d[1])
        - a[1] * (b[0] * d[2] - b[2] * d[0])
        + a[2] * (b[0] * d[1] - b[1] * d[0]);
    if det.abs() <= 1e-6 {
        return None;
    }
    let mut parity = if det > 0.0 { 1u8 } else { 2u8 };
    if invert {
        parity = if parity == 1 { 2 } else { 1 };
    }
    Some(parity)
}

/// 2D Tetrahedral stereo analysis (`ccStereoModel_Tet::AnalyzeIn2D` at VA `0x180370200`):
/// Evaluates 2D coordinates `(x, y)` and wedge/hash bond displays (`WedgeBegin`/`WedgeEnd`,
/// `WedgedHashBegin`/`WedgedHashEnd`, `Hash`, `Bold`, `Wavy`) around `atom_idx`.
pub fn analyze_tetrahedral_in_2d(mol: &ChemMolecule, atom_idx: usize) -> Option<u8> {
    let ca = mol.atoms.get(atom_idx)?;
    let nbrs = mol.neighbors(atom_idx);
    if nbrs.len() < 3 || nbrs.len() > 4 {
        return None;
    }
    if ca.z == 6 && nbrs.iter().any(|&(_, bi)| mol.bonds[bi].order >= 2) {
        return None;
    }
    let subs = calc_tetrahedral_subs(mol, atom_idx);
    if subs.subs[2] == -1 {
        return None;
    }
    let c = &mol.atoms[atom_idx];
    let deg = if subs.subs[3] != -1 { 4 } else { 3 };
    let mut z_signs = [0.0_f64; 4];
    let mut has_stereo_bond = false;

    for slot in 0..deg {
        let bi = subs.bonds[slot] as usize;
        let b = &mol.bonds[bi];
        let at_begin = b.begin_atom == atom_idx;
        let z = match b.display {
            BondDisplay::Wavy => return None,
            BondDisplay::WedgeBegin | BondDisplay::HollowWedgeBegin => {
                if at_begin {
                    has_stereo_bond = true;
                    1.0
                } else {
                    0.0
                }
            }
            BondDisplay::WedgeEnd | BondDisplay::HollowWedgeEnd => {
                if !at_begin {
                    has_stereo_bond = true;
                    1.0
                } else {
                    0.0
                }
            }
            BondDisplay::WedgedHashBegin => {
                if at_begin {
                    has_stereo_bond = true;
                    -1.0
                } else {
                    0.0
                }
            }
            BondDisplay::WedgedHashEnd => {
                if !at_begin {
                    has_stereo_bond = true;
                    -1.0
                } else {
                    0.0
                }
            }
            BondDisplay::Hash => {
                has_stereo_bond = true;
                -1.0
            }
            BondDisplay::Bold => {
                has_stereo_bond = true;
                1.0
            }
            BondDisplay::Solid | BondDisplay::Dash | BondDisplay::Dative => 0.0,
        };
        z_signs[slot] = z;
    }

    if !has_stereo_bond {
        return None;
    }

    let mut pts = [[0.0_f64; 3]; 4];
    for slot in 0..deg {
        let s = &mol.atoms[subs.subs[slot] as usize];
        // Note: CDXML 2D coordinates have y increasing downward; use center - sub matching 3D (R=2, S=3)
        let dx = c.x - s.x;
        let dy = -(c.y - s.y);
        let len = (dx * dx + dy * dy).sqrt();
        if len <= 1e-10 {
            return None;
        }
        pts[slot] = [dx / len, dy / len, -z_signs[slot]];
    }
    if deg == 3 {
        // Implicit 4th substituent (hydrogen / lone pair) opposite the stereo bond (in c - s frame)
        pts[3] = [0.0, 0.0, z_signs[0] + z_signs[1] + z_signs[2]];
    }

    let a = [
        pts[0][0] - pts[3][0],
        pts[0][1] - pts[3][1],
        pts[0][2] - pts[3][2],
    ];
    let b = [
        pts[1][0] - pts[3][0],
        pts[1][1] - pts[3][1],
        pts[1][2] - pts[3][2],
    ];
    let d = [
        pts[2][0] - pts[3][0],
        pts[2][1] - pts[3][1],
        pts[2][2] - pts[3][2],
    ];
    let det = a[0] * (b[1] * d[2] - b[2] * d[1])
        - a[1] * (b[0] * d[2] - b[2] * d[0])
        + a[2] * (b[0] * d[1] - b[1] * d[0]);
    if det.abs() <= 1e-6 {
        return None;
    }
    Some(if det > 0.0 { 1 } else { 2 })
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DbdEndAnalysis {
    pub has_two_subs: bool,
    pub normal1: [f64; 3],
    pub normal2: [f64; 3],
    pub same_side_error: bool,
    pub swap_priority: bool,
}

/// Matches `ccStereoModel_Dbd::AnalyzeOneEnd` at VA `0x18037bde0`.
pub fn analyze_double_bond_one_end(
    mol: &ChemMolecule,
    db_atom_1: usize,
    db_atom_2: usize,
) -> Option<DbdEndAnalysis> {
    let other_nbrs: Vec<usize> = mol
        .neighbors(db_atom_2)
        .into_iter()
        .map(|(n, _)| n)
        .filter(|&n| n != db_atom_1)
        .take(2)
        .collect();
    if other_nbrs.is_empty() {
        return None;
    }

    let a1 = &mol.atoms[db_atom_1];
    let a2 = &mol.atoms[db_atom_2];
    let vec_from_a2 = |target: &ChemAtom| -> Option<[f64; 3]> {
        let v = [
            target.x - a2.x,
            -(target.y - a2.y),
            target.z_coord - a2.z_coord,
        ];
        let lsq = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        // Threshold 1e-10 at VA 0x180c39898
        if lsq < 1e-10 {
            return None;
        }
        let l = lsq.sqrt();
        Some([v[0] / l, v[1] / l, v[2] / l])
    };

    let v_bond = vec_from_a2(a1)?;
    let sub1 = vec_from_a2(&mol.atoms[other_nbrs[0]])?;
    let cross = |u: [f64; 3], v: [f64; 3]| -> [f64; 3] {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let dot = |u: [f64; 3], v: [f64; 3]| -> f64 { u[0] * v[0] + u[1] * v[1] + u[2] * v[2] };
    let norm = |u: [f64; 3]| -> [f64; 3] {
        let lsq = dot(u, u);
        // Threshold 0.001 at VA 0x180c39928
        if lsq < 0.001 {
            [0.0, 0.0, 0.0]
        } else {
            let l = lsq.sqrt();
            [u[0] / l, u[1] / l, u[2] / l]
        }
    };

    let c1 = norm(cross(v_bond, sub1));
    if c1 == [0.0, 0.0, 0.0] {
        return None;
    }

    if other_nbrs.len() == 1 {
        return Some(DbdEndAnalysis {
            has_two_subs: false,
            normal1: c1,
            normal2: [0.0, 0.0, 0.0],
            same_side_error: false,
            swap_priority: false,
        });
    }

    let sub2 = vec_from_a2(&mol.atoms[other_nbrs[1]])?;
    // Threshold 0.99 at VA 0x180c39c38
    if dot(sub1, sub2) > 0.99 {
        return None;
    }
    let c2 = norm(cross(v_bond, sub2));
    if c2 == [0.0, 0.0, 0.0] {
        return None;
    }

    let cross_dot = dot(c1, c2);
    // Threshold -0.02 at VA 0x180c3ab50
    let same_side_error = cross_dot > -0.02;
    let swap_priority = cross_dot > 0.0 && dot(v_bond, sub2) > dot(v_bond, sub1);

    Some(DbdEndAnalysis {
        has_two_subs: true,
        normal1: c1,
        normal2: c2,
        same_side_error,
        swap_priority,
    })
}

/// CIP rule levels byte-bound in `ccStereoCIP::GetDigraph` (`0x1803918e0`): `{2, 3, 4, 5}`.
pub const CIP_RULE_LEVELS: [u8; 4] = [2, 3, 4, 5];

/// Matches `ccStereoCIP::ComputeComparisonValue` at VA `0x18038ecd0`:
/// - Rule level `2` reads atom `+0x38` (16-bit isotope mass number).
/// - All other rule levels (`3, 4, 5`) read atom `+0x10` (32-bit atomic number `Z`).
#[inline]
pub fn cip_compute_comparison_value(atom: &ChemAtom, rule_level: u8) -> f64 {
    if rule_level == 2 {
        (atom.isotope as u16) as f64
    } else {
        atom.z as f64
    }
}

/// Matches `ccStereoCIP::ComputeAtomStereoCode` at VA `0x180392420`:
/// Maps `(parity, rule_level, inverted)` into stereo codes `{0, 1, 2, 3, 4, 5, 10, 11}`.
#[inline]
pub fn cip_compute_atom_stereo_code(parity: u8, rule_level: u8, inverted: bool, is_bond: bool) -> u8 {
    if is_bond {
        return match (parity, inverted) {
            (1, false) | (2, true) => 10, // Z / cis
            (2, false) | (1, true) => 11, // E / trans
            _ => 0,
        };
    }
    match parity {
        1 => {
            if rule_level == 5 {
                if inverted { 5 } else { 4 }
            } else if inverted {
                3 // S
            } else {
                2 // R
            }
        }
        2 => {
            if rule_level == 5 {
                if inverted { 4 } else { 5 }
            } else if inverted {
                2 // R
            } else {
                3 // S
            }
        }
        _ => 0,
    }
}

/// Matches `ccStereoCIP::AdjustStereoCodeForAtom` at VA `0x180397870`:
/// Post-maps stereo code based on enhanced stereo group type (`3 => {2->8, 3->9}`, `4 => {2->6, 3->7}`).
#[inline]
pub fn cip_adjust_stereo_code_for_atom(code: u8, group_type: u32) -> u8 {
    match (group_type, code) {
        (3, 2) => 8,
        (3, 3) => 9,
        (4, 2) => 6,
        (4, 3) => 7,
        _ => code,
    }
}

#[inline]
fn scaled_atomic_mass(mass: f64) -> i64 {
    if mass.is_finite() && mass > 0.0 {
        (mass * 1_000_000.0).round() as i64
    } else {
        0
    }
}

#[inline]
fn effective_cip_mass_scaled_for(z: i32, isotope: i32) -> i64 {
    let (eff_z, eff_iso) = if z == 225 {
        (1, if isotope != 0 { isotope } else { 2 })
    } else if z == 226 {
        (1, if isotope != 0 { isotope } else { 3 })
    } else {
        (z, isotope)
    };
    if eff_iso != 0 {
        let m = get_isotope(eff_z, eff_iso)
            .map(|iso| iso.mass())
            .unwrap_or(eff_iso as f64);
        scaled_atomic_mass(m)
    } else if let Some(elem) = get_element(eff_z) {
        scaled_atomic_mass(elem.atomic_weight())
    } else {
        0
    }
}

#[inline]
fn effective_cip_mass_scaled(atom: &ChemAtom) -> i64 {
    effective_cip_mass_scaled_for(atom.z, atom.isotope)
}

#[inline]
fn effective_cip_z(atom: &ChemAtom) -> i32 {
    if atom.z == 225 || atom.z == 226 {
        1
    } else {
        atom.z
    }
}

/// Hierarchical CIP ligand node used for breadth-first digraph comparison (Rules 1a, 1b, 2).
#[derive(Debug, Clone, PartialEq, Eq)]
struct CipNode {
    z: i32,
    mass_scaled: i64,
    children: Vec<CipNode>,
}

impl CipNode {
    fn spheres(&self) -> (Vec<Vec<Vec<i32>>>, Vec<Vec<Vec<i64>>>) {
        let mut z_spheres = vec![vec![vec![self.z]]];
        let mut mass_spheres = vec![vec![vec![self.mass_scaled]]];
        let mut frontier: Vec<&CipNode> = vec![self];
        while !frontier.is_empty() {
            let mut z_groups: Vec<Vec<i32>> = Vec::with_capacity(frontier.len());
            let mut mass_groups: Vec<Vec<i64>> = Vec::with_capacity(frontier.len());
            let mut next = Vec::new();
            for parent in &frontier {
                let zs: Vec<i32> = parent.children.iter().map(|ch| ch.z).collect();
                let ms: Vec<i64> = parent.children.iter().map(|ch| ch.mass_scaled).collect();
                z_groups.push(zs);
                mass_groups.push(ms);
                for ch in &parent.children {
                    next.push(ch);
                }
            }
            if next.is_empty() {
                break;
            }
            z_spheres.push(z_groups);
            mass_spheres.push(mass_groups);
            frontier = next;
        }
        (z_spheres, mass_spheres)
    }
}

impl Ord for CipNode {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let (az, amass) = self.spheres();
        let (bz, bmass) = other.spheres();
        match az.cmp(&bz) {
            std::cmp::Ordering::Equal => amass.cmp(&bmass),
            ord => ord,
        }
    }
}

impl PartialOrd for CipNode {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

fn build_cip_digraph(
    mol: &ChemMolecule,
    val: &CcVal,
    visited: &mut Vec<usize>,
    curr_atom: usize,
    incoming_bond_order: i32,
    max_depth: usize,
    budget: &mut usize,
) -> CipNode {
    let Some(a) = mol.atoms.get(curr_atom) else {
        return CipNode { z: 0, mass_scaled: 0, children: Vec::new() };
    };
    let z = effective_cip_z(a);
    let mass_scaled = effective_cip_mass_scaled(a);
    if max_depth == 0 || *budget == 0 || visited.contains(&curr_atom) {
        return CipNode {
            z,
            mass_scaled,
            children: Vec::new(),
        };
    }
    *budget -= 1;
    visited.push(curr_atom);
    let mut children: Vec<CipNode> = Vec::new();
    let parent = if visited.len() >= 2 {
        Some(visited[visited.len() - 2])
    } else {
        None
    };

    // CIP Rule 1a: duplicate (parent) leaf atoms for incoming multiple bond (A=B -> B carries duplicate (A))
    if incoming_bond_order > 1 {
        if let Some(p_idx) = parent {
            if let Some(pa) = mol.atoms.get(p_idx) {
                for _ in 1..incoming_bond_order {
                    children.push(CipNode {
                        z: effective_cip_z(pa),
                        mass_scaled: effective_cip_mass_scaled(pa),
                        children: Vec::new(),
                    });
                }
            }
        }
    }

    for (nbr, bi) in mol.neighbors(curr_atom) {
        if Some(nbr) == parent {
            continue;
        }
        let ord = match mol.bonds[bi].order {
            2 => 2,
            3 => 3,
            4 => 4,
            _ => 1,
        };
        if visited.contains(&nbr) {
            // CIP Rule 1b: ring-closure duplicate ghost atom with zero further bonds
            let na = &mol.atoms[nbr];
            for _ in 0..ord {
                children.push(CipNode {
                    z: effective_cip_z(na),
                    mass_scaled: effective_cip_mass_scaled(na),
                    children: Vec::new(),
                });
            }
        } else {
            children.push(build_cip_digraph(mol, val, visited, nbr, ord, max_depth - 1, budget));
            // CIP Rule 1a: duplicate atoms for multiple bonds
            let na = &mol.atoms[nbr];
            for _ in 1..ord {
                children.push(CipNode {
                    z: effective_cip_z(na),
                    mass_scaled: effective_cip_mass_scaled(na),
                    children: Vec::new(),
                });
            }
        }
    }
    let imp_h_mass = effective_cip_mass_scaled_for(1, 0);
    for _ in 0..val.implicit_h(curr_atom) {
        children.push(CipNode {
            z: 1,
            mass_scaled: imp_h_mass,
            children: Vec::new(),
        });
    }
    children.sort_by(|x, y| y.cmp(x));
    visited.pop();
    CipNode { z, mass_scaled, children }
}

fn build_ligand_digraph(
    mol: &ChemMolecule,
    val: &CcVal,
    center_atom: usize,
    sub_idx: i32,
    max_depth: usize,
) -> CipNode {
    if sub_idx < 0 || (sub_idx as usize) >= mol.atoms.len() {
        if val.implicit_h(center_atom) >= 1 {
            return CipNode {
                z: 1,
                mass_scaled: effective_cip_mass_scaled_for(1, 0),
                children: Vec::new(),
            };
        }
        return CipNode {
            z: 0,
            mass_scaled: 0,
            children: Vec::new(),
        };
    }
    let sub_u = sub_idx as usize;
    let has_arom6 = mol.bonds.iter().any(|b| b.order == 6);
    if has_arom6 {
        let mut kek = mol.clone();
        if kekulize_aromatic_bonds(&mut kek) {
            let kek_val = CcVal::compute(&kek);
            let inc_ord = kek
                .neighbors(center_atom)
                .into_iter()
                .find(|&(nb, _)| nb == sub_u)
                .map(|(_, bi)| match kek.bonds[bi].order { 2 => 2, 3 => 3, 4 => 4, _ => 1 })
                .unwrap_or(1);
            let mut visited = vec![center_atom];
            let mut budget = 4096usize;
            return build_cip_digraph(&kek, &kek_val, &mut visited, sub_u, inc_ord, max_depth, &mut budget);
        }
    }
    let inc_ord = mol
        .neighbors(center_atom)
        .into_iter()
        .find(|&(nb, _)| nb == sub_u)
        .map(|(_, bi)| match mol.bonds[bi].order { 2 => 2, 3 => 3, 4 => 4, _ => 1 })
        .unwrap_or(1);
    let mut visited = vec![center_atom];
    let mut budget = 4096usize;
    build_cip_digraph(mol, val, &mut visited, sub_u, inc_ord, max_depth, &mut budget)
}

/// Computes the CIP descriptor (`2` = R, `3` = S, `4` = r, `5` = s) for a tetrahedral stereocenter.
pub fn compute_tetrahedral_cip_code(mol: &ChemMolecule, atom_idx: usize) -> u8 {
    let val = CcVal::compute(mol);
    compute_tetrahedral_cip_code_with_val(mol, &val, atom_idx)
}

fn compute_tetrahedral_cip_code_with_val(mol: &ChemMolecule, val: &CcVal, atom_idx: usize) -> u8 {
    let parity = if mol.has_3d_coords {
        analyze_tetrahedral_in_3d(mol, atom_idx, false)
    } else {
        analyze_tetrahedral_in_2d(mol, atom_idx)
    };
    let Some(p) = parity else {
        return 0;
    };
    let subs = calc_tetrahedral_subs(mol, atom_idx);
    if subs.subs[2] == -1 {
        return 0;
    }

    let mut keys: Vec<CipNode> = Vec::with_capacity(4);
    for slot in 0..4 {
        keys.push(build_ligand_digraph(mol, val, atom_idx, subs.subs[slot], 16));
    }

    let mut order: Vec<usize> = (0..4).collect();
    order.sort_by(|&a, &b| keys[b].cmp(&keys[a]));
    let mut rule_level = 4u8;

    // CIP Rule 4/5: break constitutive+isotope ligand ties using embedded stereocenter descriptors (R > S, Z > E)
    let has_tie = (0..3).any(|i| keys[order[i]] == keys[order[i + 1]]);
    if has_tie {
        let sub_stereo_signature = |start_sub: i32| -> Vec<u8> {
            if start_sub < 0 {
                return Vec::new();
            }
            let start = start_sub as usize;
            let mut visited = BTreeSet::new();
            visited.insert(atom_idx);
            let mut q = std::collections::VecDeque::new();
            visited.insert(start);
            q.push_back(start);
            let mut sig = Vec::new();
            while let Some(cur) = q.pop_front() {
                let neighbors = mol.neighbors(cur);
                let is_non_self = neighbors.iter().filter(|&&(n, _)| n != atom_idx).count();
                if cur != start || is_non_self >= 2 {
                    // Check local parity/stereo on neighbor stereocenters
                    let code = if mol.has_3d_coords {
                        analyze_tetrahedral_in_3d(mol, cur, false)
                    } else {
                        analyze_tetrahedral_in_2d(mol, cur)
                    }
                    .unwrap_or(0);
                    if code != 0 {
                        // Rank direct neighbors without full recursion to avoid cycles
                        let cur_subs = calc_tetrahedral_subs(mol, cur);
                        if cur_subs.subs[2] != -1 {
                            let mut c_keys = Vec::with_capacity(4);
                            for cs in 0..4 {
                                c_keys.push(build_ligand_digraph(mol, val, cur, cur_subs.subs[cs], 6));
                            }
                            let mut c_ord: Vec<usize> = (0..4).collect();
                            c_ord.sort_by(|&a, &b| c_keys[b].cmp(&c_keys[a]));
                            if !(0..3).any(|i| c_keys[c_ord[i]] == c_keys[c_ord[i + 1]]) {
                                let mut inv = 0;
                                for i in 0..4 {
                                    for j in (i + 1)..4 {
                                        if c_ord[i] > c_ord[j] {
                                            inv += 1;
                                        }
                                    }
                                }
                                let c_code = cip_compute_atom_stereo_code(code, 4, (inv % 2) == 1, false);
                                // R (2) outranks S (3) -> higher score comes first
                                sig.push(if c_code == 2 { 2 } else if c_code == 3 { 1 } else { 0 });
                            }
                        }
                    }
                }
                for &(nb, _) in &neighbors {
                    if visited.insert(nb) {
                        q.push_back(nb);
                    }
                }
            }
            sig
        };

        let sigs: Vec<Vec<u8>> = (0..4).map(|slot| sub_stereo_signature(subs.subs[slot])).collect();
        order.sort_by(|&a, &b| keys[b].cmp(&keys[a]).then_with(|| sigs[b].cmp(&sigs[a])));
        for i in 0..3 {
            let (ia, ib) = (order[i], order[i + 1]);
            if keys[ia] == keys[ib] && sigs[ia] == sigs[ib] {
                return 0; // True symmetry -> non-stereogenic
            }
        }
        rule_level = 5; // Pseudoasymmetric center (r=4, s=5)
    }

    let mut inversions = 0;
    for i in 0..4 {
        for j in (i + 1)..4 {
            if order[i] > order[j] {
                inversions += 1;
            }
        }
    }
    let odd_perm = (inversions % 2) == 1;
    cip_compute_atom_stereo_code(p, rule_level, odd_perm, false)
}

/// Computes the CIP double-bond descriptor (`10` = Z/cis, `11` = E/trans, `0` = non-stereogenic)
/// for bond `bond_idx` using `analyze_double_bond_one_end` (`0x18037bde0`) + CIP ligand ranking.
pub fn compute_double_bond_cip_code(mol: &ChemMolecule, bond_idx: usize) -> u8 {
    let val = CcVal::compute(mol);
    compute_double_bond_cip_code_with_val(mol, &val, bond_idx)
}

fn bond_in_ring_up_to(mol: &ChemMolecule, bond_idx: usize, max_ring_size: usize) -> bool {
    if max_ring_size < 3 {
        return false;
    }
    let b = &mol.bonds[bond_idx];
    let start = b.begin_atom;
    let target = b.end_atom;
    if start == target {
        return true;
    }
    let max_edges = max_ring_size - 1;
    let mut dist = vec![usize::MAX; mol.atoms.len()];
    let mut queue = std::collections::VecDeque::new();
    dist[start] = 0;
    queue.push_back(start);
    while let Some(u) = queue.pop_front() {
        let d = dist[u];
        if d >= max_edges {
            continue;
        }
        for (v, bi) in mol.neighbors(u) {
            if bi == bond_idx {
                continue;
            }
            if v == target {
                return true;
            }
            if dist[v] == usize::MAX {
                dist[v] = d + 1;
                queue.push_back(v);
            }
        }
    }
    false
}

fn compute_double_bond_cip_code_with_val(mol: &ChemMolecule, val: &CcVal, bond_idx: usize) -> u8 {
    let b = &mol.bonds[bond_idx];
    if b.order != 2 || b.display == BondDisplay::Wavy {
        return 0;
    }
    if bond_in_ring_up_to(mol, bond_idx, 7) {
        return 0;
    }
    let a1 = b.begin_atom;
    let a2 = b.end_atom;
    let Some(end1) = analyze_double_bond_one_end(mol, a2, a1) else {
        return 0;
    };
    let Some(end2) = analyze_double_bond_one_end(mol, a1, a2) else {
        return 0;
    };
    if end1.same_side_error || end2.same_side_error {
        return 0;
    }

    let rank_end = |db_atom: usize, other_db: usize| -> Option<(usize, [f64; 3])> {
        let nbrs: Vec<usize> = mol
            .neighbors(db_atom)
            .into_iter()
            .map(|(n, _)| n)
            .filter(|&n| n != other_db)
            .take(2)
            .collect();
        if nbrs.is_empty() {
            return None;
        }
        let n0 = build_ligand_digraph(mol, val, db_atom, nbrs[0] as i32, 16);
        let n1 = if nbrs.len() == 2 {
            build_ligand_digraph(mol, val, db_atom, nbrs[1] as i32, 16)
        } else if val.implicit_h(db_atom) >= 1 {
            CipNode {
                z: 1,
                mass_scaled: effective_cip_mass_scaled_for(1, 0),
                children: Vec::new(),
            }
        } else {
            let db_a = &mol.atoms[db_atom];
            let chg = db_a.clamped_charge();
            let has_lone_pair = (matches!(db_a.z, 7 | 15 | 33) && chg <= 0)
                || (matches!(db_a.z, 8 | 16) && chg == 1);
            if has_lone_pair {
                CipNode {
                    z: 0,
                    mass_scaled: 0,
                    children: Vec::new(),
                }
            } else {
                return None;
            }
        };
        let high_idx = match n0.cmp(&n1) {
            std::cmp::Ordering::Greater => 0,
            std::cmp::Ordering::Less => 1,
            std::cmp::Ordering::Equal => return None,
        };
        if high_idx == 1 && nbrs.len() == 1 {
            // Implicit H outranked the explicit substituent (e.g. explicit 1H vs implicit natural H)
            let exp_atom = &mol.atoms[nbrs[0]];
            let c = &mol.atoms[db_atom];
            let o = &mol.atoms[other_db];
            let v_bond = [o.x - c.x, -(o.y - c.y), o.z_coord - c.z_coord];
            let v_sub = [exp_atom.x - c.x, -(exp_atom.y - c.y), exp_atom.z_coord - c.z_coord];
            let cross = [
                -(v_bond[1] * v_sub[2] - v_bond[2] * v_sub[1]),
                -(v_bond[2] * v_sub[0] - v_bond[0] * v_sub[2]),
                -(v_bond[0] * v_sub[1] - v_bond[1] * v_sub[0]),
            ];
            return Some((nbrs[0], cross));
        }
        let high_atom = &mol.atoms[nbrs[high_idx]];
        let c = &mol.atoms[db_atom];
        let o = &mol.atoms[other_db];
        let v_bond = [o.x - c.x, -(o.y - c.y), o.z_coord - c.z_coord];
        let v_sub = [high_atom.x - c.x, -(high_atom.y - c.y), high_atom.z_coord - c.z_coord];
        let cross = [
            v_bond[1] * v_sub[2] - v_bond[2] * v_sub[1],
            v_bond[2] * v_sub[0] - v_bond[0] * v_sub[2],
            v_bond[0] * v_sub[1] - v_bond[1] * v_sub[0],
        ];
        Some((nbrs[high_idx], cross))
    };

    let Some((_, cross1)) = rank_end(a1, a2) else {
        return 0;
    };
    let Some((_, cross2)) = rank_end(a2, a1) else {
        return 0;
    };
    // Because v_bond(a1->a2) == -v_bond(a2->a1), substituents on the SAME side of the double bond
    // produce OPPOSITE cross-product normals (dot < 0 => cis/Z = 10), and substituents on OPPOSITE
    // sides produce PARALLEL cross-product normals (dot > 0 => trans/E = 11).
    let d = cross1[0] * cross2[0] + cross1[1] * cross2[1] + cross1[2] * cross2[2];
    if d.abs() <= 1e-9 {
        return 0;
    }
    if d < 0.0 {
        cip_compute_atom_stereo_code(1, 4, false, true) // 10 = Z / cis
    } else {
        cip_compute_atom_stereo_code(2, 4, false, true) // 11 = E / trans
    }
}

/// Computes the axial chirality descriptor (`Some('P')` -> CDXML `AS="+"`,
/// `Some('M')` -> CDXML `AS="-"`) for an allene central atom (`=C=`).
/// Returns `None` if `center_idx` is not a substituted stereogenic allene or lacks 3D/wedge info.
pub fn compute_axial_allene_cip(mol: &ChemMolecule, center_idx: usize) -> Option<char> {
    let center = mol.atoms.get(center_idx)?;
    if center.z != 6 {
        return None;
    }
    let c_nbrs = mol.neighbors(center_idx);
    if c_nbrs.len() != 2 {
        return None;
    }
    if mol.bonds[c_nbrs[0].1].order != 2 || mol.bonds[c_nbrs[1].1].order != 2 {
        return None;
    }
    let end_a = c_nbrs[0].0;
    let end_b = c_nbrs[1].0;
    if end_a == end_b || mol.atoms[end_a].z != 6 || mol.atoms[end_b].z != 6 {
        return None;
    }

    let val = CcVal::compute(mol);
    let end_info = |end: usize| -> Option<(Option<(usize, usize)>, Option<(usize, usize)>, bool)> {
        let subs: Vec<(usize, usize)> = mol
            .neighbors(end)
            .into_iter()
            .filter(|&(n, _)| n != center_idx)
            .collect();
        if subs.is_empty() || subs.len() > 2 {
            return None;
        }
        if subs.iter().any(|&(_, bi)| mol.bonds[bi].display == BondDisplay::Wavy) {
            return None;
        }
        let n0 = build_ligand_digraph(mol, &val, end, subs[0].0 as i32, 16);
        let n1 = if subs.len() == 2 {
            build_ligand_digraph(mol, &val, end, subs[1].0 as i32, 16)
        } else if val.implicit_h(end) == 1 {
            build_ligand_digraph(mol, &val, end, -1, 16)
        } else {
            return None;
        };
        let sub1 = subs.get(1).copied();
        match n0.cmp(&n1) {
            std::cmp::Ordering::Greater => Some((Some(subs[0]), sub1, false)),
            std::cmp::Ordering::Less => Some((sub1, Some(subs[0]), false)),
            std::cmp::Ordering::Equal => None,
        }
    };

    let (a_high, a_low, _) = end_info(end_a)?;
    let (b_high, b_low, _) = end_info(end_b)?;

    let bond_z_at_end = |end: usize, bi: usize| -> f64 {
        let b = &mol.bonds[bi];
        let at_begin = b.begin_atom == end;
        match b.display {
            BondDisplay::WedgeBegin | BondDisplay::HollowWedgeBegin => {
                if at_begin { 1.0 } else { 0.0 }
            }
            BondDisplay::WedgeEnd | BondDisplay::HollowWedgeEnd => {
                if !at_begin { 1.0 } else { 0.0 }
            }
            BondDisplay::WedgedHashBegin => {
                if at_begin { -1.0 } else { 0.0 }
            }
            BondDisplay::WedgedHashEnd => {
                if !at_begin { -1.0 } else { 0.0 }
            }
            BondDisplay::Hash => -1.0,
            BondDisplay::Bold => 1.0,
            _ => 0.0,
        }
    };

    let mut has_stereo = false;
    let mut sub_vec = |end: usize, sub: Option<(usize, usize)>, fallback_other: Option<(usize, usize)>| -> Option<[f64; 3]> {
        let e = &mol.atoms[end];
        if let Some((nbr, bi)) = sub {
            let s = &mol.atoms[nbr];
            if mol.has_3d_coords {
                has_stereo = true;
                let dx = s.x - e.x;
                let dy = s.y - e.y;
                let dz = s.z_coord - e.z_coord;
                let len3 = (dx * dx + dy * dy + dz * dz).sqrt();
                if len3 <= 1e-10 {
                    return None;
                }
                Some([dx / len3, dy / len3, dz / len3])
            } else {
                let dx = s.x - e.x;
                let dy = -(s.y - e.y);
                let len_xy = (dx * dx + dy * dy).sqrt();
                if len_xy <= 1e-10 {
                    return None;
                }
                let bz = bond_z_at_end(end, bi);
                if bz.abs() > 0.0 {
                    has_stereo = true;
                }
                Some([dx / len_xy, dy / len_xy, bz])
            }
        } else {
            let (nbr, bi) = fallback_other?;
            let s = &mol.atoms[nbr];
            if mol.has_3d_coords {
                let dx = s.x - e.x;
                let dy = s.y - e.y;
                let dz = s.z_coord - e.z_coord;
                let len3 = (dx * dx + dy * dy + dz * dz).sqrt();
                if len3 <= 1e-10 {
                    return None;
                }
                Some([-dx / len3, -dy / len3, -dz / len3])
            } else {
                let dx = s.x - e.x;
                let dy = -(s.y - e.y);
                let len_xy = (dx * dx + dy * dy).sqrt();
                if len_xy <= 1e-10 {
                    return None;
                }
                let bz = bond_z_at_end(end, bi);
                Some([-dx / len_xy, -dy / len_xy, -bz])
            }
        }
    };

    let va_h = sub_vec(end_a, a_high, a_low)?;
    let va_l = sub_vec(end_a, a_low, a_high)?;
    let vb_h = sub_vec(end_b, b_high, b_low)?;
    let vb_l = sub_vec(end_b, b_low, b_high)?;
    if !has_stereo {
        return None;
    }

    let ea = &mol.atoms[end_a];
    let eb = &mol.atoms[end_b];
    let u = if mol.has_3d_coords {
        [eb.x - ea.x, eb.y - ea.y, eb.z_coord - ea.z_coord]
    } else {
        [eb.x - ea.x, -(eb.y - ea.y), 0.0]
    };
    let u_len = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    if u_len <= 1e-10 {
        return None;
    }
    let u = [u[0] / u_len, u[1] / u_len, u[2] / u_len];

    let da = [va_h[0] - va_l[0], va_h[1] - va_l[1], va_h[2] - va_l[2]];
    let db = [vb_h[0] - vb_l[0], vb_h[1] - vb_l[1], vb_h[2] - vb_l[2]];
    let cross = [
        da[1] * db[2] - da[2] * db[1],
        da[2] * db[0] - da[0] * db[2],
        da[0] * db[1] - da[1] * db[0],
    ];
    let det = cross[0] * u[0] + cross[1] * u[1] + cross[2] * u[2];
    if det.abs() <= 1e-6 {
        None
    } else if det > 0.0 {
        Some('P')
    } else {
        Some('M')
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StereochemistryReport {
    pub atom_stereo: BTreeMap<usize, u8>,
    pub bond_stereo: BTreeMap<usize, u8>,
}

/// Runs full tetrahedral + double-bond CIP perception across `mol`.
pub fn perceive_stereochemistry(mol: &ChemMolecule) -> StereochemistryReport {
    let val = CcVal::compute(mol);
    let mut rep = StereochemistryReport::default();
    for ai in 0..mol.atoms.len() {
        let code = compute_tetrahedral_cip_code_with_val(mol, &val, ai);
        if code != 0 {
            rep.atom_stereo.insert(ai, code);
        }
    }
    for bi in 0..mol.bonds.len() {
        let code = compute_double_bond_cip_code_with_val(mol, &val, bi);
        if code != 0 {
            rep.bond_stereo.insert(bi, code);
        }
    }
    rep
}

// ============================================================================
// 7. ccReaction (VA 0x1802ac270, 0x1802b02b0, 0x1802b0550, 0x1802af700, 0x1802b2740)
// ============================================================================

/// Matches `ccReaction::CenterTypeDenotesChange` at VA `0x1802ac270`:
/// `if (type > 7) return true; else return ((0xd1 >> type) & 1) == 0;`
/// Returns `true` for `{1, 2, 3, 5} U (8..)`, `false` for `{0, 4, 6, 7}`.
#[inline]
pub fn center_type_denotes_change(center_type: u32) -> bool {
    if center_type > 7 {
        true
    } else {
        ((0xd1u8 >> center_type) & 1) == 0
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct AtomMapKey {
    pub mol_slot: usize,
    pub atom_idx: usize,
}

#[derive(Debug, Clone)]
pub struct ReactionCenterSlot {
    pub atom_bits: BTreeSet<usize>,
    pub bond_bits: BTreeSet<usize>,
    pub center_types: Vec<u32>,
    pub atom_center_types: Vec<u32>,
    pub bond_center_types: Vec<u32>,
}

impl ReactionCenterSlot {
    pub fn new(num_items: usize) -> Self {
        Self {
            atom_bits: BTreeSet::new(),
            bond_bits: BTreeSet::new(),
            center_types: vec![0; num_items],
            atom_center_types: vec![0; num_items],
            bond_center_types: vec![0; num_items],
        }
    }
}

#[derive(Debug, Clone)]
pub struct ReactionStep {
    pub reactant: ChemMolecule,
    pub product: ChemMolecule,
    /// Atom-atom map: reactant atom_idx -> product atom_idx
    pub atom_map: BTreeMap<usize, usize>,
    /// Bond-bond map: reactant bond_idx -> product bond_idx
    pub bond_map: BTreeMap<usize, usize>,
}

#[derive(Debug, Clone)]
pub struct CcReaction {
    pub steps: Vec<ReactionStep>,
    pub symmetric_atom_map: BTreeMap<AtomMapKey, AtomMapKey>,
    pub reaction_center_origin: u8,
    pub center_count_word: u16,
    pub centers_perceived: bool,
    pub records: Vec<(ReactionCenterSlot, ReactionCenterSlot)>,
}

impl Default for CcReaction {
    fn default() -> Self {
        Self::new()
    }
}

impl CcReaction {
    pub fn new() -> Self {
        Self {
            steps: Vec::new(),
            symmetric_atom_map: BTreeMap::new(),
            reaction_center_origin: 0,
            center_count_word: 0x4e, // Default 78 at VA 0x1802b02b0
            centers_perceived: false,
            records: Vec::new(),
        }
    }

    /// Matches `AddSingleAtomMapping` (`0x1802ab320`): symmetric insertion into `[this+0x60]`.
    pub fn add_single_atom_mapping(&mut self, a: AtomMapKey, b: AtomMapKey) {
        self.symmetric_atom_map.insert(a, b);
        self.symmetric_atom_map.insert(b, a);
        self.centers_perceived = false;
    }

    /// Matches `RemoveSingleAtomMapping` (`0x1802ab3a0`).
    pub fn remove_single_atom_mapping(&mut self, a: AtomMapKey) {
        if let Some(b) = self.symmetric_atom_map.remove(&a) {
            self.symmetric_atom_map.remove(&b);
        }
        self.centers_perceived = false;
    }

    /// Matches `ClearAaMap` (`0x1802ac800`).
    pub fn clear_aa_map(&mut self) {
        self.symmetric_atom_map.clear();
        self.records.clear();
        self.centers_perceived = false;
    }

    /// Matches `CreateReactionCentersFromScratch` (`0x1802b0550`):
    /// - Phase A (bond-map loop `0x2b062b..0x2b0954`): compares mapped bond order -> sets `bond_bits` and writes center type `3`.
    /// - Phase B (atom-map loop `0x2b0a84..0x2b0d63`): compares mapped atom `charge`, `radical`, `z`, `isotope` -> sets `atom_bits` and writes center type `2`.
    /// - Phase C (`0x2b1b20`): writes center type `7` for unmapped atoms.
    pub fn create_reaction_centers_from_scratch(&mut self) {
        self.records.clear();
        for step in &self.steps {
            let mut slot_a = ReactionCenterSlot::new(step.reactant.atoms.len().max(step.reactant.bonds.len()));
            let mut slot_b = ReactionCenterSlot::new(step.product.atoms.len().max(step.product.bonds.len()));

            // Phase A: bond-map loop -> center type 3
            for (&rb, &pb) in &step.bond_map {
                let (Some(b_a), Some(b_b)) = (step.reactant.bonds.get(rb), step.product.bonds.get(pb)) else {
                    continue;
                };
                if b_a.order != b_b.order {
                    slot_a.bond_bits.insert(rb);
                    slot_b.bond_bits.insert(pb);
                    if rb < slot_a.bond_center_types.len() {
                        slot_a.bond_center_types[rb] = 3;
                        slot_a.center_types[rb] = 3;
                    }
                    if pb < slot_b.bond_center_types.len() {
                        slot_b.bond_center_types[pb] = 3;
                        slot_b.center_types[pb] = 3;
                    }
                }
            }

            // Phase B: atom-map loop -> center type 2
            for (&ra, &pa) in &step.atom_map {
                let (Some(a_a), Some(a_b)) = (step.reactant.atoms.get(ra), step.product.atoms.get(pa)) else {
                    continue;
                };
                if a_a.charge != a_b.charge
                    || a_a.radical != a_b.radical
                    || a_a.z != a_b.z
                    || a_a.isotope != a_b.isotope
                {
                    slot_a.atom_bits.insert(ra);
                    slot_b.atom_bits.insert(pa);
                    if ra < slot_a.atom_center_types.len() {
                        slot_a.atom_center_types[ra] = 2;
                        if slot_a.center_types[ra] == 0 {
                            slot_a.center_types[ra] = 2;
                        }
                    }
                    if pa < slot_b.atom_center_types.len() {
                        slot_b.atom_center_types[pa] = 2;
                        if slot_b.center_types[pa] == 0 {
                            slot_b.center_types[pa] = 2;
                        }
                    }
                }
            }

            // Phase C: unmapped atoms -> center type 7; formed/broken unmapped bonds between mapped endpoints -> center type 1
            for ra in 0..step.reactant.atoms.len() {
                if !step.atom_map.contains_key(&ra) && ra < slot_a.atom_center_types.len() {
                    slot_a.atom_center_types[ra] = 7;
                    if slot_a.center_types[ra] == 0 {
                        slot_a.center_types[ra] = 7;
                    }
                }
            }
            let mapped_prod: BTreeSet<usize> = step.atom_map.values().copied().collect();
            for pa in 0..step.product.atoms.len() {
                if !mapped_prod.contains(&pa) && pa < slot_b.atom_center_types.len() {
                    slot_b.atom_center_types[pa] = 7;
                    if slot_b.center_types[pa] == 0 {
                        slot_b.center_types[pa] = 7;
                    }
                }
            }

            let mut rev_atom_map = BTreeMap::new();
            for (&ra, &pa) in &step.atom_map {
                rev_atom_map.insert(pa, ra);
            }
            let prod_edge_exists = |u: usize, v: usize| -> bool {
                step.product
                    .bonds
                    .iter()
                    .any(|b| (b.begin_atom == u && b.end_atom == v) || (b.begin_atom == v && b.end_atom == u))
            };
            let react_edge_exists = |u: usize, v: usize| -> bool {
                step.reactant
                    .bonds
                    .iter()
                    .any(|b| (b.begin_atom == u && b.end_atom == v) || (b.begin_atom == v && b.end_atom == u))
            };
            for (rb, b) in step.reactant.bonds.iter().enumerate() {
                if !step.bond_map.contains_key(&rb) {
                    if let (Some(&pu), Some(&pv)) = (step.atom_map.get(&b.begin_atom), step.atom_map.get(&b.end_atom)) {
                        if !prod_edge_exists(pu, pv) {
                            slot_a.bond_bits.insert(rb);
                            if rb < slot_a.bond_center_types.len() && slot_a.bond_center_types[rb] == 0 {
                                slot_a.bond_center_types[rb] = 1;
                                if slot_a.center_types[rb] == 0 {
                                    slot_a.center_types[rb] = 1;
                                }
                            }
                        }
                    }
                }
            }
            let mapped_prod_bonds: BTreeSet<usize> = step.bond_map.values().copied().collect();
            for (pb, b) in step.product.bonds.iter().enumerate() {
                if !mapped_prod_bonds.contains(&pb) {
                    if let (Some(&ru), Some(&rv)) = (rev_atom_map.get(&b.begin_atom), rev_atom_map.get(&b.end_atom)) {
                        if !react_edge_exists(ru, rv) {
                            slot_b.bond_bits.insert(pb);
                            if pb < slot_b.bond_center_types.len() && slot_b.bond_center_types[pb] == 0 {
                                slot_b.bond_center_types[pb] = 1;
                                if slot_b.center_types[pb] == 0 {
                                    slot_b.center_types[pb] = 1;
                                }
                            }
                        }
                    }
                }
            }

            self.records.push((slot_a, slot_b));
        }
        self.centers_perceived = true;
    }

    /// Matches `ccReaction::Validate` (`0x1802b2740`) checks V1–V6.
    pub fn validate(&mut self) -> Result<(), u32> {
        // V2: empty short-circuit
        if self.steps.is_empty() {
            return Ok(());
        }
        // V3: step count > 1000 (0x3e8) -> error 0x80d
        if self.steps.len() > 1000 {
            return Err(0x80d);
        }
        // V4: center_count_word normalized against {0x16, 0x17, 0x21, 0x2c, 0x2d, 0x40, 0x4e}
        const VALID_BUCKETS: [u16; 7] = [0x16, 0x17, 0x21, 0x2c, 0x2d, 0x40, 0x4e];
        if !VALID_BUCKETS.contains(&self.center_count_word) {
            self.center_count_word = 0x4e;
        }
        // V5: atom-map balance when centers_perceived
        if self.centers_perceived {
            for (slot_a, slot_b) in &self.records {
                if slot_a.atom_bits.len() != slot_b.atom_bits.len() {
                    return Err(0x813);
                }
            }
        }
        Ok(())
    }
}

// ============================================================================
// 8. Pure-Rust Substructure Matcher (Connectivity-Ordered Subgraph Isomorphism)
// ============================================================================

#[inline]
fn is_hydrogen_z(z: i32) -> bool {
    matches!(z, 1 | 225 | 226)
}

#[inline]
fn sub_atom_matches(
    ta: &ChemAtom,
    qa: &ChemAtom,
    t_deg: usize,
    q_deg: usize,
    t_total_h: usize,
) -> bool {
    if t_deg < q_deg {
        return false;
    }
    if qa.z == 0 {
        if is_hydrogen_z(ta.z) {
            return false;
        }
    } else if qa.z == 1 {
        if !is_hydrogen_z(ta.z) {
            return false;
        }
    } else if ta.z != qa.z {
        return false;
    }
    if qa.charge != 0 && ta.charge != qa.charge {
        return false;
    }
    if qa.z != 0 {
        if let Some(req_h) = qa.explicit_num_hydrogens {
            if t_total_h != req_h.max(0) as usize {
                return false;
            }
        }
    }
    true
}

#[inline]
fn sub_bond_matches(
    target: &ChemMolecule,
    query: &ChemMolecule,
    t_arom: &CcAromaticityInfo,
    q_arom: &CcAromaticityInfo,
    tbi: usize,
    qbi: usize,
) -> bool {
    let qb = &query.bonds[qbi];
    let tb = &target.bonds[tbi];
    if qb.order == 8 {
        return true;
    }
    let q_is_arom = q_arom.is_bond_aromatic(qbi) || qb.order == 6;
    let t_is_arom = t_arom.is_bond_aromatic(tbi) || tb.order == 6;
    if q_is_arom {
        t_is_arom
    } else {
        !t_is_arom && tb.order == qb.order
    }
}

struct SubstructureCtx<'a> {
    target: &'a ChemMolecule,
    query: &'a ChemMolecule,
    t_arom: CcAromaticityInfo,
    q_arom: CcAromaticityInfo,
    t_adj: Vec<Vec<(usize, usize)>>,
    order: Vec<usize>,
    back_edges: Vec<Vec<(usize, usize)>>,
    candidates: Vec<Vec<usize>>,
    candidate_mask: Vec<Vec<bool>>,
    max_matches: usize,
    max_steps: usize,
}

struct SubstructureState {
    mapping: Vec<usize>,
    used_target: Vec<bool>,
    matched_atoms: Vec<bool>,
    steps: usize,
    match_count: usize,
}

fn substructure_dfs(ctx: &SubstructureCtx<'_>, state: &mut SubstructureState, pos: usize) {
    if state.steps >= ctx.max_steps || state.match_count >= ctx.max_matches {
        return;
    }
    state.steps += 1;

    if pos == ctx.order.len() {
        let mut added_new = false;
        for &ti in &state.mapping {
            if !state.matched_atoms[ti] {
                state.matched_atoms[ti] = true;
                added_new = true;
            }
        }
        if added_new {
            state.match_count += 1;
        }
        return;
    }

    let qi = ctx.order[pos];
    let edges = &ctx.back_edges[pos];

    if let Some(&(first_prev_pos, first_qbi)) = edges.first() {
        let t_prev = state.mapping[first_prev_pos];
        let rest_edges = &edges[1..];
        for &(ti, tbi) in &ctx.t_adj[t_prev] {
            if state.used_target[ti]
                || !ctx.candidate_mask[qi][ti]
                || !sub_bond_matches(ctx.target, ctx.query, &ctx.t_arom, &ctx.q_arom, tbi, first_qbi)
            {
                continue;
            }
            let mut all_ok = true;
            for &(other_prev_pos, other_qbi) in rest_edges {
                let t_other = state.mapping[other_prev_pos];
                let ok = ctx.t_adj[ti].iter().any(|&(nbr, tbi2)| {
                    nbr == t_other
                        && sub_bond_matches(
                            ctx.target,
                            ctx.query,
                            &ctx.t_arom,
                            &ctx.q_arom,
                            tbi2,
                            other_qbi,
                        )
                });
                if !ok {
                    all_ok = false;
                    break;
                }
            }
            if !all_ok {
                continue;
            }
            state.mapping[pos] = ti;
            state.used_target[ti] = true;
            substructure_dfs(ctx, state, pos + 1);
            state.used_target[ti] = false;
            if state.steps >= ctx.max_steps || state.match_count >= ctx.max_matches {
                return;
            }
        }
    } else {
        for &ti in &ctx.candidates[qi] {
            if state.used_target[ti] {
                continue;
            }
            state.mapping[pos] = ti;
            state.used_target[ti] = true;
            substructure_dfs(ctx, state, pos + 1);
            state.used_target[ti] = false;
            if state.steps >= ctx.max_steps || state.match_count >= ctx.max_matches {
                return;
            }
        }
    }
}

fn run_substructure_search(
    target: &ChemMolecule,
    query: &ChemMolecule,
    stop_at_first: bool,
) -> Vec<usize> {
    const MAX_STEPS: usize = 25_000;

    let nq = query.atoms.len();
    let nt = target.atoms.len();
    if nq == 0 || nq > nt {
        return Vec::new();
    }

    let mut q_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nq];
    for (bi, b) in query.bonds.iter().enumerate() {
        if b.begin_atom < nq && b.end_atom < nq && b.begin_atom != b.end_atom {
            q_adj[b.begin_atom].push((b.end_atom, bi));
            q_adj[b.end_atom].push((b.begin_atom, bi));
        }
    }
    let mut t_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nt];
    for (bi, b) in target.bonds.iter().enumerate() {
        if b.begin_atom < nt && b.end_atom < nt && b.begin_atom != b.end_atom {
            t_adj[b.begin_atom].push((b.end_atom, bi));
            t_adj[b.end_atom].push((b.begin_atom, bi));
        }
    }

    let query_has_explicit_h = query.atoms.iter().any(|a| is_hydrogen_z(a.z));
    let q_deg: Vec<usize> = q_adj.iter().map(|nbrs| nbrs.len()).collect();
    let t_deg: Vec<usize> = t_adj
        .iter()
        .map(|nbrs| {
            if query_has_explicit_h {
                nbrs.len()
            } else {
                nbrs.iter()
                    .filter(|&&(nbr, _)| !is_hydrogen_z(target.atoms[nbr].z))
                    .count()
            }
        })
        .collect();

    let t_val = CcVal::compute(target);
    let t_total_h: Vec<usize> = (0..nt)
        .map(|ti| {
            let exp_h = t_adj[ti]
                .iter()
                .filter(|&&(nbr, _)| is_hydrogen_z(target.atoms[nbr].z))
                .count();
            t_val.implicit_h_counts.get(ti).copied().unwrap_or(0) as usize + exp_h
        })
        .collect();

    let mut candidates: Vec<Vec<usize>> = vec![Vec::new(); nq];
    let mut candidate_mask: Vec<Vec<bool>> = vec![vec![false; nt]; nq];
    for (qi, qa) in query.atoms.iter().enumerate() {
        for (ti, ta) in target.atoms.iter().enumerate() {
            if sub_atom_matches(ta, qa, t_deg[ti], q_deg[qi], t_total_h[ti]) {
                candidates[qi].push(ti);
                candidate_mask[qi][ti] = true;
            }
        }
        if candidates[qi].is_empty() {
            return Vec::new();
        }
    }

    // Fast path for single-atom queries.
    if nq == 1 {
        if stop_at_first {
            return vec![candidates[0][0]];
        }
        return candidates.swap_remove(0);
    }

    // Connectivity-ordered query traversal: prefer vertices adjacent to already-placed vertices
    // (closing cycles early), breaking ties by fewest candidates and highest degree.
    let mut order = Vec::with_capacity(nq);
    let mut pos_of = vec![usize::MAX; nq];
    let mut placed_nbrs = vec![0usize; nq];
    for step in 0..nq {
        let has_frontier = pos_of
            .iter()
            .zip(&placed_nbrs)
            .any(|(&p, &pn)| p == usize::MAX && pn > 0);
        let mut best_qi = usize::MAX;
        let mut best_key = (usize::MAX, usize::MAX, usize::MAX, usize::MAX);
        for qi in 0..nq {
            if pos_of[qi] != usize::MAX || (has_frontier && placed_nbrs[qi] == 0) {
                continue;
            }
            let key = (
                usize::MAX - placed_nbrs[qi],
                candidates[qi].len(),
                usize::MAX - q_deg[qi],
                qi,
            );
            if best_qi == usize::MAX || key < best_key {
                best_qi = qi;
                best_key = key;
            }
        }
        pos_of[best_qi] = step;
        order.push(best_qi);
        for &(nbr, _) in &q_adj[best_qi] {
            if pos_of[nbr] == usize::MAX {
                placed_nbrs[nbr] += 1;
            }
        }
    }

    let mut back_edges: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nq];
    for (pos, &qi) in order.iter().enumerate() {
        for &(nbr, qbi) in &q_adj[qi] {
            let nbr_pos = pos_of[nbr];
            if nbr_pos < pos {
                back_edges[pos].push((nbr_pos, qbi));
            }
        }
    }

    let t_arom = CcAromaticityInfo::perceive(target);
    let q_arom = CcAromaticityInfo::perceive(query);

    let ctx = SubstructureCtx {
        target,
        query,
        t_arom,
        q_arom,
        t_adj,
        order,
        back_edges,
        candidates,
        candidate_mask,
        max_matches: if stop_at_first { 1 } else { usize::MAX },
        max_steps: MAX_STEPS,
    };

    let mut state = SubstructureState {
        mapping: vec![0usize; nq],
        used_target: vec![false; nt],
        matched_atoms: vec![false; nt],
        steps: 0,
        match_count: 0,
    };

    substructure_dfs(&ctx, &mut state, 0);

    state
        .matched_atoms
        .iter()
        .enumerate()
        .filter_map(|(i, &hit)| hit.then_some(i))
        .collect()
}

/// Returns sorted, deduplicated atom indices in `target` that participate in any subgraph
/// isomorphism matching `query`.
pub fn find_substructure_matches(target: &ChemMolecule, query: &ChemMolecule) -> Vec<usize> {
    run_substructure_search(target, query, false)
}

/// Returns `true` if `target` contains `query` as a substructure.
pub fn has_substructure(target: &ChemMolecule, query: &ChemMolecule) -> bool {
    !run_substructure_search(target, query, true).is_empty()
}

// ============================================================================
// SMARTS-Lite Substructure Query Engine (Pure-Rust, Zero-Dependency)
// ============================================================================

/// Atomic predicate primitive for SMARTS-lite substructure queries.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SmartsAtomPrim {
    /// `*`: any non-hydrogen atom.
    Any,
    /// `a`: any aromatic atom.
    AnyAromatic,
    /// `A`: any aliphatic (non-aromatic, non-hydrogen) atom.
    AnyAliphatic,
    /// Element match (`C` = aliphatic C, `c` = aromatic C, `#6` = any C).
    Element { z: i32, aromatic: Option<bool> },
    /// Ring membership (`R` = `None` meaning in >=1 ring, `R0` = acyclic, `Rn` = in `n` SSSR rings).
    RingMembership(Option<usize>),
    /// Smallest-ring size membership (`r5`, `r6`, etc.).
    RingSize(usize),
    /// Exact total hydrogen count (explicit + implicit): `H` -> 1, `H0` -> 0, `H2` -> 2.
    TotalH(usize),
    /// Exact formal charge (`+`, `+2`, `-`, `-1`, ...).
    Charge(i32),
    /// Explicit heavy-atom degree (`D2`, `D3`, ...).
    HeavyDegree(usize),
    /// Total connectivity including hydrogens (`X3`, `X4`, ...).
    TotalConnectivity(usize),
    /// Exact isotope mass number (`[13C]`, `[2H]`, ...).
    Isotope(i32),
    /// Logical negation (`!R`, `!C`, `!#6`, `!H0`, ...).
    Not(Box<SmartsAtomPrim>),
}

/// Atom expression in conjunctive-of-disjunctive form matching standard SMARTS precedence:
/// outer `;` AND of `,` OR-clauses of adjacent/`&` AND-terms.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SmartsAtomExpr {
    /// All semicolon-separated clauses must match.
    pub clauses: Vec<Vec<Vec<SmartsAtomPrim>>>,
}

impl SmartsAtomExpr {
    fn single(prim: SmartsAtomPrim) -> Self {
        Self {
            clauses: vec![vec![vec![prim]]],
        }
    }

    fn is_pure_aromatic_atom(&self) -> bool {
        if self.clauses.len() != 1 || self.clauses[0].len() != 1 {
            return false;
        }
        self.clauses[0][0].iter().any(|p| {
            matches!(
                p,
                SmartsAtomPrim::AnyAromatic | SmartsAtomPrim::Element { aromatic: Some(true), .. }
            )
        })
    }

    fn is_pure_aliphatic_atom(&self) -> bool {
        if self.clauses.len() != 1 || self.clauses[0].len() != 1 {
            return false;
        }
        self.clauses[0][0].iter().any(|p| {
            matches!(
                p,
                SmartsAtomPrim::AnyAliphatic | SmartsAtomPrim::Element { aromatic: Some(false), .. }
            )
        })
    }

    fn allows_explicit_hydrogen(&self) -> bool {
        self.clauses.iter().any(|or_c| {
            or_c.iter().any(|and_t| {
                let mentions_h = and_t
                    .iter()
                    .any(|p| matches!(p, SmartsAtomPrim::Element { z: 1, .. }));
                let bare_iso = and_t.iter().any(|p| matches!(p, SmartsAtomPrim::Isotope(_)))
                    && !and_t.iter().any(|p| {
                        matches!(
                            p,
                            SmartsAtomPrim::Any
                                | SmartsAtomPrim::AnyAromatic
                                | SmartsAtomPrim::AnyAliphatic
                                | SmartsAtomPrim::Element { .. }
                        )
                    });
                mentions_h || bare_iso
            })
        })
    }
}

/// Bond predicate for SMARTS-lite queries.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SmartsBondQuery {
    Single,
    Double,
    Triple,
    Quadruple,
    Aromatic,
    SingleOrAromatic,
    Any,
}

/// Bond edge in a parsed `SmartsQuery`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SmartsBond {
    pub begin_atom: usize,
    pub end_atom: usize,
    pub query: SmartsBondQuery,
}

/// Parsed pure-Rust SMARTS-lite substructure query graph.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SmartsQuery {
    pub atoms: Vec<SmartsAtomExpr>,
    pub bonds: Vec<SmartsBond>,
}

fn parse_smarts_uint(bytes: &[u8], pos: &mut usize) -> Option<usize> {
    let start = *pos;
    let mut val: usize = 0;
    while *pos < bytes.len() && bytes[*pos].is_ascii_digit() {
        val = val
            .saturating_mul(10)
            .saturating_add((bytes[*pos] - b'0') as usize);
        *pos += 1;
    }
    if *pos > start {
        Some(val)
    } else {
        None
    }
}

fn parse_smarts_and_term(term: &str, has_smarts_ops: &mut bool, has_arom: &mut bool) -> Result<Vec<SmartsAtomPrim>, String> {
    let bytes = term.as_bytes();
    let mut p = 0usize;
    let mut prims: Vec<SmartsAtomPrim> = Vec::new();
    let mut seen_element = false;

    while p < bytes.len() {
        if bytes[p] == b'&' {
            *has_smarts_ops = true;
            p += 1;
            continue;
        }
        let negated = if bytes[p] == b'!' {
            *has_smarts_ops = true;
            p += 1;
            if p >= bytes.len() {
                return Err(format!("Dangling '!' in SMARTS bracket '{term}'"));
            }
            true
        } else {
            false
        };

        // Optional leading isotope digits (only valid before an element/atom)
        let mut parsed_iso: Option<i32> = None;
        if bytes[p].is_ascii_digit() {
            let raw = parse_smarts_uint(bytes, &mut p).unwrap_or(0);
            let n = i32::try_from(raw)
                .ok()
                .filter(|&v| v > 0 && v <= 1000)
                .ok_or_else(|| format!("Invalid isotope number in SMARTS bracket '{term}'"))?;
            parsed_iso = Some(n);
            if p >= bytes.len() {
                let mut prim = SmartsAtomPrim::Isotope(n);
                if negated {
                    prim = SmartsAtomPrim::Not(Box::new(prim));
                }
                prims.push(prim);
                break;
            }
        }

        let prim: Option<SmartsAtomPrim> = match bytes[p] {
            b'*' => {
                p += 1;
                seen_element = true;
                Some(SmartsAtomPrim::Any)
            }
            b'#' => {
                *has_smarts_ops = true;
                p += 1;
                let z = parse_smarts_uint(bytes, &mut p)
                    .ok_or_else(|| format!("Expected atomic number after '#' in '{term}'"))?;
                if z == 0 || z > 118 {
                    return Err(format!("Invalid atomic number #{z} in SMARTS bracket '{term}'"));
                }
                seen_element = true;
                Some(SmartsAtomPrim::Element {
                    z: z as i32,
                    aromatic: None,
                })
            }
            b'a' => {
                // `as` (aromatic arsenic) vs `a` (any aromatic atom)
                if p + 1 < bytes.len() && bytes[p + 1] == b's' {
                    p += 2;
                    *has_arom = true;
                    seen_element = true;
                    Some(SmartsAtomPrim::Element {
                        z: 33,
                        aromatic: Some(true),
                    })
                } else {
                    *has_smarts_ops = true;
                    *has_arom = true;
                    p += 1;
                    seen_element = true;
                    Some(SmartsAtomPrim::AnyAromatic)
                }
            }
            b'A' => {
                // Check 2-letter elements starting with A (Al, Ar, As, Ag, Au, At, Ac, Am),
                // but treat `Ar` followed by a digit (e.g. `[Ar6]`) as `A` + `r6` (aliphatic in 6-ring).
                let try_two = p + 1 < bytes.len()
                    && bytes[p + 1].is_ascii_lowercase()
                    && !(bytes[p + 1] == b'r'
                        && p + 2 < bytes.len()
                        && bytes[p + 2].is_ascii_digit());
                if try_two {
                    let sym = &term[p..p + 2];
                    if let Some(el) = get_element_by_symbol(sym) {
                        p += 2;
                        seen_element = true;
                        Some(SmartsAtomPrim::Element {
                            z: el.z,
                            aromatic: Some(false),
                        })
                    } else {
                        *has_smarts_ops = true;
                        p += 1;
                        seen_element = true;
                        Some(SmartsAtomPrim::AnyAliphatic)
                    }
                } else {
                    *has_smarts_ops = true;
                    p += 1;
                    seen_element = true;
                    Some(SmartsAtomPrim::AnyAliphatic)
                }
            }
            b'R' => {
                // Check 2-letter elements starting with R (Rb, Ru, Rh, Re, Rn, Ra, Rf, Rg)
                // only before an element is seen and not when followed by `r<digit>`.
                let try_two = !seen_element
                    && p + 1 < bytes.len()
                    && bytes[p + 1].is_ascii_lowercase()
                    && !(bytes[p + 1] == b'r'
                        && p + 2 < bytes.len()
                        && bytes[p + 2].is_ascii_digit());
                let two_el = if try_two {
                    get_element_by_symbol(&term[p..p + 2])
                } else {
                    None
                };
                if let Some(el) = two_el {
                    p += 2;
                    seen_element = true;
                    Some(SmartsAtomPrim::Element {
                        z: el.z,
                        aromatic: Some(false),
                    })
                } else {
                    *has_smarts_ops = true;
                    p += 1;
                    let cnt = parse_smarts_uint(bytes, &mut p);
                    Some(SmartsAtomPrim::RingMembership(cnt))
                }
            }
            b'r' => {
                *has_smarts_ops = true;
                p += 1;
                if let Some(sz) = parse_smarts_uint(bytes, &mut p) {
                    if sz < 3 {
                        return Err(format!("Invalid ring size r{sz} in SMARTS bracket '{term}'"));
                    }
                    Some(SmartsAtomPrim::RingSize(sz))
                } else {
                    Some(SmartsAtomPrim::RingMembership(None))
                }
            }
            b'D' if p + 1 < bytes.len() && bytes[p + 1].is_ascii_digit() => {
                *has_smarts_ops = true;
                p += 1;
                let d = parse_smarts_uint(bytes, &mut p).unwrap_or(0);
                Some(SmartsAtomPrim::HeavyDegree(d))
            }
            b'X' if p + 1 < bytes.len() && bytes[p + 1].is_ascii_digit() => {
                *has_smarts_ops = true;
                p += 1;
                let x = parse_smarts_uint(bytes, &mut p).unwrap_or(0);
                Some(SmartsAtomPrim::TotalConnectivity(x))
            }
            b'H' => {
                // Check 2-letter elements starting with H (He, Hf, Hg, Ho, Hs)
                // only before an element is seen and not when followed by `r<digit>`.
                let try_two = !seen_element
                    && p + 1 < bytes.len()
                    && bytes[p + 1].is_ascii_lowercase()
                    && !(bytes[p + 1] == b'r'
                        && p + 2 < bytes.len()
                        && bytes[p + 2].is_ascii_digit());
                let two_el = if try_two {
                    get_element_by_symbol(&term[p..p + 2])
                } else {
                    None
                };
                if let Some(el) = two_el {
                    p += 2;
                    seen_element = true;
                    Some(SmartsAtomPrim::Element {
                        z: el.z,
                        aromatic: Some(false),
                    })
                } else {
                    p += 1;
                    let digit = parse_smarts_uint(bytes, &mut p);
                    if parsed_iso.is_some() && !seen_element && digit.is_none() {
                        seen_element = true;
                        Some(SmartsAtomPrim::Element {
                            z: 1,
                            aromatic: Some(false),
                        })
                    } else if seen_element || digit.is_some() || negated {
                        Some(SmartsAtomPrim::TotalH(digit.unwrap_or(1)))
                    } else if p < bytes.len() && matches!(bytes[p], b'+' | b'-') {
                        seen_element = true;
                        Some(SmartsAtomPrim::Element {
                            z: 1,
                            aromatic: Some(false),
                        })
                    } else {
                        // Bare `[H]` in SMARTS matches explicit H or TotalH(1); treat as TotalH(1)
                        // unless preceded by isotope or followed by charge.
                        Some(SmartsAtomPrim::TotalH(1))
                    }
                }
            }
            b'+' => {
                p += 1;
                let raw = if let Some(n) = parse_smarts_uint(bytes, &mut p) {
                    n
                } else {
                    let mut c = 1usize;
                    while p < bytes.len() && bytes[p] == b'+' {
                        c = c.saturating_add(1);
                        p += 1;
                    }
                    c
                };
                let mag = i32::try_from(raw)
                    .ok()
                    .filter(|&v| v <= 32)
                    .ok_or_else(|| {
                        format!("Charge magnitude out of range in SMARTS bracket '{term}'")
                    })?;
                Some(SmartsAtomPrim::Charge(mag))
            }
            b'-' => {
                p += 1;
                let raw = if let Some(n) = parse_smarts_uint(bytes, &mut p) {
                    n
                } else {
                    let mut c = 1usize;
                    while p < bytes.len() && bytes[p] == b'-' {
                        c = c.saturating_add(1);
                        p += 1;
                    }
                    c
                };
                let mag = i32::try_from(raw)
                    .ok()
                    .filter(|&v| v <= 32)
                    .ok_or_else(|| {
                        format!("Charge magnitude out of range in SMARTS bracket '{term}'")
                    })?;
                Some(SmartsAtomPrim::Charge(-mag))
            }
            b'@' => {
                // Ignore stereo tokens (`@`, `@@`, `@TH1`, etc.) cleanly so SMILES queries parse.
                p += 1;
                if p < bytes.len() && bytes[p] == b'@' {
                    p += 1;
                } else if p + 1 < bytes.len()
                    && matches!(&bytes[p..p + 2], b"TH" | b"AL" | b"SP" | b"TB" | b"OH")
                {
                    p += 2;
                    while p < bytes.len() && bytes[p].is_ascii_digit() {
                        p += 1;
                    }
                }
                None
            }
            b':' => {
                // Ignore atom-map classes `:1`
                p += 1;
                let _ = parse_smarts_uint(bytes, &mut p);
                None
            }
            c if c.is_ascii_lowercase() => {
                // Aromatic element (`b`, `c`, `n`, `o`, `p`, `s`, `se`)
                let (z, adv) = if c == b's' && p + 1 < bytes.len() && bytes[p + 1] == b'e' {
                    (34, 2)
                } else {
                    match c {
                        b'b' => (5, 1),
                        b'c' => (6, 1),
                        b'n' => (7, 1),
                        b'o' => (8, 1),
                        b'p' => (15, 1),
                        b's' => (16, 1),
                        _ => {
                            return Err(format!(
                                "Unknown lowercase SMARTS primitive '{}' in '{term}'",
                                c as char
                            ))
                        }
                    }
                };
                p += adv;
                *has_arom = true;
                seen_element = true;
                Some(SmartsAtomPrim::Element {
                    z,
                    aromatic: Some(true),
                })
            }
            c if c.is_ascii_uppercase() => {
                // Element symbol: prefer 2-letter element unless second letter is `r` followed by digit (e.g. `Cr6`).
                let try_two = p + 1 < bytes.len()
                    && bytes[p + 1].is_ascii_lowercase()
                    && !(bytes[p + 1] == b'r'
                        && p + 2 < bytes.len()
                        && bytes[p + 2].is_ascii_digit());
                let two_el = if try_two {
                    get_element_by_symbol(&term[p..p + 2])
                } else {
                    None
                };
                if let Some(el) = two_el {
                    p += 2;
                    seen_element = true;
                    Some(SmartsAtomPrim::Element {
                        z: el.z,
                        aromatic: Some(false),
                    })
                } else if let Some(el) = get_element_by_symbol(&term[p..p + 1]) {
                    p += 1;
                    seen_element = true;
                    Some(SmartsAtomPrim::Element {
                        z: el.z,
                        aromatic: Some(false),
                    })
                } else {
                    return Err(format!(
                        "Unknown SMARTS element '{}' in '{term}'",
                        c as char
                    ));
                }
            }
            other => {
                return Err(format!(
                    "Unsupported SMARTS character '{}' in bracket '{term}'",
                    other as char
                ));
            }
        };

        if let Some(iso) = parsed_iso {
            let mut iso_prim = SmartsAtomPrim::Isotope(iso);
            if negated {
                iso_prim = SmartsAtomPrim::Not(Box::new(iso_prim));
            }
            prims.push(iso_prim);
            if let Some(pr) = prim {
                prims.push(pr);
            }
        } else if let Some(mut pr) = prim {
            if negated {
                pr = SmartsAtomPrim::Not(Box::new(pr));
            }
            prims.push(pr);
        } else if negated {
            return Err(format!("Negation '!' cannot precede non-predicate token in '{term}'"));
        }
    }

    if prims.is_empty() {
        return Err(format!("Empty SMARTS bracket expression '{term}'"));
    }
    Ok(prims)
}

fn parse_smarts_bracket(
    inside: &str,
    has_smarts_ops: &mut bool,
    has_arom: &mut bool,
) -> Result<SmartsAtomExpr, String> {
    if inside.is_empty() {
        return Err("Empty SMARTS bracket '[]'".to_string());
    }
    if inside.contains(';') || inside.contains(',') {
        *has_smarts_ops = true;
    }
    let mut clauses = Vec::new();
    for semi_part in inside.split(';') {
        if semi_part.is_empty() {
            return Err(format!("Empty ';' clause in SMARTS bracket '[{inside}]'"));
        }
        let mut or_terms = Vec::new();
        for comma_part in semi_part.split(',') {
            if comma_part.is_empty() {
                return Err(format!("Empty ',' alternative in SMARTS bracket '[{inside}]'"));
            }
            or_terms.push(parse_smarts_and_term(comma_part, has_smarts_ops, has_arom)?);
        }
        clauses.push(or_terms);
    }
    Ok(SmartsAtomExpr { clauses })
}

fn default_smarts_bond(a: &SmartsAtomExpr, b: &SmartsAtomExpr) -> SmartsBondQuery {
    if a.is_pure_aromatic_atom() && b.is_pure_aromatic_atom() {
        SmartsBondQuery::SingleOrAromatic
    } else if a.is_pure_aliphatic_atom() || b.is_pure_aliphatic_atom() {
        SmartsBondQuery::Single
    } else {
        SmartsBondQuery::SingleOrAromatic
    }
}

/// Parses a SMILES or SMARTS-lite pattern into a `SmartsQuery`.
///
/// Supports standard SMILES plus SMARTS-lite primitives:
/// - Wildcards & aromaticity: `*`, `a`, `A`, lowercase aromatic fragments (`cc(O)`, `cc([OH])`)
/// - Atom lists & logic: `[F,Cl,Br,I]`, `[N,O,S]`, `[O,S;H1]`, `[!#6]`, `[!R]`
/// - Ring constraints: `[R]`, `[!R]`, `[R0]`, `[R1]`, `[R2]`, `[r5]`, `[r6]`
/// - Hydrogen / degree / charge: `[OH]`, `[NH2]`, `[OH0]`, `[D3]`, `[X4]`, `[N+]`, `[O-]`
/// - Bonds: `-`, `=`, `#`, `$`, `:`, `~` (any bond)
pub fn parse_smarts_query(pattern: &str) -> Result<SmartsQuery, String> {
    let trimmed = pattern.split_whitespace().next().unwrap_or("");
    if trimmed.is_empty() {
        return Err("Empty substructure query".to_string());
    }
    let bytes = trimmed.as_bytes();
    let mut i = 0usize;
    let mut atoms: Vec<SmartsAtomExpr> = Vec::new();
    let mut bonds: Vec<SmartsBond> = Vec::new();
    let mut prev_atom: Option<usize> = None;
    let mut branch_stack: Vec<Option<usize>> = Vec::new();
    let mut ring_opens: std::collections::BTreeMap<usize, (usize, Option<SmartsBondQuery>)> =
        std::collections::BTreeMap::new();
    let mut pending_bond: Option<SmartsBondQuery> = None;
    let mut has_smarts_ops = false;
    let mut has_arom_atom = false;

    while i < bytes.len() {
        match bytes[i] {
            b'.' => {
                prev_atom = None;
                pending_bond = None;
                i += 1;
            }
            b'(' => {
                branch_stack.push(prev_atom);
                pending_bond = None;
                i += 1;
            }
            b')' => {
                prev_atom = branch_stack
                    .pop()
                    .ok_or_else(|| "Unmatched ')' in substructure query".to_string())?;
                pending_bond = None;
                i += 1;
            }
            b'-' => {
                pending_bond = Some(SmartsBondQuery::Single);
                i += 1;
            }
            b'=' => {
                pending_bond = Some(SmartsBondQuery::Double);
                i += 1;
            }
            b'#' => {
                pending_bond = Some(SmartsBondQuery::Triple);
                i += 1;
            }
            b'$' => {
                pending_bond = Some(SmartsBondQuery::Quadruple);
                i += 1;
            }
            b':' => {
                has_arom_atom = true;
                pending_bond = Some(SmartsBondQuery::Aromatic);
                i += 1;
            }
            b'~' => {
                has_smarts_ops = true;
                pending_bond = Some(SmartsBondQuery::Any);
                i += 1;
            }
            b'/' | b'\\' => {
                if pending_bond.is_none() {
                    pending_bond = Some(SmartsBondQuery::Single);
                }
                i += 1;
            }
            b'%' | b'0'..=b'9' => {
                let rnum = if bytes[i] == b'%' {
                    i += 1;
                    if i < bytes.len() && bytes[i] == b'(' {
                        i += 1;
                        let n = parse_smarts_uint(bytes, &mut i).ok_or_else(|| {
                            "Invalid %(nnn) ring closure in substructure query".to_string()
                        })?;
                        if i >= bytes.len() || bytes[i] != b')' {
                            return Err("Invalid %(nnn) ring closure in substructure query".to_string());
                        }
                        i += 1;
                        n
                    } else {
                        if i + 2 > bytes.len()
                            || !bytes[i].is_ascii_digit()
                            || !bytes[i + 1].is_ascii_digit()
                        {
                            return Err("Invalid %nn ring closure in substructure query".to_string());
                        }
                        let n =
                            ((bytes[i] - b'0') as usize) * 10 + ((bytes[i + 1] - b'0') as usize);
                        i += 2;
                        n
                    }
                } else {
                    let n = (bytes[i] - b'0') as usize;
                    i += 1;
                    n
                };
                let cur = prev_atom
                    .ok_or_else(|| "Ring digit without preceding atom in query".to_string())?;
                if let Some((open_atom, open_bond)) = ring_opens.remove(&rnum) {
                    if open_atom == cur
                        || bonds.iter().any(|b| {
                            (b.begin_atom == open_atom && b.end_atom == cur)
                                || (b.begin_atom == cur && b.end_atom == open_atom)
                        })
                    {
                        return Err(format!(
                            "Ring closure {rnum} bonds an atom to itself or duplicates a bond"
                        ));
                    }
                    let bq = pending_bond
                        .or(open_bond)
                        .unwrap_or_else(|| default_smarts_bond(&atoms[open_atom], &atoms[cur]));
                    bonds.push(SmartsBond {
                        begin_atom: open_atom,
                        end_atom: cur,
                        query: bq,
                    });
                    pending_bond = None;
                } else {
                    ring_opens.insert(rnum, (cur, pending_bond));
                    pending_bond = None;
                }
            }
            b'[' => {
                i += 1;
                let close = trimmed[i..]
                    .find(']')
                    .ok_or_else(|| "Unterminated '[' in substructure query".to_string())?;
                let inside = &trimmed[i..i + close];
                i += close + 1;
                let expr = parse_smarts_bracket(inside, &mut has_smarts_ops, &mut has_arom_atom)?;
                let cur_idx = atoms.len();
                atoms.push(expr);
                if let Some(prev) = prev_atom {
                    let bq = pending_bond
                        .unwrap_or_else(|| default_smarts_bond(&atoms[prev], &atoms[cur_idx]));
                    bonds.push(SmartsBond {
                        begin_atom: prev,
                        end_atom: cur_idx,
                        query: bq,
                    });
                }
                pending_bond = None;
                prev_atom = Some(cur_idx);
            }
            ch => {
                let (expr, adv) = match ch {
                    b'B' if i + 1 < bytes.len() && bytes[i + 1] == b'r' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 35,
                            aromatic: Some(false),
                        }),
                        2,
                    ),
                    b'C' if i + 1 < bytes.len() && bytes[i + 1] == b'l' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 17,
                            aromatic: Some(false),
                        }),
                        2,
                    ),
                    b'B' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 5,
                            aromatic: Some(false),
                        }),
                        1,
                    ),
                    b'C' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 6,
                            aromatic: Some(false),
                        }),
                        1,
                    ),
                    b'N' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 7,
                            aromatic: Some(false),
                        }),
                        1,
                    ),
                    b'O' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 8,
                            aromatic: Some(false),
                        }),
                        1,
                    ),
                    b'P' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 15,
                            aromatic: Some(false),
                        }),
                        1,
                    ),
                    b'S' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 16,
                            aromatic: Some(false),
                        }),
                        1,
                    ),
                    b'F' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 9,
                            aromatic: Some(false),
                        }),
                        1,
                    ),
                    b'I' => (
                        SmartsAtomExpr::single(SmartsAtomPrim::Element {
                            z: 53,
                            aromatic: Some(false),
                        }),
                        1,
                    ),
                    b'b' => {
                        has_arom_atom = true;
                        (
                            SmartsAtomExpr::single(SmartsAtomPrim::Element {
                                z: 5,
                                aromatic: Some(true),
                            }),
                            1,
                        )
                    }
                    b'c' => {
                        has_arom_atom = true;
                        (
                            SmartsAtomExpr::single(SmartsAtomPrim::Element {
                                z: 6,
                                aromatic: Some(true),
                            }),
                            1,
                        )
                    }
                    b'n' => {
                        has_arom_atom = true;
                        (
                            SmartsAtomExpr::single(SmartsAtomPrim::Element {
                                z: 7,
                                aromatic: Some(true),
                            }),
                            1,
                        )
                    }
                    b'o' => {
                        has_arom_atom = true;
                        (
                            SmartsAtomExpr::single(SmartsAtomPrim::Element {
                                z: 8,
                                aromatic: Some(true),
                            }),
                            1,
                        )
                    }
                    b'p' => {
                        has_arom_atom = true;
                        (
                            SmartsAtomExpr::single(SmartsAtomPrim::Element {
                                z: 15,
                                aromatic: Some(true),
                            }),
                            1,
                        )
                    }
                    b's' => {
                        has_arom_atom = true;
                        (
                            SmartsAtomExpr::single(SmartsAtomPrim::Element {
                                z: 16,
                                aromatic: Some(true),
                            }),
                            1,
                        )
                    }
                    b'*' => (SmartsAtomExpr::single(SmartsAtomPrim::Any), 1),
                    b'a' => {
                        has_smarts_ops = true;
                        has_arom_atom = true;
                        (SmartsAtomExpr::single(SmartsAtomPrim::AnyAromatic), 1)
                    }
                    b'A' => {
                        has_smarts_ops = true;
                        (SmartsAtomExpr::single(SmartsAtomPrim::AnyAliphatic), 1)
                    }
                    _ => {
                        return Err(format!(
                            "Unsupported query token '{}' at index {i}",
                            ch as char
                        ));
                    }
                };
                i += adv;
                let cur_idx = atoms.len();
                atoms.push(expr);
                if let Some(prev) = prev_atom {
                    let bq = pending_bond
                        .unwrap_or_else(|| default_smarts_bond(&atoms[prev], &atoms[cur_idx]));
                    bonds.push(SmartsBond {
                        begin_atom: prev,
                        end_atom: cur_idx,
                        query: bq,
                    });
                }
                pending_bond = None;
                prev_atom = Some(cur_idx);
            }
        }
    }

    if !branch_stack.is_empty() {
        return Err("Unclosed '(' branch in substructure query".to_string());
    }
    if !ring_opens.is_empty() {
        return Err("Unclosed ring closure digit in substructure query".to_string());
    }
    if atoms.is_empty() {
        return Err("Empty substructure query".to_string());
    }

    // Convenience for chemists pasting Kekulé SMILES (e.g. `C1=CC=CC=C1`):
    // if the query has no explicit aromatic atoms and no SMARTS operators, perceive Hückel
    // aromaticity on closed rings so Kekulé benzene matches aromatic targets seamlessly.
    if !has_smarts_ops && !has_arom_atom && !bonds.is_empty() {
        let mut tmp = ChemMolecule::new();
        let mut all_simple = true;
        for (ai, expr) in atoms.iter().enumerate() {
            if expr.clauses.len() == 1 && expr.clauses[0].len() == 1 {
                let mut z_opt = None;
                let mut chg = 0i32;
                let mut h_opt = None;
                for p in &expr.clauses[0][0] {
                    match *p {
                        SmartsAtomPrim::Element { z, .. } => z_opt = Some(z),
                        SmartsAtomPrim::Charge(q) => chg = q,
                        SmartsAtomPrim::TotalH(h) => h_opt = Some(h as i32),
                        _ => {}
                    }
                }
                if let Some(z) = z_opt {
                    let mut a = ChemAtom::new((ai + 1) as u32, z);
                    a.charge = chg;
                    a.explicit_num_hydrogens = h_opt;
                    tmp.add_atom(a);
                } else {
                    all_simple = false;
                    break;
                }
            } else {
                all_simple = false;
                break;
            }
        }
        if all_simple {
            for (bi, b) in bonds.iter().enumerate() {
                let ord = match b.query {
                    SmartsBondQuery::Single => 1,
                    SmartsBondQuery::Double => 2,
                    SmartsBondQuery::Triple => 3,
                    SmartsBondQuery::Quadruple => 4,
                    SmartsBondQuery::Aromatic => 6,
                    SmartsBondQuery::SingleOrAromatic | SmartsBondQuery::Any => 1,
                };
                tmp.add_bond((bi + 1) as u32, b.begin_atom, b.end_atom, ord, BondDisplay::Solid);
            }
            let q_arom = CcAromaticityInfo::perceive(&tmp);
            for &ai in &q_arom.aromatic_atoms {
                for p in &mut atoms[ai].clauses[0][0] {
                    if let SmartsAtomPrim::Element { aromatic, .. } = p {
                        *aromatic = Some(true);
                    }
                }
            }
            for &bi in &q_arom.aromatic_bonds {
                bonds[bi].query = SmartsBondQuery::Aromatic;
            }
        }
    }

    Ok(SmartsQuery { atoms, bonds })
}

struct TargetRingInfo {
    in_ring: Vec<bool>,
    ring_count: Vec<usize>,
    ring_sizes: Vec<Vec<usize>>,
}

fn compute_target_ring_info(n: usize, adj: &[Vec<(usize, usize)>], bonds: &[ChemBond]) -> TargetRingInfo {
    let mut in_ring = vec![false; n];
    let mut basis_cycles: BTreeSet<Vec<usize>> = BTreeSet::new();
    let mut parent = vec![usize::MAX; n];
    let mut visited = vec![false; n];
    let mut queue = std::collections::VecDeque::new();

    for (bi, b) in bonds.iter().enumerate() {
        let u = b.begin_atom;
        let v = b.end_atom;
        if u >= n || v >= n || u == v {
            continue;
        }
        visited.fill(false);
        parent.fill(usize::MAX);
        queue.clear();
        visited[u] = true;
        queue.push_back(u);
        let mut found = false;
        while let Some(cur) = queue.pop_front() {
            if cur == v {
                found = true;
                break;
            }
            for &(nbr, ebi) in &adj[cur] {
                if ebi == bi || visited[nbr] {
                    continue;
                }
                visited[nbr] = true;
                parent[nbr] = cur;
                queue.push_back(nbr);
            }
        }
        if found {
            let mut cyc = Vec::new();
            let mut cur = v;
            while cur != usize::MAX {
                cyc.push(cur);
                in_ring[cur] = true;
                if cur == u {
                    break;
                }
                cur = parent[cur];
            }
            cyc.sort_unstable();
            basis_cycles.insert(cyc);
        }
    }

    let mut ring_count = vec![0usize; n];
    let mut ring_sizes: Vec<Vec<usize>> = vec![Vec::new(); n];
    for cyc in &basis_cycles {
        let sz = cyc.len();
        for &ai in cyc {
            ring_count[ai] += 1;
            if !ring_sizes[ai].contains(&sz) {
                ring_sizes[ai].push(sz);
            }
        }
    }
    TargetRingInfo {
        in_ring,
        ring_count,
        ring_sizes,
    }
}

fn smarts_prim_matches(
    prim: &SmartsAtomPrim,
    ta: &ChemAtom,
    ti: usize,
    t_arom: &CcAromaticityInfo,
    t_ring: &TargetRingInfo,
    t_heavy_deg: usize,
    t_total_h: usize,
) -> bool {
    match prim {
        SmartsAtomPrim::Any => !is_hydrogen_z(ta.z),
        SmartsAtomPrim::AnyAromatic => t_arom.is_atom_aromatic(ti),
        SmartsAtomPrim::AnyAliphatic => !is_hydrogen_z(ta.z) && !t_arom.is_atom_aromatic(ti),
        SmartsAtomPrim::Element { z, aromatic } => {
            let elem_ok = if *z == 1 {
                is_hydrogen_z(ta.z)
            } else {
                ta.z == *z
            };
            if !elem_ok {
                return false;
            }
            match aromatic {
                Some(req) => t_arom.is_atom_aromatic(ti) == *req,
                None => true,
            }
        }
        SmartsAtomPrim::RingMembership(None) => t_ring.in_ring[ti],
        SmartsAtomPrim::RingMembership(Some(0)) => !t_ring.in_ring[ti],
        SmartsAtomPrim::RingMembership(Some(k)) => {
            t_ring.ring_count[ti].max(usize::from(t_ring.in_ring[ti])) == *k
        }
        SmartsAtomPrim::RingSize(sz) => t_ring.ring_sizes[ti].contains(sz),
        SmartsAtomPrim::TotalH(h) => t_total_h == *h,
        SmartsAtomPrim::Charge(q) => ta.charge == *q,
        SmartsAtomPrim::HeavyDegree(d) => t_heavy_deg == *d,
        SmartsAtomPrim::TotalConnectivity(x) => t_heavy_deg + t_total_h == *x,
        SmartsAtomPrim::Isotope(iso) => {
            let eff_iso = if ta.isotope != 0 {
                ta.isotope
            } else if ta.z == 225 {
                2
            } else if ta.z == 226 {
                3
            } else {
                0
            };
            eff_iso == *iso
        }
        SmartsAtomPrim::Not(inner) => {
            !smarts_prim_matches(inner, ta, ti, t_arom, t_ring, t_heavy_deg, t_total_h)
        }
    }
}

fn smarts_expr_matches(
    expr: &SmartsAtomExpr,
    ta: &ChemAtom,
    ti: usize,
    t_deg: usize,
    q_deg: usize,
    t_arom: &CcAromaticityInfo,
    t_ring: &TargetRingInfo,
    t_heavy_deg: usize,
    t_total_h: usize,
) -> bool {
    if t_deg < q_deg {
        return false;
    }
    expr.clauses.iter().all(|or_terms| {
        or_terms.iter().any(|and_prims| {
            and_prims.iter().all(|p| {
                smarts_prim_matches(p, ta, ti, t_arom, t_ring, t_heavy_deg, t_total_h)
            })
        })
    })
}

#[inline]
fn smarts_bond_matches(
    target: &ChemMolecule,
    t_arom: &CcAromaticityInfo,
    tbi: usize,
    bq: SmartsBondQuery,
) -> bool {
    let tb = &target.bonds[tbi];
    let t_is_arom = t_arom.is_bond_aromatic(tbi) || tb.order == 6;
    match bq {
        SmartsBondQuery::Any => true,
        SmartsBondQuery::Aromatic => t_is_arom,
        SmartsBondQuery::SingleOrAromatic => t_is_arom || tb.order == 1,
        SmartsBondQuery::Single => !t_is_arom && tb.order == 1,
        SmartsBondQuery::Double => !t_is_arom && tb.order == 2,
        SmartsBondQuery::Triple => !t_is_arom && tb.order == 3,
        SmartsBondQuery::Quadruple => !t_is_arom && tb.order == 4,
    }
}

struct SmartsCtx<'a> {
    target: &'a ChemMolecule,
    query: &'a SmartsQuery,
    t_arom: CcAromaticityInfo,
    t_adj: Vec<Vec<(usize, usize)>>,
    order: Vec<usize>,
    back_edges: Vec<Vec<(usize, usize)>>,
    candidates: Vec<Vec<usize>>,
    candidate_mask: Vec<Vec<bool>>,
    max_matches: usize,
    max_steps: usize,
}

fn smarts_dfs(ctx: &SmartsCtx<'_>, state: &mut SubstructureState, pos: usize) {
    if state.steps >= ctx.max_steps || state.match_count >= ctx.max_matches {
        return;
    }
    state.steps += 1;

    if pos == ctx.order.len() {
        let mut added_new = false;
        for &ti in &state.mapping {
            if !state.matched_atoms[ti] {
                state.matched_atoms[ti] = true;
                added_new = true;
            }
        }
        if added_new {
            state.match_count += 1;
        }
        return;
    }

    let qi = ctx.order[pos];
    let edges = &ctx.back_edges[pos];

    if let Some(&(first_prev_pos, first_qbi)) = edges.first() {
        let t_prev = state.mapping[first_prev_pos];
        let rest_edges = &edges[1..];
        let first_bq = ctx.query.bonds[first_qbi].query;
        for &(ti, tbi) in &ctx.t_adj[t_prev] {
            if state.used_target[ti]
                || !ctx.candidate_mask[qi][ti]
                || !smarts_bond_matches(ctx.target, &ctx.t_arom, tbi, first_bq)
            {
                continue;
            }
            let mut all_ok = true;
            for &(other_prev_pos, other_qbi) in rest_edges {
                let t_other = state.mapping[other_prev_pos];
                let other_bq = ctx.query.bonds[other_qbi].query;
                let ok = ctx.t_adj[ti].iter().any(|&(nbr, tbi2)| {
                    nbr == t_other && smarts_bond_matches(ctx.target, &ctx.t_arom, tbi2, other_bq)
                });
                if !ok {
                    all_ok = false;
                    break;
                }
            }
            if !all_ok {
                continue;
            }
            state.mapping[pos] = ti;
            state.used_target[ti] = true;
            smarts_dfs(ctx, state, pos + 1);
            state.used_target[ti] = false;
            if state.steps >= ctx.max_steps || state.match_count >= ctx.max_matches {
                return;
            }
        }
    } else {
        for &ti in &ctx.candidates[qi] {
            if state.used_target[ti] {
                continue;
            }
            state.mapping[pos] = ti;
            state.used_target[ti] = true;
            smarts_dfs(ctx, state, pos + 1);
            state.used_target[ti] = false;
            if state.steps >= ctx.max_steps || state.match_count >= ctx.max_matches {
                return;
            }
        }
    }
}

fn run_smarts_search(
    target: &ChemMolecule,
    query: &SmartsQuery,
    stop_at_first: bool,
) -> Vec<usize> {
    const MAX_STEPS: usize = 25_000;

    let nq = query.atoms.len();
    let nt = target.atoms.len();
    if nq == 0 || nq > nt {
        return Vec::new();
    }

    let mut q_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nq];
    for (bi, b) in query.bonds.iter().enumerate() {
        if b.begin_atom < nq && b.end_atom < nq && b.begin_atom != b.end_atom {
            q_adj[b.begin_atom].push((b.end_atom, bi));
            q_adj[b.end_atom].push((b.begin_atom, bi));
        }
    }
    let mut t_adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nt];
    for (bi, b) in target.bonds.iter().enumerate() {
        if b.begin_atom < nt && b.end_atom < nt && b.begin_atom != b.end_atom {
            t_adj[b.begin_atom].push((b.end_atom, bi));
            t_adj[b.end_atom].push((b.begin_atom, bi));
        }
    }

    let query_has_explicit_h = query.atoms.iter().any(|e| e.allows_explicit_hydrogen());
    let q_deg: Vec<usize> = q_adj.iter().map(|nbrs| nbrs.len()).collect();
    let t_heavy_deg: Vec<usize> = t_adj
        .iter()
        .map(|nbrs| {
            nbrs.iter()
                .filter(|&&(nbr, _)| !is_hydrogen_z(target.atoms[nbr].z))
                .count()
        })
        .collect();
    let t_deg: Vec<usize> = if query_has_explicit_h {
        t_adj.iter().map(|nbrs| nbrs.len()).collect()
    } else {
        t_heavy_deg.clone()
    };

    let t_arom = CcAromaticityInfo::perceive(target);
    let t_ring = compute_target_ring_info(nt, &t_adj, &target.bonds);
    let t_val = CcVal::compute(target);
    let t_total_h: Vec<usize> = (0..nt)
        .map(|ti| {
            let exp_h = t_adj[ti]
                .iter()
                .filter(|&&(nbr, _)| is_hydrogen_z(target.atoms[nbr].z))
                .count();
            t_val.implicit_h_counts.get(ti).copied().unwrap_or(0) as usize + exp_h
        })
        .collect();

    let mut candidates: Vec<Vec<usize>> = vec![Vec::new(); nq];
    let mut candidate_mask: Vec<Vec<bool>> = vec![vec![false; nt]; nq];
    for (qi, expr) in query.atoms.iter().enumerate() {
        let allow_h = expr.allows_explicit_hydrogen();
        for (ti, ta) in target.atoms.iter().enumerate() {
            if is_hydrogen_z(ta.z) && !allow_h {
                continue;
            }
            if smarts_expr_matches(
                expr,
                ta,
                ti,
                t_deg[ti],
                q_deg[qi],
                &t_arom,
                &t_ring,
                t_heavy_deg[ti],
                t_total_h[ti],
            ) {
                candidates[qi].push(ti);
                candidate_mask[qi][ti] = true;
            }
        }
        if candidates[qi].is_empty() {
            return Vec::new();
        }
    }

    if nq == 1 {
        if stop_at_first {
            return vec![candidates[0][0]];
        }
        return candidates.swap_remove(0);
    }

    let mut order = Vec::with_capacity(nq);
    let mut pos_of = vec![usize::MAX; nq];
    let mut placed_nbrs = vec![0usize; nq];
    for step in 0..nq {
        let has_frontier = pos_of
            .iter()
            .zip(&placed_nbrs)
            .any(|(&p, &pn)| p == usize::MAX && pn > 0);
        let mut best_qi = usize::MAX;
        let mut best_key = (usize::MAX, usize::MAX, usize::MAX, usize::MAX);
        for qi in 0..nq {
            if pos_of[qi] != usize::MAX || (has_frontier && placed_nbrs[qi] == 0) {
                continue;
            }
            let key = (
                usize::MAX - placed_nbrs[qi],
                candidates[qi].len(),
                usize::MAX - q_deg[qi],
                qi,
            );
            if best_qi == usize::MAX || key < best_key {
                best_qi = qi;
                best_key = key;
            }
        }
        pos_of[best_qi] = step;
        order.push(best_qi);
        for &(nbr, _) in &q_adj[best_qi] {
            if pos_of[nbr] == usize::MAX {
                placed_nbrs[nbr] += 1;
            }
        }
    }

    let mut back_edges: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nq];
    for (pos, &qi) in order.iter().enumerate() {
        for &(nbr, qbi) in &q_adj[qi] {
            let nbr_pos = pos_of[nbr];
            if nbr_pos < pos {
                back_edges[pos].push((nbr_pos, qbi));
            }
        }
    }

    let ctx = SmartsCtx {
        target,
        query,
        t_arom,
        t_adj,
        order,
        back_edges,
        candidates,
        candidate_mask,
        max_matches: if stop_at_first { 1 } else { usize::MAX },
        max_steps: MAX_STEPS,
    };

    let mut state = SubstructureState {
        mapping: vec![0usize; nq],
        used_target: vec![false; nt],
        matched_atoms: vec![false; nt],
        steps: 0,
        match_count: 0,
    };

    smarts_dfs(&ctx, &mut state, 0);

    state
        .matched_atoms
        .iter()
        .enumerate()
        .filter_map(|(i, &hit)| hit.then_some(i))
        .collect()
}

/// Returns sorted, deduplicated atom indices in `target` matching the SMARTS-lite `query`.
pub fn find_smarts_matches(target: &ChemMolecule, query: &SmartsQuery) -> Vec<usize> {
    run_smarts_search(target, query, false)
}

/// Returns `true` if `target` matches the SMARTS-lite `query`.
pub fn has_smarts(target: &ChemMolecule, query: &SmartsQuery) -> bool {
    !run_smarts_search(target, query, true).is_empty()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_periodic_and_isotope_tables_exact() {
        assert_eq!(ELEMENTS.len(), 118);
        assert_eq!(ISOTOPES.len(), 2938);
        assert_eq!(PSEUDO_ATOMS.len(), 26);

        let h = get_element(1).unwrap();
        assert_eq!(h.symbol, "H");
        assert_eq!(h.name, "Hydrogen");
        assert_eq!(h.preferred_valence, 1);
        assert_eq!(h.allowed_valences, &[1]);

        let c = get_element(6).unwrap();
        assert_eq!(c.symbol, "C");
        assert_eq!(c.preferred_valence, 4);
        assert_eq!(c.allowed_valences, &[4]);

        let p = get_element(15).unwrap();
        assert_eq!(p.symbol, "P");
        assert_eq!(p.preferred_valence, 3);
        assert_eq!(p.allowed_valences, &[3, 5]);

        let s = get_element(16).unwrap();
        assert_eq!(s.symbol, "S");
        assert_eq!(s.preferred_valence, 2);
        assert_eq!(s.allowed_valences, &[2, 4, 6]);

        let cl = get_element(17).unwrap();
        assert_eq!(cl.symbol, "Cl");
        assert_eq!(cl.preferred_valence, 1);
        assert_eq!(cl.allowed_valences, &[1, 3, 5, 7]);

        // Hydrogen isotopes: 1H, 2H (D), 3H (T)
        let h1 = get_isotope(1, 1).unwrap();
        assert_eq!(h1.mass_bits, 0x3ff0200d24087b82);
        assert_eq!(h1.symbol, "");

        let d = get_isotope(1, 2).unwrap();
        assert_eq!(d.symbol, "D");
        assert_eq!(d.mass(), 2.0141017781);

        let t = get_isotope(1, 3).unwrap();
        assert_eq!(t.symbol, "T");
        assert_eq!(t.mass(), 3.0160492675);

        // Element exact mass selects highest-abundance isotope (12C = 12.0 exact)
        let c_mass = get_element_exact_mass(6);
        assert!((c_mass.val - 12.0).abs() < 1e-12);
    }

    #[test]
    fn test_formula_exact_mass_and_hill_formatting() {
        // Benzene C6H6
        let mut fp = CsFormulaProperties::new();
        fp.increment_atom(6, 0, 6.0);
        fp.increment_atom(1, 0, 6.0);
        assert_eq!(fp.get_formula(), "C6H6");
        let em = fp.get_exact_mass();
        let expected = 6.0 * 12.0 + 6.0 * f64::from_bits(0x3ff0200d24087b82);
        assert_eq!(em.val.to_bits(), expected.to_bits());

        // Pyridinium cation C5H6N+ (charge +1 subtracts 0.00054858)
        let mut fp_cat = CsFormulaProperties::new();
        fp_cat.increment_atom(7, 0, 1.0);
        fp_cat.increment_atom(6, 0, 5.0);
        fp_cat.increment_atom(1, 0, 6.0);
        fp_cat.increment_charge(1.0);
        assert_eq!(fp_cat.get_formula(), "C5H6N");
        let em_cat = fp_cat.get_exact_mass();
        let n14 = get_element_exact_mass(7).val;
        let expected_cat = (5.0 * 12.0 + 6.0 * f64::from_bits(0x3ff0200d24087b82) + n14)
            + (-1.0 * electron_mass_factor());
        assert_eq!(em_cat.val.to_bits(), expected_cat.to_bits());

        // Deuterated chloroform CDCl3 (C=6, H(2)=D, Cl=17)
        let mut fp_d = CsFormulaProperties::new();
        fp_d.increment_atom(6, 0, 1.0);
        fp_d.increment_atom(1, 2, 1.0);
        fp_d.increment_atom(17, 0, 3.0);
        assert_eq!(fp_d.get_formula(), "CDCl3");

        // Hill system without carbon: strictly alphabetical, H not hoisted
        let mut fp_hcl = CsFormulaProperties::new();
        fp_hcl.increment_atom(1, 0, 1.0);
        fp_hcl.increment_atom(17, 0, 1.0);
        assert_eq!(fp_hcl.get_formula(), "ClH");
        let ea: Vec<String> = fp_hcl.get_elemental_analysis().into_iter().map(|(s, _)| s).collect();
        assert_eq!(ea, vec!["Cl".to_string(), "H".to_string()]);
        let mut fp_w = CsFormulaProperties::new();
        fp_w.increment_atom(8, 0, 1.0);
        fp_w.increment_atom(1, 0, 2.0);
        assert_eq!(fp_w.get_formula(), "H2O");
    }

    #[test]
    fn test_ccval_implicit_hydrogens_and_aromaticity() {
        // Pyrrole: 5-membered ring N1-C2=C3-C4=C5-1
        let mut mol = ChemMolecule::new();
        let n = mol.add_atom(ChemAtom::new(1, 7));
        let c2 = mol.add_atom(ChemAtom::new(2, 6));
        let c3 = mol.add_atom(ChemAtom::new(3, 6));
        let c4 = mol.add_atom(ChemAtom::new(4, 6));
        let c5 = mol.add_atom(ChemAtom::new(5, 6));
        mol.add_bond(1, n, c2, 1, BondDisplay::Solid);
        mol.add_bond(2, c2, c3, 2, BondDisplay::Solid);
        mol.add_bond(3, c3, c4, 1, BondDisplay::Solid);
        mol.add_bond(4, c4, c5, 2, BondDisplay::Solid);
        mol.add_bond(5, c5, n, 1, BondDisplay::Solid);

        let val = CcVal::compute(&mol);
        for i in 0..5 {
            assert_eq!(val.implicit_h(i), 1);
        }
        let fp = mol.compute_formula_properties();
        assert_eq!(fp.get_formula(), "C4H5N");

        let arom = CcAromaticityInfo::perceive(&mol);
        for i in 0..5 {
            assert!(arom.is_atom_aromatic(i));
            assert!(arom.is_bond_aromatic(i));
        }
    }

    #[test]
    fn test_reaction_center_perception_and_validation() {
        assert!(!center_type_denotes_change(0));
        assert!(center_type_denotes_change(1));
        assert!(center_type_denotes_change(2));
        assert!(center_type_denotes_change(3));
        assert!(!center_type_denotes_change(4));
        assert!(center_type_denotes_change(5));
        assert!(!center_type_denotes_change(6));
        assert!(!center_type_denotes_change(7));
        assert!(center_type_denotes_change(8));

        let mut r = ChemMolecule::new();
        r.add_atom(ChemAtom::new(1, 6));
        r.add_atom(ChemAtom::new(2, 6));
        r.add_bond(1, 0, 1, 1, BondDisplay::Solid);

        let mut p = ChemMolecule::new();
        p.add_atom(ChemAtom::new(1, 6));
        p.add_atom(ChemAtom::new(2, 6));
        p.add_bond(1, 0, 1, 2, BondDisplay::Solid);

        let mut step = ReactionStep {
            reactant: r,
            product: p,
            atom_map: BTreeMap::new(),
            bond_map: BTreeMap::new(),
        };
        step.atom_map.insert(0, 0);
        step.atom_map.insert(1, 1);
        step.bond_map.insert(0, 0);

        let mut rxn = CcReaction::new();
        rxn.steps.push(step);
        rxn.create_reaction_centers_from_scratch();
        assert!(rxn.validate().is_ok());
        assert!(rxn.records[0].0.bond_bits.contains(&0));
        assert_eq!(rxn.records[0].0.center_types[0], 3);
    }

    #[test]
    fn test_ccval_dative_metals_and_bridging_hydrogens() {
        // Explicit dative bond: H3N -> BH3 (N=7 donor -> B=5 acceptor, order=5)
        let mut mol = ChemMolecule::new();
        let n = mol.add_atom(ChemAtom::new(1, 7));
        let b = mol.add_atom(ChemAtom::new(2, 5));
        mol.add_bond(1, n, b, 5, BondDisplay::Dative);

        let val = CcVal::compute(&mol);
        assert_eq!(val.explicit_dative_out[n], 1);
        assert_eq!(val.explicit_dative_in[b], 1);
        assert_eq!(val.implicit_h(n), 3); // N+ like C -> 4 - 1 = 3 H
        assert_eq!(val.implicit_h(b), 3); // B- like C -> 4 - 1 = 3 H
        // Hill system without carbon: all symbols alphabetical (H not hoisted)
        assert_eq!(mol.compute_formula_properties().get_formula(), "BH6N");

        // Charged alkali metal Li+ (Z=3, charge=+1) -> 0 implicit H
        let mut li_mol = ChemMolecule::new();
        let mut li = ChemAtom::new(1, 3);
        li.charge = 1;
        li_mol.add_atom(li);
        assert_eq!(CcVal::compute(&li_mol).implicit_h(0), 0);

        // Bridging H in B-H-B (diborane fragment) -> bridging H has expected valence 2, 0 implicit H
        let mut b2 = ChemMolecule::new();
        let b_a = b2.add_atom(ChemAtom::new(1, 5));
        let h_br = b2.add_atom(ChemAtom::new(2, 1));
        let b_b = b2.add_atom(ChemAtom::new(3, 5));
        b2.add_bond(1, b_a, h_br, 1, BondDisplay::Solid);
        b2.add_bond(2, h_br, b_b, 1, BondDisplay::Solid);
        let b2_val = CcVal::compute(&b2);
        assert_eq!(b2_val.expected_valence[h_br], 2);
        assert_eq!(b2_val.implicit_h(h_br), 0);
    }

    #[test]
    fn test_aromatic_fused_and_antiaromatic_systems() {
        // Cyclobutadiene (4 pi electrons -> antiaromatic, NOT aromatic)
        let mut cbd = ChemMolecule::new();
        for i in 0..4 {
            cbd.add_atom(ChemAtom::new(i + 1, 6));
        }
        cbd.add_bond(1, 0, 1, 2, BondDisplay::Solid);
        cbd.add_bond(2, 1, 2, 1, BondDisplay::Solid);
        cbd.add_bond(3, 2, 3, 2, BondDisplay::Solid);
        cbd.add_bond(4, 3, 0, 1, BondDisplay::Solid);
        let cbd_arom = CcAromaticityInfo::perceive(&cbd);
        assert!(cbd_arom.aromatic_bonds.is_empty());
        assert_eq!(cbd_arom.antiaromatic_bonds.len(), 4);

        // Azulene (5-ring fused to 7-ring = 10 pi electrons -> aromatic perimeter!)
        let mut az = ChemMolecule::new();
        for i in 0..10 {
            az.add_atom(ChemAtom::new(i + 1, 6));
        }
        // 10-membered perimeter alternating double/single bonds + bridgehead single bond (0-4)
        for i in 0..10 {
            let ord = if i % 2 == 0 { 2 } else { 1 };
            az.add_bond(i as u32 + 1, i, (i + 1) % 10, ord, BondDisplay::Solid);
        }
        az.add_bond(11, 0, 4, 1, BondDisplay::Solid);
        let az_arom = CcAromaticityInfo::perceive(&az);
        assert_eq!(az_arom.aromatic_atoms.len(), 10);
        assert_eq!(az_arom.aromatic_bonds.len(), 10);
    }

    #[test]
    fn test_stereo_double_bond_ez_and_isotope_cip() {
        // (Z)-2-butene vs (E)-2-butene: C1(CH3)-C2=C3-C4(CH3)
        let make_2butene = |y4: f64| {
            let mut m = ChemMolecule::new();
            let mut c1 = ChemAtom::new(1, 6); c1.x = 0.0; c1.y = 10.0;
            let mut c2 = ChemAtom::new(2, 6); c2.x = 10.0; c2.y = 20.0;
            let mut c3 = ChemAtom::new(3, 6); c3.x = 24.4; c3.y = 20.0;
            let mut c4 = ChemAtom::new(4, 6); c4.x = 34.4; c4.y = y4;
            m.add_atom(c1); m.add_atom(c2); m.add_atom(c3); m.add_atom(c4);
            m.add_bond(1, 0, 1, 1, BondDisplay::Solid);
            m.add_bond(2, 1, 2, 2, BondDisplay::Solid);
            m.add_bond(3, 2, 3, 1, BondDisplay::Solid);
            m
        };
        let z_butene = make_2butene(10.0); // both methyls up (y=10 < y=20)
        let e_butene = make_2butene(30.0); // opposite sides
        assert_eq!(compute_double_bond_cip_code(&z_butene, 1), 10); // Z
        assert_eq!(compute_double_bond_cip_code(&e_butene, 1), 11); // E

        // Isotope chirality: C(Br)(Cl)(D)(H) -> stereogenic (code 2 or 3)
        let mut chd = ChemMolecule::new();
        let mut c = ChemAtom::new(1, 6); c.x = 100.0; c.y = 100.0;
        let mut br = ChemAtom::new(2, 35); br.x = 100.0; br.y = 85.6;
        let mut cl = ChemAtom::new(3, 17); cl.x = 114.4; cl.y = 100.0;
        let mut d = ChemAtom::new(4, 1); d.isotope = 2; d.x = 100.0; d.y = 114.4;
        chd.add_atom(c); chd.add_atom(br); chd.add_atom(cl); chd.add_atom(d);
        chd.add_bond(1, 0, 1, 1, BondDisplay::WedgeBegin);
        chd.add_bond(2, 0, 2, 1, BondDisplay::Solid);
        chd.add_bond(3, 0, 3, 1, BondDisplay::Solid);
        let rep = perceive_stereochemistry(&chd);
        assert!(matches!(rep.atom_stereo.get(&0).copied(), Some(2) | Some(3)));
    }

    #[test]
    fn test_wave14_sulfoxide_oxime_allene_and_ring_ez_suppression() {
        // 1. (R)-Methyl phenyl sulfoxide: S=O + Wedge Me + Solid Ph -> 2 (R), ring double bonds = 0 (BS=N)
        let mut sulf = ChemMolecule::new();
        let mut s = ChemAtom::new(1, 16);
        s.x = 0.0;
        s.y = 0.0;
        let mut o = ChemAtom::new(2, 8);
        o.x = 0.0;
        o.y = -14.4;
        let mut me = ChemAtom::new(3, 6);
        me.x = -12.47;
        me.y = 7.2;
        let ph_coords = [
            (12.47, 7.2),
            (24.94, 0.0),
            (37.41, 7.2),
            (37.41, 21.6),
            (24.94, 28.8),
            (12.47, 21.6),
        ];
        sulf.add_atom(s);
        sulf.add_atom(o);
        sulf.add_atom(me);
        for (idx, (x, y)) in ph_coords.iter().enumerate() {
            let mut c = ChemAtom::new(4 + idx as u32, 6);
            c.x = *x;
            c.y = *y;
            sulf.add_atom(c);
        }
        sulf.add_bond(10, 0, 1, 2, BondDisplay::Solid);
        sulf.add_bond(11, 0, 2, 1, BondDisplay::WedgeBegin);
        sulf.add_bond(12, 0, 3, 1, BondDisplay::Solid);
        let ph0_double = sulf.add_bond(13, 3, 4, 2, BondDisplay::Solid);
        sulf.add_bond(14, 4, 5, 1, BondDisplay::Solid);
        sulf.add_bond(15, 5, 6, 2, BondDisplay::Solid);
        sulf.add_bond(16, 6, 7, 1, BondDisplay::Solid);
        sulf.add_bond(17, 7, 8, 2, BondDisplay::Solid);
        sulf.add_bond(18, 8, 3, 1, BondDisplay::Solid);
        assert_eq!(compute_tetrahedral_cip_code(&sulf, 0), 2);
        assert_eq!(compute_double_bond_cip_code(&sulf, ph0_double), 0);

        // 2. (E)- vs (Z)-Acetaldoxime
        for (oh_y, expected) in [(-12.47_f64, 11u8), (12.47_f64, 10u8)] {
            let mut ox = ChemMolecule::new();
            for (id, z, x, y) in [
                (1, 6, -12.47, 7.2),
                (2, 6, 0.0, 0.0),
                (3, 7, 14.4, 0.0),
                (4, 8, 21.6, oh_y),
            ] {
                let mut a = ChemAtom::new(id, z);
                a.x = x;
                a.y = y;
                ox.add_atom(a);
            }
            ox.add_bond(10, 0, 1, 1, BondDisplay::Solid);
            let db = ox.add_bond(11, 1, 2, 2, BondDisplay::Solid);
            ox.add_bond(12, 2, 3, 1, BondDisplay::Solid);
            assert_eq!(compute_double_bond_cip_code(&ox, db), expected);
        }

        // 3. Axial allene (P) vs (M), plus terminal sp2 carbon NOT falsely tetrahedral
        for (disp, expected) in [
            (BondDisplay::WedgeBegin, Some('P')),
            (BondDisplay::WedgedHashBegin, Some('M')),
            (BondDisplay::Solid, None),
        ] {
            let mut allene = ChemMolecule::new();
            for (id, z, x, y) in [
                (1, 6, -14.4, 0.0),
                (2, 6, 0.0, 0.0),
                (3, 6, 14.4, 0.0),
                (4, 17, -21.6, -12.47),
                (5, 9, -21.6, 12.47),
                (6, 53, 21.6, -12.47),
                (7, 35, 21.6, 12.47),
            ] {
                let mut a = ChemAtom::new(id, z);
                a.x = x;
                a.y = y;
                allene.add_atom(a);
            }
            allene.add_bond(10, 0, 1, 2, BondDisplay::Solid);
            allene.add_bond(11, 1, 2, 2, BondDisplay::Solid);
            allene.add_bond(12, 0, 3, 1, BondDisplay::Solid);
            allene.add_bond(13, 0, 4, 1, disp);
            allene.add_bond(14, 2, 5, 1, BondDisplay::Solid);
            allene.add_bond(15, 2, 6, 1, BondDisplay::Solid);
            assert_eq!(compute_axial_allene_cip(&allene, 1), expected);
            assert_eq!(compute_tetrahedral_cip_code(&allene, 0), 0);
        }
    }

    #[test]
    fn test_molecule_properties_and_pseudoasymmetry() {
        // Benzene C6H6: MW = 6*12.011 + 6*1.008 = 78.114, elemental analysis C ~92.26%, H ~7.74%
        let mut benz = ChemMolecule::new();
        for i in 0..6u32 {
            benz.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            benz.add_bond((i + 1) as u32, i, (i + 1) % 6, 6, BondDisplay::Solid);
        }
        let fp = CsFormulaProperties::from_molecule(&benz);
        assert_eq!(fp.get_formula(), "C6H6");
        let mw = fp.get_molecular_weight();
        assert!((mw - 78.11).abs() < 0.05, "unexpected MW: {mw}");
        let ea = fp.format_elemental_analysis();
        assert!(ea.starts_with("C, 92.2") && ea.contains("H, 7.7"), "unexpected EA: {ea}");

        // Pseudoasymmetry (CIP Rule 5): C2(H)(OH)(C1(R))(C3(S)) -> r (4) or s (5)
        let mut m = ChemMolecule::new();
        let coords = [
            (0.0, 0.0),     // 0: C1 (R or S)
            (14.4, 0.0),    // 1: C2 (pseudoasymmetric center)
            (28.8, 0.0),    // 2: C3 (opposite config)
            (-10.0, 10.0),  // 3: Br on C1
            (-10.0, -10.0), // 4: F on C1
            (14.4, 14.4),   // 5: Cl on C2
            (38.8, 10.0),   // 6: Br on C3
            (38.8, -10.0),  // 7: F on C3
        ];
        let zs = [6, 6, 6, 35, 9, 17, 35, 9];
        for (i, (&(x, y), &z)) in coords.iter().zip(zs.iter()).enumerate() {
            let mut a = ChemAtom::new((i + 1) as u32, z);
            a.x = x;
            a.y = y;
            m.add_atom(a);
        }
        m.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        m.add_bond(2, 1, 2, 1, BondDisplay::Solid);
        m.add_bond(3, 0, 3, 1, BondDisplay::WedgeBegin);
        m.add_bond(4, 0, 4, 1, BondDisplay::Solid);
        m.add_bond(5, 1, 5, 1, BondDisplay::WedgeBegin);
        m.add_bond(6, 2, 6, 1, BondDisplay::WedgeBegin);
        m.add_bond(7, 2, 7, 1, BondDisplay::Solid);
        let c1 = compute_tetrahedral_cip_code(&m, 0);
        let c3 = compute_tetrahedral_cip_code(&m, 2);
        assert!(c1 != c3 && (c1 == 2 || c1 == 3) && (c3 == 2 || c3 == 3));
        let c2 = compute_tetrahedral_cip_code(&m, 1);
        assert!(c2 == 4 || c2 == 5, "expected pseudoasymmetric r/s (4/5), got {c2}");

        // S05: 15-atom ligand divergence depth test
        let mut deep = ChemMolecule::new();
        let mut c = ChemAtom::new(1, 6); c.x = 0.0; c.y = 0.0;
        let mut f = ChemAtom::new(2, 9); f.x = 0.0; f.y = -14.4;
        deep.add_atom(c); deep.add_atom(f);
        deep.add_bond(1, 0, 1, 1, BondDisplay::WedgeBegin);
        let mut prev_a = 0usize;
        for step in 0..15 {
            let mut ca = ChemAtom::new((deep.atoms.len() + 1) as u32, 6);
            ca.x = 14.4 * ((step + 1) as f64);
            let idx = deep.add_atom(ca);
            deep.add_bond((deep.bonds.len() + 1) as u32, prev_a, idx, 1, BondDisplay::Solid);
            prev_a = idx;
        }
        let mut prev_b = 0usize;
        for step in 0..15 {
            let z = if step == 14 { 8 } else { 6 }; // diverges at depth 15!
            let mut cb = ChemAtom::new((deep.atoms.len() + 1) as u32, z);
            cb.x = -14.4 * ((step + 1) as f64);
            let idx = deep.add_atom(cb);
            deep.add_bond((deep.bonds.len() + 1) as u32, prev_b, idx, 1, BondDisplay::Solid);
            prev_b = idx;
        }
        let code_deep = compute_tetrahedral_cip_code(&deep, 0);
        assert!(code_deep == 2 || code_deep == 3, "S05 depth-15 ligand divergence failed");

        // Kekulize & Dekekulize (ccKekulize / ccDekekulize): benzene order=6 -> alternating 1/2 -> back to order=6
        let mut arom_b = ChemMolecule::new();
        for i in 0..6u32 {
            arom_b.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            arom_b.add_bond((i + 1) as u32, i, (i + 1) % 6, 6, BondDisplay::Solid);
        }
        assert!(kekulize_aromatic_bonds(&mut arom_b));
        assert_eq!(arom_b.bonds.iter().filter(|b| b.order == 2).count(), 3);
        assert_eq!(arom_b.bonds.iter().filter(|b| b.order == 1).count(), 3);
        assert_eq!(arom_b.compute_formula_properties().get_formula(), "C6H6");
        assert_eq!(dekekulize_aromatic_bonds(&mut arom_b), 6);
        assert!(arom_b.bonds.iter().all(|b| b.order == 6));
    }

    #[test]
    fn test_comprehensive_audit_chem_regressions() {
        // 1. CIP Rule 1a reverse duplicate: -CH=CH2 (vinyl, attached to (C,C,H)) > -CH(CH3)2 (isopropyl, attached to (C,C,H) where C has H,H,H vs duplicate (C) having (0,0,0) -> wait: vinyl C1 has C2 + (C2) + H, C2 has (C1),(C1),H so C2 has (C,C,H) > isopropyl C's methyl (H,H,H)!).
        // Build 3-methylpent-1-ene chiral center C(H)(vinyl)(isopropyl)(F) and verify vinyl != isopropyl tie-break.
        let mut cip_m = ChemMolecule::new();
        let mut c0 = ChemAtom::new(1, 6); c0.x = 0.0; c0.y = 0.0; // chiral C
        let mut f1 = ChemAtom::new(2, 9); f1.x = 0.0; f1.y = 14.4; // F (prio 1)
        let mut c_vin1 = ChemAtom::new(3, 6); c_vin1.x = 14.4; c_vin1.y = 0.0;
        let mut c_vin2 = ChemAtom::new(4, 6); c_vin2.x = 28.8; c_vin2.y = 0.0;
        let mut c_iso = ChemAtom::new(5, 6); c_iso.x = -14.4; c_iso.y = 0.0;
        let mut c_me1 = ChemAtom::new(6, 6); c_me1.x = -24.0; c_me1.y = 10.0;
        let mut c_me2 = ChemAtom::new(7, 6); c_me2.x = -24.0; c_me2.y = -10.0;
        for a in [c0, f1, c_vin1, c_vin2, c_iso, c_me1, c_me2] { cip_m.add_atom(a); }
        cip_m.add_bond(1, 0, 1, 1, BondDisplay::WedgeBegin);
        cip_m.add_bond(2, 0, 2, 1, BondDisplay::Solid);
        cip_m.add_bond(3, 2, 3, 2, BondDisplay::Solid);
        cip_m.add_bond(4, 0, 4, 1, BondDisplay::Solid);
        cip_m.add_bond(5, 4, 5, 1, BondDisplay::Solid);
        cip_m.add_bond(6, 4, 6, 1, BondDisplay::Solid);
        let code = compute_tetrahedral_cip_code(&cip_m, 0);
        assert!(code == 2 || code == 3, "Vinyl vs isopropyl CIP must resolve unambiguously, got {code}");

        // 2. CIP isotope natural mass: 11C < natural C (mass 12), NOT 11C > natural C (old buggy mass 1)!
        let mut iso_m = ChemMolecule::new();
        let mut ic0 = ChemAtom::new(1, 6); ic0.x = 0.0; ic0.y = 0.0;
        let mut if1 = ChemAtom::new(2, 9); if1.x = 0.0; if1.y = 14.4;
        let mut ic11 = ChemAtom::new(3, 6); ic11.x = 14.4; ic11.y = 0.0; ic11.isotope = 11;
        let mut ic12 = ChemAtom::new(4, 6); ic12.x = -14.4; ic12.y = 0.0; // natural C (12)
        for a in [ic0, if1, ic11, ic12] { iso_m.add_atom(a); }
        iso_m.add_bond(1, 0, 1, 1, BondDisplay::WedgeBegin);
        iso_m.add_bond(2, 0, 2, 1, BondDisplay::Solid);
        iso_m.add_bond(3, 0, 3, 1, BondDisplay::Solid);
        let mut iso_m_13 = iso_m.clone();
        iso_m_13.atoms[2].isotope = 13; // 13C > natural C (12), opposite stereochemistry to 11C!
        let c11 = compute_tetrahedral_cip_code(&iso_m, 0);
        let c13 = compute_tetrahedral_cip_code(&iso_m_13, 0);
        assert!(matches!((c11, c13), (2, 3) | (3, 2)), "11C and 13C vs natural 12C must give opposite CIP codes: ({c11}, {c13})");

        // 3. HRMS exact mass for boric acid B(OH)3: 11B peak is base peak, 10B peak is ~25% at M-1 (no bogus mono_raw shift!)
        let mut boric = ChemMolecule::new();
        boric.add_atom(ChemAtom::new(1, 5));
        boric.add_atom(ChemAtom::new(2, 8));
        boric.add_atom(ChemAtom::new(3, 8));
        boric.add_atom(ChemAtom::new(4, 8));
        boric.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        boric.add_bond(2, 0, 2, 1, BondDisplay::Solid);
        boric.add_bond(3, 0, 3, 1, BondDisplay::Solid);
        let hrms = simulate_hrms(&boric, "[M+H]+");
        let base_mz = hrms.peaks.iter().max_by(|a, b| a.rel_intensity.partial_cmp(&b.rel_intensity).unwrap()).unwrap().mz;
        // 11B (11.009305) + 3*16O (47.984744) + 4*1H (4.031300) - e- (0.000549) = 63.0248
        assert!((base_mz - 63.0248).abs() < 0.005, "Boric acid [M+H]+ 11B base peak expected ~63.0248, got {base_mz:.4}");
        assert!(hrms.peaks.iter().any(|p| (p.mz - 62.0284).abs() < 0.01 && p.rel_intensity > 20.0), "10B peak expected ~62.0284");

        // 4. Ethanol 1H-NMR must NOT merge -CH2- and -OH into a 3H quartet
        let mut eth = ChemMolecule::new();
        eth.add_atom(ChemAtom::new(1, 6));
        eth.add_atom(ChemAtom::new(2, 6));
        eth.add_atom(ChemAtom::new(3, 8));
        eth.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        eth.add_bond(2, 1, 2, 1, BondDisplay::Solid);
        let nmr1h = predict_1h_nmr(&eth);
        assert!(nmr1h.report_text.contains("2H") && nmr1h.report_text.contains("1H") && nmr1h.report_text.contains("3H"),
            "Ethanol 1H-NMR must keep CH3 (3H), CH2 (2H), and OH (1H) separate: {}", nmr1h.report_text);

        // 5. Aldehyde Brenk alert must NOT fire on acetic acid (CC(=O)O)
        let mut acoh = ChemMolecule::new();
        acoh.add_atom(ChemAtom::new(1, 6));
        acoh.add_atom(ChemAtom::new(2, 6));
        acoh.add_atom(ChemAtom::new(3, 8));
        acoh.add_atom(ChemAtom::new(4, 8));
        acoh.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        acoh.add_bond(2, 1, 2, 2, BondDisplay::Solid);
        acoh.add_bond(3, 1, 3, 1, BondDisplay::Solid);
        let mc = compute_medchem_report(&acoh);
        assert!(!mc.alerts.iter().any(|a| a.name.to_ascii_lowercase().contains("aldehyde")), "Acetic acid must not trigger aldehyde alert");

        // 6. Rotatable bonds = 0 for cyclohexane, 1 for butane; extreme pH stays finite
        let mut cyc = ChemMolecule::new();
        for i in 0..6u32 { cyc.add_atom(ChemAtom::new(i + 1, 6)); }
        for i in 0..6usize { cyc.add_bond((i + 1) as u32, i, (i + 1) % 6, 1, BondDisplay::Solid); }
        assert_eq!(compute_medchem_report(&cyc).rotatable_bonds, 0);
        assert!(compute_microspecies_at_ph(&acoh, -20.0).net_charge.is_finite());
        assert!(compute_microspecies_at_ph(&acoh, 40.0).net_charge.is_finite());
    }

    #[test]
    fn test_wave1_kekulize_excluding_aromaticity_and_cip_fixes() {
        // #2: kekulize_aromatic_bonds_excluding keeps excluded bond as single while endpoints remain matched
        let make_arom_benzene = || {
            let mut m = ChemMolecule::new();
            for i in 0..6u32 {
                m.add_atom(ChemAtom::new(i + 1, 6));
            }
            for i in 0..6usize {
                m.add_bond((i + 1) as u32, i, (i + 1) % 6, 6, BondDisplay::Solid);
            }
            m
        };
        let mut bz0 = make_arom_benzene();
        assert!(kekulize_aromatic_bonds_excluding(&mut bz0, Some(0)));
        assert_eq!(bz0.bonds[0].order, 1);
        assert_eq!(bz0.bonds.iter().filter(|b| b.order == 2).count(), 3);
        assert_eq!(bz0.bonds[1].order, 2);
        assert_eq!(bz0.bonds[3].order, 2);
        assert_eq!(bz0.bonds[5].order, 2);

        let mut bz1 = make_arom_benzene();
        assert!(kekulize_aromatic_bonds_excluding(&mut bz1, Some(1)));
        assert_eq!(bz1.bonds[1].order, 1);
        assert_eq!(bz1.bonds[0].order, 2);
        assert_eq!(bz1.bonds[2].order, 2);
        assert_eq!(bz1.bonds[4].order, 2);

        // #3: dekekulized (order == 6) heterocycles, ions, borazine are aromatic; saturated heteroatom rings are not
        let make_ring = |zs: &[i32], order: i32| {
            let mut m = ChemMolecule::new();
            for (i, &z) in zs.iter().enumerate() {
                m.add_atom(ChemAtom::new((i + 1) as u32, z));
            }
            for i in 0..zs.len() {
                m.add_bond((i + 1) as u32, i, (i + 1) % zs.len(), order, BondDisplay::Solid);
            }
            m
        };
        // Dekekulized furan & thiophene
        for hetero in [8, 16] {
            let m = make_ring(&[hetero, 6, 6, 6, 6], 6);
            let arom = CcAromaticityInfo::perceive(&m);
            assert_eq!(arom.aromatic_atoms.len(), 5, "dekekulized hetero z={hetero} must be aromatic");
            assert_eq!(arom.aromatic_bonds.len(), 5);
        }
        // Dekekulized pyrrole & imidazole
        let mut pyr = make_ring(&[7, 6, 6, 6, 6], 6);
        pyr.atoms[0].explicit_num_hydrogens = Some(1);
        assert_eq!(CcAromaticityInfo::perceive(&pyr).aromatic_atoms.len(), 5);

        let mut imi = make_ring(&[6, 7, 6, 7, 6], 6);
        imi.atoms[1].explicit_num_hydrogens = Some(1);
        assert_eq!(CcAromaticityInfo::perceive(&imi).aromatic_atoms.len(), 5);

        // Dekekulized Cp- & tropylium+
        let mut cp_minus = make_ring(&[6, 6, 6, 6, 6], 6);
        cp_minus.atoms[0].charge = -1;
        assert_eq!(CcAromaticityInfo::perceive(&cp_minus).aromatic_atoms.len(), 5);

        let mut trop = make_ring(&[6, 6, 6, 6, 6, 6, 6], 6);
        trop.atoms[0].charge = 1;
        assert_eq!(CcAromaticityInfo::perceive(&trop).aromatic_atoms.len(), 7);

        // Borazine (both single-bonded and dekekulized) has empty-orbital B acceptors -> aromatic
        let bor_single = make_ring(&[5, 7, 5, 7, 5, 7], 1);
        assert_eq!(CcAromaticityInfo::perceive(&bor_single).aromatic_atoms.len(), 6);
        let mut bor_arom = make_ring(&[5, 7, 5, 7, 5, 7], 6);
        for &ni in &[1usize, 3, 5] {
            bor_arom.atoms[ni].explicit_num_hydrogens = Some(1);
        }
        assert_eq!(CcAromaticityInfo::perceive(&bor_arom).aromatic_atoms.len(), 6);

        // Saturated single-bonded heteroatom rings (triaziridine, cyclic ozone, S6) must be rejected
        for ring in [
            make_ring(&[7, 7, 7], 1),
            make_ring(&[8, 8, 8], 1),
            make_ring(&[16, 16, 16, 16, 16, 16], 1),
        ] {
            let arom = CcAromaticityInfo::perceive(&ring);
            assert!(arom.aromatic_bonds.is_empty(), "saturated heteroatom ring must not be aromatic");
            assert!(arom.antiaromatic_bonds.is_empty(), "saturated heteroatom ring must not be antiaromatic");
        }

        // #7: CipNode per-parent grouping prevents lower-ranking parent's children leaking into higher parent
        let leaf = |z: i32| CipNode {
            z,
            mass_scaled: effective_cip_mass_scaled_for(z, 0),
            children: Vec::new(),
        };
        let node_a = CipNode {
            z: 6,
            mass_scaled: effective_cip_mass_scaled_for(6, 0),
            children: vec![
                leaf(8), // O with 0 children
                CipNode {
                    z: 6,
                    mass_scaled: effective_cip_mass_scaled_for(6, 0),
                    children: vec![leaf(17), leaf(1), leaf(1)], // CH2Cl
                },
                leaf(1),
            ],
        };
        let node_b = CipNode {
            z: 6,
            mass_scaled: effective_cip_mass_scaled_for(6, 0),
            children: vec![
                CipNode {
                    z: 8,
                    mass_scaled: effective_cip_mass_scaled_for(8, 0),
                    children: vec![leaf(1)], // OH
                },
                CipNode {
                    z: 6,
                    mass_scaled: effective_cip_mass_scaled_for(6, 0),
                    children: vec![leaf(1), leaf(1), leaf(1)], // CH3
                },
                leaf(1),
            ],
        };
        assert_eq!(node_a.cmp(&node_b), std::cmp::Ordering::Less);

        // #8: bent allene =C= has no implicit H or lone pair -> must NOT get E/Z; explicit-H imine DOES get E/Z
        let mut bent_allene = ChemMolecule::new();
        for (id, z, x, y) in [
            (1, 6, -14.4, 0.0),
            (2, 6, 0.0, 5.0), // bent central =C=
            (3, 6, 14.4, 0.0),
            (4, 17, -21.6, -12.47),
            (5, 9, -21.6, 12.47),
            (6, 53, 21.6, -12.47),
            (7, 35, 21.6, 12.47),
        ] {
            let mut a = ChemAtom::new(id, z);
            a.x = x;
            a.y = y;
            bent_allene.add_atom(a);
        }
        let b_db1 = bent_allene.add_bond(10, 0, 1, 2, BondDisplay::Solid);
        let b_db2 = bent_allene.add_bond(11, 1, 2, 2, BondDisplay::Solid);
        bent_allene.add_bond(12, 0, 3, 1, BondDisplay::Solid);
        bent_allene.add_bond(13, 0, 4, 1, BondDisplay::Solid);
        bent_allene.add_bond(14, 2, 5, 1, BondDisplay::Solid);
        bent_allene.add_bond(15, 2, 6, 1, BondDisplay::Solid);
        assert_eq!(compute_double_bond_cip_code(&bent_allene, b_db1), 0);
        assert_eq!(compute_double_bond_cip_code(&bent_allene, b_db2), 0);

        // Explicit-H imine: CH3-CH=N-H uses lone pair on N so H > lone pair resolves Z vs E
        for (h_y, expected) in [(-12.47_f64, 11u8), (12.47_f64, 10u8)] {
            let mut imine = ChemMolecule::new();
            for (id, z, x, y) in [
                (1, 6, -12.47, 7.2),
                (2, 6, 0.0, 0.0),
                (3, 7, 14.4, 0.0),
                (4, 1, 21.6, h_y),
            ] {
                let mut a = ChemAtom::new(id, z);
                a.x = x;
                a.y = y;
                imine.add_atom(a);
            }
            imine.add_bond(1, 0, 1, 1, BondDisplay::Solid);
            let db = imine.add_bond(2, 1, 2, 2, BondDisplay::Solid);
            imine.add_bond(3, 2, 3, 1, BondDisplay::Solid);
            assert_eq!(compute_double_bond_cip_code(&imine, db), expected);
        }

        // #9: 3D axial allene CIP uses right-handed 3D coords without negating Y and normalizes in 3D
        let make_3d_allene = |i_x: f64| {
            let mut m = ChemMolecule::new();
            m.has_3d_coords = true;
            for (id, z, x, y, zc) in [
                (1, 6, 0.0, 0.0, 1.0),   // end_a (front)
                (2, 6, 0.0, 0.0, 0.0),   // center
                (3, 6, 0.0, 0.0, -1.0),  // end_b (back)
                (4, 17, 0.0, 1.0, 1.5),  // Cl (high on front -> +y / 12 o'clock)
                (5, 9, 0.0, -1.0, 1.5),  // F (low on front -> -y / 6 o'clock)
                (6, 53, i_x, 0.0, -1.5), // I (high on back -> +x=3 o'clock -> P, -x=9 o'clock -> M)
                (7, 35, -i_x, 0.0, -1.5),
            ] {
                let mut a = ChemAtom::new(id, z);
                a.x = x;
                a.y = y;
                a.z_coord = zc;
                m.add_atom(a);
            }
            m.add_bond(1, 0, 1, 2, BondDisplay::Solid);
            m.add_bond(2, 1, 2, 2, BondDisplay::Solid);
            m.add_bond(3, 0, 3, 1, BondDisplay::Solid);
            m.add_bond(4, 0, 4, 1, BondDisplay::Solid);
            m.add_bond(5, 2, 5, 1, BondDisplay::Solid);
            m.add_bond(6, 2, 6, 1, BondDisplay::Solid);
            m
        };
        assert_eq!(compute_axial_allene_cip(&make_3d_allene(1.0), 1), Some('P'));
        assert_eq!(compute_axial_allene_cip(&make_3d_allene(-1.0), 1), Some('M'));

        // #10a: reject >4-coordinate centers in both 2D and 3D
        let mut p5 = ChemMolecule::new();
        let mut pc = ChemAtom::new(1, 15);
        pc.x = 0.0; pc.y = 0.0; pc.z_coord = 0.0;
        p5.add_atom(pc);
        for (i, (x, y, zc)) in [
            (1.0, 0.0, 0.0),
            (-0.5, 0.866, 0.0),
            (-0.5, -0.866, 0.0),
            (0.0, 0.0, 1.0),
            (0.0, 0.0, -1.0),
        ]
        .iter()
        .enumerate()
        {
            let mut a = ChemAtom::new((i + 2) as u32, 17);
            a.x = *x; a.y = *y; a.z_coord = *zc;
            p5.add_atom(a);
            let disp = if i == 0 { BondDisplay::WedgeBegin } else { BondDisplay::Solid };
            p5.add_bond((i + 1) as u32, 0, i + 1, 1, disp);
        }
        assert_eq!(analyze_tetrahedral_in_2d(&p5, 0), None);
        p5.has_3d_coords = true;
        assert_eq!(analyze_tetrahedral_in_3d(&p5, 0, false), None);

        // #10b: reject puckered 3-coordinate sp2 carbon in 3D
        let mut sp2_3d = ChemMolecule::new();
        sp2_3d.has_3d_coords = true;
        for (id, z, x, y, zc) in [
            (1, 6, 0.0, 0.0, 0.3),
            (2, 8, 1.0, 0.0, 0.0),
            (3, 17, -0.5, 0.866, 0.0),
            (4, 9, -0.5, -0.866, 0.0),
        ] {
            let mut a = ChemAtom::new(id, z);
            a.x = x; a.y = y; a.z_coord = zc;
            sp2_3d.add_atom(a);
        }
        sp2_3d.add_bond(1, 0, 1, 2, BondDisplay::Solid);
        sp2_3d.add_bond(2, 0, 2, 1, BondDisplay::Solid);
        sp2_3d.add_bond(3, 0, 3, 1, BondDisplay::Solid);
        assert_eq!(analyze_tetrahedral_in_3d(&sp2_3d, 0, false), None);

        // #10c: 3D pseudoasymmetric center resolves r/s via 3D sub_stereo_signature (no 2D wedges)
        let mut pseudo_3d = ChemMolecule::new();
        pseudo_3d.has_3d_coords = true;
        for (id, z, x, y, zc) in [
            (1, 6, -1.0, -1.0, 0.0),  // 0: C1
            (2, 6, 0.0, 0.0, 0.0),    // 1: C2 (pseudoasymmetric)
            (3, 6, 1.0, -1.0, 0.0),   // 2: C3 (mirror of C1)
            (4, 35, -2.0, -1.0, 1.0), // 3: Br on C1
            (5, 9, -2.0, -2.0, -1.0), // 4: F on C1
            (6, 17, 0.0, 1.0, 1.0),   // 5: Cl on C2
            (7, 35, 2.0, -1.0, 1.0),  // 6: Br on C3
            (8, 9, 2.0, -2.0, -1.0),  // 7: F on C3
        ] {
            let mut a = ChemAtom::new(id, z);
            a.x = x; a.y = y; a.z_coord = zc;
            pseudo_3d.add_atom(a);
        }
        pseudo_3d.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        pseudo_3d.add_bond(2, 1, 2, 1, BondDisplay::Solid);
        pseudo_3d.add_bond(3, 0, 3, 1, BondDisplay::Solid);
        pseudo_3d.add_bond(4, 0, 4, 1, BondDisplay::Solid);
        pseudo_3d.add_bond(5, 1, 5, 1, BondDisplay::Solid);
        pseudo_3d.add_bond(6, 2, 6, 1, BondDisplay::Solid);
        pseudo_3d.add_bond(7, 2, 7, 1, BondDisplay::Solid);
        let p_c1 = compute_tetrahedral_cip_code(&pseudo_3d, 0);
        let p_c3 = compute_tetrahedral_cip_code(&pseudo_3d, 2);
        assert!(p_c1 != p_c3 && (p_c1 == 2 || p_c1 == 3) && (p_c3 == 2 || p_c3 == 3));
        let p_c2 = compute_tetrahedral_cip_code(&pseudo_3d, 1);
        assert!(p_c2 == 4 || p_c2 == 5, "3D pseudoasymmetric center must be r/s (4/5), got {p_c2}");

        // #10d: CIP Rule 2 compares exact isotope mass vs standard atomic weight (79Br < natural Br < 81Br)
        let mut br_m = ChemMolecule::new();
        let mut bc = ChemAtom::new(1, 6); bc.x = 0.0; bc.y = 0.0;
        let mut bf = ChemAtom::new(2, 9); bf.x = 0.0; bf.y = 14.4;
        let mut br79 = ChemAtom::new(3, 35); br79.x = 14.4; br79.y = 0.0; br79.isotope = 79;
        let mut br_nat = ChemAtom::new(4, 35); br_nat.x = -14.4; br_nat.y = 0.0; // natural Br (~79.904)
        for a in [bc, bf, br79, br_nat] { br_m.add_atom(a); }
        br_m.add_bond(1, 0, 1, 1, BondDisplay::WedgeBegin);
        br_m.add_bond(2, 0, 2, 1, BondDisplay::Solid);
        br_m.add_bond(3, 0, 3, 1, BondDisplay::Solid);
        let mut br_m81 = br_m.clone();
        br_m81.atoms[2].isotope = 81;
        let c79 = compute_tetrahedral_cip_code(&br_m, 0);
        let c81 = compute_tetrahedral_cip_code(&br_m81, 0);
        assert!(
            matches!((c79, c81), (2, 3) | (3, 2)),
            "79Br (< natural Br) and 81Br (> natural Br) must give opposite CIP codes: ({c79}, {c81})"
        );
    }

    #[test]
    fn test_substructure_matcher_aromatic_functional_groups_and_wildcards() {
        // Kekulized benzene (C1=CC=CC=C1) and delocalized aromatic benzene (c1ccccc1)
        let mut benz_kek = ChemMolecule::new();
        let mut benz_arom = ChemMolecule::new();
        for i in 0..6u32 {
            benz_kek.add_atom(ChemAtom::new(i + 1, 6));
            benz_arom.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            let ord = if i % 2 == 0 { 2 } else { 1 };
            benz_kek.add_bond((i + 1) as u32, i, (i + 1) % 6, ord, BondDisplay::Solid);
            benz_arom.add_bond((i + 1) as u32, i, (i + 1) % 6, 6, BondDisplay::Solid);
        }

        // Aspirin (2-acetoxybenzoic acid): phenyl ring 0..=5, -C(=O)OH on 0 (6,7,8), -OC(=O)CH3 on 1 (9,10,11,12)
        let mut aspirin = benz_kek.clone();
        let c6 = aspirin.add_atom(ChemAtom::new(7, 6));
        let o7 = aspirin.add_atom(ChemAtom::new(8, 8));
        let o8 = aspirin.add_atom(ChemAtom::new(9, 8));
        let o9 = aspirin.add_atom(ChemAtom::new(10, 8));
        let c10 = aspirin.add_atom(ChemAtom::new(11, 6));
        let o11 = aspirin.add_atom(ChemAtom::new(12, 8));
        let c12 = aspirin.add_atom(ChemAtom::new(13, 6));
        aspirin.add_bond(7, 0, c6, 1, BondDisplay::Solid);
        aspirin.add_bond(8, c6, o7, 2, BondDisplay::Solid);
        aspirin.add_bond(9, c6, o8, 1, BondDisplay::Solid);
        aspirin.add_bond(10, 1, o9, 1, BondDisplay::Solid);
        aspirin.add_bond(11, o9, c10, 1, BondDisplay::Solid);
        aspirin.add_bond(12, c10, o11, 2, BondDisplay::Solid);
        aspirin.add_bond(13, c10, c12, 1, BondDisplay::Solid);

        // Naphthalene (fused 10-atom aromatic system, Kekulized)
        let mut naphth = ChemMolecule::new();
        for i in 0..10u32 {
            naphth.add_atom(ChemAtom::new(i + 1, 6));
        }
        // Ring 1: 0-1-2-3-4-5-0, Ring 2: 4-5-6-7-8-9-4
        let n_bonds = [
            (0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1),
            (5, 6, 1), (6, 7, 2), (7, 8, 1), (8, 9, 2), (9, 4, 1),
        ];
        for (bi, &(u, v, ord)) in n_bonds.iter().enumerate() {
            naphth.add_bond((bi + 1) as u32, u, v, ord, BondDisplay::Solid);
        }

        // Cyclohexane (saturated 6-ring)
        let mut cyc = ChemMolecule::new();
        for i in 0..6u32 {
            cyc.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            cyc.add_bond((i + 1) as u32, i, (i + 1) % 6, 1, BondDisplay::Solid);
        }

        // Both aromatic and Kekulized benzene match aspirin's phenyl ring and all 10 atoms of naphthalene
        assert_eq!(find_substructure_matches(&aspirin, &benz_arom), vec![0, 1, 2, 3, 4, 5]);
        assert_eq!(find_substructure_matches(&aspirin, &benz_kek), vec![0, 1, 2, 3, 4, 5]);
        assert_eq!(
            find_substructure_matches(&naphth, &benz_arom),
            vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
        );
        assert_eq!(
            find_substructure_matches(&naphth, &benz_kek),
            vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
        );
        assert!(!has_substructure(&cyc, &benz_arom));
        assert!(!has_substructure(&cyc, &benz_kek));

        // Non-aromatic C=C must NOT match aromatic benzene
        let mut alkene = ChemMolecule::new();
        alkene.add_atom(ChemAtom::new(1, 6));
        alkene.add_atom(ChemAtom::new(2, 6));
        alkene.add_bond(1, 0, 1, 2, BondDisplay::Solid);
        assert!(!has_substructure(&benz_arom, &alkene));
        assert!(!has_substructure(&benz_kek, &alkene));

        // Carboxylic acid fragment C(=O)O matches aspirin, not ethanol
        let mut cooh = ChemMolecule::new();
        cooh.add_atom(ChemAtom::new(1, 6));
        cooh.add_atom(ChemAtom::new(2, 8));
        cooh.add_atom(ChemAtom::new(3, 8));
        cooh.add_bond(1, 0, 1, 2, BondDisplay::Solid);
        cooh.add_bond(2, 0, 2, 1, BondDisplay::Solid);

        let mut ethanol = ChemMolecule::new();
        ethanol.add_atom(ChemAtom::new(1, 6));
        ethanol.add_atom(ChemAtom::new(2, 6));
        ethanol.add_atom(ChemAtom::new(3, 8));
        ethanol.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        ethanol.add_bond(2, 1, 2, 1, BondDisplay::Solid);

        assert!(has_substructure(&aspirin, &cooh));
        let cooh_hits = find_substructure_matches(&aspirin, &cooh);
        assert!(cooh_hits.contains(&c6) && cooh_hits.contains(&o7) && cooh_hits.contains(&o8));
        assert!(!has_substructure(&ethanol, &cooh));

        // Wildcard (z = 0) matches heteroatoms (heavy atoms only, not explicit H)
        let mut wildcard_q = ChemMolecule::new();
        wildcard_q.add_atom(ChemAtom::new(1, 6));
        wildcard_q.add_atom(ChemAtom::new(2, 0));
        wildcard_q.add_bond(1, 0, 1, 1, BondDisplay::Solid);

        let mut eth_with_h = ethanol.clone();
        let h_idx = eth_with_h.add_atom(ChemAtom::new(4, 1));
        eth_with_h.add_bond(3, 2, h_idx, 1, BondDisplay::Solid);
        let wild_hits = find_substructure_matches(&eth_with_h, &wildcard_q);
        assert_eq!(wild_hits, vec![0, 1, 2], "wildcard must match C and O heteroatom, not H");

        // Empty query and oversized query return empty / false
        let empty = ChemMolecule::new();
        assert!(find_substructure_matches(&aspirin, &empty).is_empty());
        assert!(!has_substructure(&aspirin, &empty));
        assert!(find_substructure_matches(&ethanol, &aspirin).is_empty());
        assert!(!has_substructure(&ethanol, &aspirin));
    }

    #[test]
    fn test_substructure_explicit_h_and_smarts_lite_primitives() {
        // 1. Explicit H-count enforcement in ChemMolecule-based find_substructure_matches (#4):
        // Aspirin has BOTH a carboxylic acid -C(=O)[OH] (1 H on O) and an ester -C(=O)O- (0 H on O).
        let mut aspirin = ChemMolecule::new();
        for i in 0..6u32 {
            aspirin.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            let ord = if i % 2 == 0 { 2 } else { 1 };
            aspirin.add_bond((i + 1) as u32, i, (i + 1) % 6, ord, BondDisplay::Solid);
        }
        let c6 = aspirin.add_atom(ChemAtom::new(7, 6)); // acid C
        let o7 = aspirin.add_atom(ChemAtom::new(8, 8)); // acid =O
        let o8 = aspirin.add_atom(ChemAtom::new(9, 8)); // acid -OH (1 H)
        let o9 = aspirin.add_atom(ChemAtom::new(10, 8)); // ester -O- (0 H)
        let c10 = aspirin.add_atom(ChemAtom::new(11, 6)); // ester C=O
        let o11 = aspirin.add_atom(ChemAtom::new(12, 8)); // ester =O
        let c12 = aspirin.add_atom(ChemAtom::new(13, 6)); // methyl C
        aspirin.add_bond(7, 0, c6, 1, BondDisplay::Solid);
        aspirin.add_bond(8, c6, o7, 2, BondDisplay::Solid);
        aspirin.add_bond(9, c6, o8, 1, BondDisplay::Solid);
        aspirin.add_bond(10, 1, o9, 1, BondDisplay::Solid);
        aspirin.add_bond(11, o9, c10, 1, BondDisplay::Solid);
        aspirin.add_bond(12, c10, o11, 2, BondDisplay::Solid);
        aspirin.add_bond(13, c10, c12, 1, BondDisplay::Solid);

        // Methyl acetate (ester only, NO -OH)
        let mut methyl_acetate = ChemMolecule::new();
        let ma_c0 = methyl_acetate.add_atom(ChemAtom::new(1, 6));
        let ma_c1 = methyl_acetate.add_atom(ChemAtom::new(2, 6));
        let ma_o2 = methyl_acetate.add_atom(ChemAtom::new(3, 8));
        let ma_o3 = methyl_acetate.add_atom(ChemAtom::new(4, 8));
        let ma_c4 = methyl_acetate.add_atom(ChemAtom::new(5, 6));
        methyl_acetate.add_bond(1, ma_c0, ma_c1, 1, BondDisplay::Solid);
        methyl_acetate.add_bond(2, ma_c1, ma_o2, 2, BondDisplay::Solid);
        methyl_acetate.add_bond(3, ma_c1, ma_o3, 1, BondDisplay::Solid);
        methyl_acetate.add_bond(4, ma_o3, ma_c4, 1, BondDisplay::Solid);

        // Query C(=O)[OH] with explicit_num_hydrogens = Some(1) on OH oxygen
        let mut acid_q = ChemMolecule::new();
        acid_q.add_atom(ChemAtom::new(1, 6));
        acid_q.add_atom(ChemAtom::new(2, 8));
        let mut oh = ChemAtom::new(3, 8);
        oh.explicit_num_hydrogens = Some(1);
        acid_q.add_atom(oh);
        acid_q.add_bond(1, 0, 1, 2, BondDisplay::Solid);
        acid_q.add_bond(2, 0, 2, 1, BondDisplay::Solid);

        let acid_hits = find_substructure_matches(&aspirin, &acid_q);
        assert_eq!(acid_hits, vec![c6, o7, o8], "C(=O)[OH] must match only the acid group, not the ester");
        assert!(
            !has_substructure(&methyl_acetate, &acid_q),
            "C(=O)[OH] must NOT match methyl acetate ester"
        );

        // 2. SMARTS-lite queries (#7)
        let q_acid = parse_smarts_query("C(=O)[OH]").unwrap();
        assert_eq!(find_smarts_matches(&aspirin, &q_acid), vec![c6, o7, o8]);
        assert!(!has_smarts(&methyl_acetate, &q_acid));

        // Open aromatic fragment `cc(O)` and phenolic `cc([OH])`
        let mut phenol = ChemMolecule::new();
        for i in 0..6u32 {
            phenol.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            phenol.add_bond((i + 1) as u32, i, (i + 1) % 6, if i % 2 == 0 { 2 } else { 1 }, BondDisplay::Solid);
        }
        let ph_o = phenol.add_atom(ChemAtom::new(7, 8));
        phenol.add_bond(7, 0, ph_o, 1, BondDisplay::Solid);

        let mut ethanol = ChemMolecule::new();
        ethanol.add_atom(ChemAtom::new(1, 6));
        ethanol.add_atom(ChemAtom::new(2, 6));
        ethanol.add_atom(ChemAtom::new(3, 8));
        ethanol.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        ethanol.add_bond(2, 1, 2, 1, BondDisplay::Solid);

        let q_arom_o = parse_smarts_query("cc(O)").unwrap();
        assert!(has_smarts(&phenol, &q_arom_o), "open aromatic cc(O) must match phenol");
        assert!(has_smarts(&aspirin, &q_arom_o), "open aromatic cc(O) must match aspirin ester-O on ring");
        assert!(!has_smarts(&ethanol, &q_arom_o), "open aromatic cc(O) must NOT match ethanol");

        let q_phenol_oh = parse_smarts_query("cc([OH])").unwrap();
        assert!(has_smarts(&phenol, &q_phenol_oh), "cc([OH]) must match phenol");
        assert!(!has_smarts(&aspirin, &q_phenol_oh), "cc([OH]) must NOT match acetylated aspirin");

        // Atom lists `[F,Cl,Br,I]` and `[O,S;H1]`
        let mut chlorobenzene = ChemMolecule::new();
        for i in 0..6u32 {
            chlorobenzene.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            chlorobenzene.add_bond((i + 1) as u32, i, (i + 1) % 6, if i % 2 == 0 { 2 } else { 1 }, BondDisplay::Solid);
        }
        let cl_idx = chlorobenzene.add_atom(ChemAtom::new(7, 17));
        chlorobenzene.add_bond(7, 0, cl_idx, 1, BondDisplay::Solid);

        let q_halo = parse_smarts_query("[F,Cl,Br,I]").unwrap();
        assert_eq!(find_smarts_matches(&chlorobenzene, &q_halo), vec![cl_idx]);
        assert!(!has_smarts(&aspirin, &q_halo));

        let q_os_h1 = parse_smarts_query("[O,S;H1]").unwrap();
        assert_eq!(find_smarts_matches(&aspirin, &q_os_h1), vec![o8]);
        assert!(!has_smarts(&methyl_acetate, &q_os_h1));

        // Ring membership `[#6;R]`, `[#6;!R]`, `[r6]`, `[R2]` (naphthalene bridgeheads)
        let q_ring_c = parse_smarts_query("[#6;R]").unwrap();
        assert_eq!(find_smarts_matches(&aspirin, &q_ring_c), vec![0, 1, 2, 3, 4, 5]);
        let q_acyc_c = parse_smarts_query("[#6;!R]").unwrap();
        assert_eq!(find_smarts_matches(&aspirin, &q_acyc_c), vec![c6, c10, c12]);
        let q_r6 = parse_smarts_query("[r6]").unwrap();
        assert_eq!(find_smarts_matches(&aspirin, &q_r6), vec![0, 1, 2, 3, 4, 5]);
        let q_r5 = parse_smarts_query("[r5]").unwrap();
        assert!(!has_smarts(&aspirin, &q_r5));

        // Indole: 6-ring fused to 5-ring -> bridgeheads match both r5 & r6 & R2!
        let mut indole = ChemMolecule::new();
        for i in 0..9u32 {
            let z = if i == 6 { 7 } else { 6 };
            let mut a = ChemAtom::new(i + 1, z);
            if i == 6 {
                a.explicit_num_hydrogens = Some(1);
            }
            indole.add_atom(a);
        }
        let indole_bonds = [
            (0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1),
            (4, 6, 1), (6, 7, 1), (7, 8, 2), (8, 5, 1),
        ];
        for (bi, &(u, v, ord)) in indole_bonds.iter().enumerate() {
            indole.add_bond((bi + 1) as u32, u, v, ord, BondDisplay::Solid);
        }
        assert_eq!(find_smarts_matches(&indole, &parse_smarts_query("[R2]").unwrap()), vec![4, 5]);
        assert_eq!(find_smarts_matches(&indole, &parse_smarts_query("[r5;r6]").unwrap()), vec![4, 5]);
        assert_eq!(find_smarts_matches(&indole, &parse_smarts_query("[nH]").unwrap()), vec![6]);

        // Kekulé benzene convenience (`C1=CC=CC=C1`) + degree/connectivity (`[D3]`, `[X4]`) + any bond `~`
        let q_kek = parse_smarts_query("C1=CC=CC=C1").unwrap();
        assert_eq!(find_smarts_matches(&aspirin, &q_kek), vec![0, 1, 2, 3, 4, 5]);
        assert_eq!(find_smarts_matches(&aspirin, &parse_smarts_query("[#6;D3]").unwrap()), vec![0, 1, c6, c10]);
        assert_eq!(find_smarts_matches(&aspirin, &parse_smarts_query("[#6;X4]").unwrap()), vec![c12]);
        assert!(has_smarts(&chlorobenzene, &parse_smarts_query("c~[F,Cl,Br,I]").unwrap()));

        // Invalid SMARTS returns Err cleanly
        assert!(parse_smarts_query("").is_err());
        assert!(parse_smarts_query("[foo]").is_err());
        assert!(parse_smarts_query("c1ccc").is_err());
        assert!(parse_smarts_query("[!").is_err());
    }

    #[test]
    fn test_full_audit_chem_regressions() {
        // 1. SMARTS `[Ar6]` parses as Aliphatic + 6-ring (not Argon), `[!13C]` negates isotope (not C),
        //    and `[2H]` matches ChiralCraft Deuterium pseudoatom (z=225).
        let mut cyc6 = ChemMolecule::new();
        for i in 0..6u32 {
            cyc6.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            cyc6.add_bond((i + 1) as u32, i, (i + 1) % 6, 1, BondDisplay::Solid);
        }
        assert_eq!(
            find_smarts_matches(&cyc6, &parse_smarts_query("[Ar6]").unwrap()),
            vec![0, 1, 2, 3, 4, 5]
        );

        let mut c13_c12 = ChemMolecule::new();
        let mut c13 = ChemAtom::new(1, 6);
        c13.isotope = 13;
        c13_c12.add_atom(c13);
        c13_c12.add_atom(ChemAtom::new(2, 6));
        c13_c12.add_atom(ChemAtom::new(3, 8));
        c13_c12.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        c13_c12.add_bond(2, 1, 2, 1, BondDisplay::Solid);
        assert_eq!(
            find_smarts_matches(&c13_c12, &parse_smarts_query("[!13C]").unwrap()),
            vec![1],
            "[!13C] must match non-13C carbon (idx 1), not oxygen (idx 2)"
        );

        let mut cd_mol = ChemMolecule::new();
        cd_mol.add_atom(ChemAtom::new(1, 6));
        cd_mol.add_atom(ChemAtom::new(2, 225)); // Deuterium pseudoatom
        cd_mol.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        assert_eq!(
            find_smarts_matches(&cd_mol, &parse_smarts_query("[2H]").unwrap()),
            vec![1]
        );

        // 2. Forcefield C-D bond length uses H covalent radius (~1.07 Å), not unknown-metal 2.0 Å,
        //    and measure_distance_angstrom rejects NaN coords cleanly.
        let mut cd_3d = cd_mol.clone();
        cd_3d.atoms[1].x = 25.0;
        let (opt_cd, _) = optimize_geometry_3d(&cd_3d, 150);
        let d_cd = measure_distance_angstrom(&opt_cd, 0, 1).unwrap();
        assert!(
            (0.95..=1.20).contains(&d_cd),
            "Optimized C-D bond must be ~1.07 Å, got {d_cd:.3} Å"
        );
        let mut nan_mol = cd_mol.clone();
        nan_mol.atoms[0].x = f64::NAN;
        assert!(measure_distance_angstrom(&nan_mol, 0, 1).is_none());

        // 3. Polymer metrics stay finite under Inf/NaN inputs
        let poly = compute_polymer_metrics(
            &cyc6,
            "CC",
            f64::INFINITY,
            f64::NAN,
            f64::INFINITY,
            f64::NAN,
            f64::NAN,
            CopolymerTopology::Random,
        );
        assert!(poly.mn.is_finite() && poly.mw.is_finite() && poly.weight_frac_a.is_finite());

        // 4. Deuterated carboxylic acid R-COOD recognized by ionizable sites & IR (not misclassified as ester)
        let mut acod = ChemMolecule::new();
        acod.add_atom(ChemAtom::new(1, 6)); // CH3
        acod.add_atom(ChemAtom::new(2, 6)); // C=O
        acod.add_atom(ChemAtom::new(3, 8)); // =O
        acod.add_atom(ChemAtom::new(4, 8)); // -O-D
        acod.add_atom(ChemAtom::new(5, 225)); // D
        acod.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        acod.add_bond(2, 1, 2, 2, BondDisplay::Solid);
        acod.add_bond(3, 1, 3, 1, BondDisplay::Solid);
        acod.add_bond(4, 3, 4, 1, BondDisplay::Solid);
        let sites = detect_ionizable_sites(&acod);
        assert!(sites.iter().any(|s| s.label == "Carboxylic Acid"), "R-COOD must detect Carboxylic Acid site");
        let ir = predict_ir_spectrum(&acod);
        assert!(
            ir.bands.iter().any(|b| b.assignment.contains("Carboxylic Acid C=O")),
            "R-COOD must be classified as Carboxylic Acid C=O, not Ester"
        );
        assert!(!ir.to_jcamp_dx("Line1\n##END=", &IrRenderParams::default(), 32).contains("##TITLE=Line1\n##END="));
        let empty_ir = predict_ir_spectrum(&ChemMolecule::new());
        assert!(empty_ir.report_text.contains("no diagnostic IR bands"));
        assert!(pick_ir_peaks(&[(1000.0, f64::NAN); 8], 0.1, 5).is_empty());

        // 5. Deuterated aldehyde still triggers Brenk Aldehyde alert; empty HRMS has 0 peaks; NaN R stays finite
        let mut ald = ChemMolecule::new();
        ald.add_atom(ChemAtom::new(1, 6));
        ald.add_atom(ChemAtom::new(2, 6));
        ald.add_atom(ChemAtom::new(3, 8));
        ald.add_atom(ChemAtom::new(4, 225));
        ald.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        ald.add_bond(2, 1, 2, 2, BondDisplay::Solid);
        ald.add_bond(3, 1, 3, 1, BondDisplay::Solid);
        assert!(detect_structural_alerts(&ald).iter().any(|a| a.name.contains("Aldehyde")));
        let empty_hrms = simulate_hrms(&ChemMolecule::new(), "[M+H]+");
        assert!(empty_hrms.peaks.is_empty() && empty_hrms.adducts.is_empty());
        let hrms_ok = simulate_hrms(&acod, "[M+H]+");
        let prof = hrms_ok.simulate_profile(f64::NAN, 16);
        assert!(prof.iter().all(|(x, y)| x.is_finite() && y.is_finite()));

        // 6. NMR simulate_spectrum guards zero freq_mhz; systematic IUPAC handles `2-cyclopropylcyclohexanol`
        let mut nmr = predict_1h_nmr(&acod);
        nmr.freq_mhz = 0.0;
        assert!(nmr.simulate_spectrum(0.0, 12.0, 64).iter().all(|(x, y)| x.is_finite() && y.is_finite()));
        let dict = NameDictionary::with_builtins();
        assert!(
            dict.name_to_smiles("2-cyclopropylcyclohexanol").is_ok(),
            "2-cyclopropylcyclohexanol must resolve via rfind('cyclo')"
        );
    }

    #[test]
    fn test_v121_delta_smarts_and_substructure_fixes() {
        // 1. Charge & isotope overflow bounds reject extreme values cleanly instead of panicking/wrapping
        assert!(parse_smarts_query("[C-2147483648]").is_err());
        assert!(parse_smarts_query("[C+2147483648]").is_err());
        assert!(parse_smarts_query("[C+99999999999999999999]").is_err());
        assert!(parse_smarts_query("[C-33]").is_err());
        assert!(parse_smarts_query("[1001C]").is_err());
        assert!(parse_smarts_query("[99999999999999999999C]").is_err());
        assert!(parse_smarts_query("[C+2]").is_ok());
        assert!(parse_smarts_query("[13C]").is_ok());

        // 2. Explicit-H targets must not false-match heavy-only queries like [!#6], [R0], [H0], [D1], [!R]
        let mut ch3oh = ChemMolecule::new();
        let c0 = ch3oh.add_atom(ChemAtom::new(1, 6));
        let o1 = ch3oh.add_atom(ChemAtom::new(2, 8));
        let h2 = ch3oh.add_atom(ChemAtom::new(3, 1));
        let d3 = ch3oh.add_atom(ChemAtom::new(4, 225));
        let t4 = ch3oh.add_atom(ChemAtom::new(5, 226));
        ch3oh.add_bond(1, c0, o1, 1, BondDisplay::Solid);
        ch3oh.add_bond(2, o1, h2, 1, BondDisplay::Solid);
        ch3oh.add_bond(3, c0, d3, 1, BondDisplay::Solid);
        ch3oh.add_bond(4, c0, t4, 1, BondDisplay::Solid);
        assert_eq!(find_smarts_matches(&ch3oh, &parse_smarts_query("[!#6]").unwrap()), vec![o1]);
        assert_eq!(find_smarts_matches(&ch3oh, &parse_smarts_query("[R0]").unwrap()), vec![c0, o1]);
        assert_eq!(find_smarts_matches(&ch3oh, &parse_smarts_query("[!R]").unwrap()), vec![c0, o1]);
        assert_eq!(find_smarts_matches(&ch3oh, &parse_smarts_query("[D1]").unwrap()), vec![c0, o1]);
        assert!(find_smarts_matches(&ch3oh, &parse_smarts_query("[H0]").unwrap()).is_empty());
        assert_eq!(find_smarts_matches(&ch3oh, &parse_smarts_query("[#1]").unwrap()), vec![h2, d3, t4]);
        assert_eq!(find_smarts_matches(&ch3oh, &parse_smarts_query("[2H]").unwrap()), vec![d3]);

        // 3. [!2H] parses as Element(H) + Not(Isotope(2)), matching H and T but not D or C/O
        assert_eq!(find_smarts_matches(&ch3oh, &parse_smarts_query("[!2H]").unwrap()), vec![h2, t4]);

        // 4. [cHr6], [NHr5], [CHr6], [Rr6], [Rc] parse and match properly
        let mut pyrrole = ChemMolecule::new();
        for i in 0..5u32 {
            let z = if i == 0 { 7 } else { 6 };
            let mut a = ChemAtom::new(i + 1, z);
            if i == 0 {
                a.explicit_num_hydrogens = Some(1);
            }
            pyrrole.add_atom(a);
        }
        pyrrole.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        pyrrole.add_bond(2, 1, 2, 2, BondDisplay::Solid);
        pyrrole.add_bond(3, 2, 3, 1, BondDisplay::Solid);
        pyrrole.add_bond(4, 3, 4, 2, BondDisplay::Solid);
        pyrrole.add_bond(5, 4, 0, 1, BondDisplay::Solid);

        let mut pyrrolidine = ChemMolecule::new();
        for i in 0..5u32 {
            pyrrolidine.add_atom(ChemAtom::new(i + 1, if i == 0 { 7 } else { 6 }));
        }
        for i in 0..5usize {
            pyrrolidine.add_bond((i + 1) as u32, i, (i + 1) % 5, 1, BondDisplay::Solid);
        }
        assert_eq!(find_smarts_matches(&pyrrolidine, &parse_smarts_query("[NHr5]").unwrap()), vec![0]);

        let mut benz = ChemMolecule::new();
        for i in 0..6u32 {
            benz.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            benz.add_bond((i + 1) as u32, i, (i + 1) % 6, if i % 2 == 0 { 2 } else { 1 }, BondDisplay::Solid);
        }
        assert_eq!(find_smarts_matches(&benz, &parse_smarts_query("[cHr6]").unwrap()), vec![0, 1, 2, 3, 4, 5]);
        assert_eq!(find_smarts_matches(&benz, &parse_smarts_query("[Rr6]").unwrap()), vec![0, 1, 2, 3, 4, 5]);
        assert_eq!(find_smarts_matches(&benz, &parse_smarts_query("[Rc]").unwrap()), vec![0, 1, 2, 3, 4, 5]);
        assert!(find_smarts_matches(&pyrrole, &parse_smarts_query("[cHr6]").unwrap()).is_empty());

        let mut methylcyclohexane = ChemMolecule::new();
        for i in 0..7u32 {
            methylcyclohexane.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..6usize {
            methylcyclohexane.add_bond((i + 1) as u32, i, (i + 1) % 6, 1, BondDisplay::Solid);
        }
        methylcyclohexane.add_bond(7, 0, 6, 1, BondDisplay::Solid);
        assert_eq!(find_smarts_matches(&methylcyclohexane, &parse_smarts_query("[CHr6]").unwrap()), vec![0]);

        // 5. Implicit aromatic-aromatic bond matches biphenyl exocyclic single bond, while explicit `:` does not
        let mut biphenyl = ChemMolecule::new();
        for i in 0..12u32 {
            biphenyl.add_atom(ChemAtom::new(i + 1, 6));
        }
        for r in 0..2usize {
            let off = r * 6;
            for i in 0..6usize {
                biphenyl.add_bond((off + i + 1) as u32, off + i, off + (i + 1) % 6, if i % 2 == 0 { 2 } else { 1 }, BondDisplay::Solid);
            }
        }
        biphenyl.add_bond(13, 0, 6, 1, BondDisplay::Solid);
        let q_biaryl = parse_smarts_query("c1ccccc1c2ccccc2").unwrap();
        assert_eq!(find_smarts_matches(&biphenyl, &q_biaryl).len(), 12);
        let q_biaryl_arom = parse_smarts_query("c1ccccc1:c2ccccc2").unwrap();
        assert!(find_smarts_matches(&biphenyl, &q_biaryl_arom).is_empty());

        // 6. Multi-ring & long-chain targets do not drop matched atoms after 64 automorphisms
        let mut seven_ph = ChemMolecule::new();
        let mut next_bid = 1u32;
        for r in 0..7usize {
            let off = r * 6;
            for i in 0..6usize {
                seven_ph.add_atom(ChemAtom::new((off + i + 1) as u32, 6));
            }
            for i in 0..6usize {
                seven_ph.add_bond(next_bid, off + i, off + (i + 1) % 6, if i % 2 == 0 { 2 } else { 1 }, BondDisplay::Solid);
                next_bid += 1;
            }
        }
        assert_eq!(find_smarts_matches(&seven_ph, &parse_smarts_query("c1ccccc1").unwrap()).len(), 42);
        assert_eq!(find_substructure_matches(&seven_ph, &benz).len(), 42);

        let mut chain70 = ChemMolecule::new();
        for i in 0..70u32 {
            chain70.add_atom(ChemAtom::new(i + 1, 6));
        }
        for i in 0..69usize {
            chain70.add_bond((i + 1) as u32, i, i + 1, 1, BondDisplay::Solid);
        }
        let mut ethane = ChemMolecule::new();
        ethane.add_atom(ChemAtom::new(1, 6));
        ethane.add_atom(ChemAtom::new(2, 6));
        ethane.add_bond(1, 0, 1, 1, BondDisplay::Solid);
        assert_eq!(find_smarts_matches(&chain70, &parse_smarts_query("CC").unwrap()).len(), 70);
        assert_eq!(find_substructure_matches(&chain70, &ethane).len(), 70);
    }
}
