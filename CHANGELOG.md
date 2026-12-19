# Changelog

All notable changes to **ChiralCraft** are documented in this file.

## [1.2.1] - 2026-12-19

### Added
- **SMARTS-Lite Pure-Rust Substructure Engine**: Upgraded offline substructure search across Canvas (`Ctrl+Shift+S`), Virtual Screening, CLI `screen`, and MCP with SMARTS-lite primitives — `[OH]`/`[NH2]`/`[OH0]` hydrogen counts, `[F,Cl,Br,I]`/`[O,S;H1]` atom lists & logic, `[R]`/`[!R]`/`[R0]`/`[R2]`/`[r5]`/`[r6]` ring queries, `[D3]`/`[X4]` connectivity, `[!#6]` negation, `~` wildcard bonds, open aromatic fragments (`cc(O)`, `cc([OH])`), and Kekulé SMILES convenience (`C1=CC=CC=C1`).
- **MCP Server Parity (21 Tools)**: Added `substructure_search` (SMILES and/or `.sdf`/`.smi`/`.csv` libraries with `lipinski_only` & `no_pains_only`) and `green_chemistry_metrics` (`%AE`, `%RME`, Sheldon E-Factor, PMI) to `chiralcraft --mcp`, plus offline InChIKey output in `analyze_smiles`.
- **CLI `screen` Filtering & JSON Export**: Extended `chiralcraft screen <LIB.smi|csv|sdf>` with `--substruct <SMARTS>`, `--lipinski`, `--no-pains`, and `--json`, and added `--flag=val` + unknown-flag validation to `hrms` and `quantum-in`.

### Fixed
- **Canonical Connectivity InChI & Honest Offline InChIKey Labeling**: Rewrote `molecule_to_inchi` with Weisfeiler–Lehman + individualization-refinement canonical numbering (strictly invariant to SMILES atom ordering), IUPAC-style branched `/c` and compressed `/h` layers, lossless disconnected-fragment `,` round-tripping, and clear `InChIKey (offline)` labels + tooltips pointing to PubChem/ChEMBL for verified stereo/tautomer InChIKeys.
- **Crash-Recovery Autosave Isolation & Dirty-on-Restore**: Scoped autosave snapshots per session (`s{pid}_{ts}_{seq}_tab_{id}.cdxml`) so restarted sessions never overwrite or delete prior crashed snapshots, marked restored tabs dirty (with immediate new-session snapshot protection), and scoped Restore/Dismiss cleanup strictly to banner paths.
- **Stoichiometry Grid Green Chemistry Yield Accuracy**: Synchronized the top `Yield:` control with Product table rows and passed theoretical 100%-yield product mass into `compute_green_chem_metrics`, eliminating double-counted yields in RME and E-Factor.
- **Headless/Minimal Linux `SaveEditablePng` Fallback & Tab Targeting**: Routed `DialogOutcome::Unavailable` to `fallback_export_path` (matching `SaveText`) and bound async PNG export to its originating `tab_id`.
- **Full-Codebase Chemistry, Isotope & UI Hardening**: Fixed Deuterium/Tritium (`z = 225/226`) handling across 3D UFF-lite (`cov_rad = 0.31 Å`), ionizable sites (`R-COOD`), Brenk aldehyde alerts (`R-CD=O`), FT-IR (`R-COOD` carbonyl classification), NMR heavy neighbors, SMARTS `[2H]`/`[3H]`, and `.xyz` export (`D`/`T`); fixed SMARTS `[Ar6]` & `[!13C]`, systematic IUPAC `rfind("cyclo")` + cycloalkyl substituents (`2-cyclopropylcyclohexanol`), arrow-key nudge shifting `aromatic_circles`, `:substruct` empty-arg palette command, JCAMP-DX title newline sanitization & multi-DUP line cap, empty-molecule HRMS, and `NaN`/`Inf` guards across polymer, HRMS, NMR, forcefield, and IR peak picking.

## [1.2.0] - 2026-12-11

### Added
- **Offline Substructure Search & Canvas Highlighting**: Added a pure-Rust bounded subgraph isomorphism matcher (`find_substructure_matches` / `has_substructure`) with aromatic/Kekulized equivalence and wildcard support, wired into `Search > Find Substructure (SMILES)...`, Command Palette `:substruct <SMILES>`, emerald canvas atom halos, and Virtual Screening library filtering.
- **Non-Blocking Async Native OS File Dialogs**: Moved all GUI native Open/Save/Export file pickers (`PendingFileDialog`) onto background threads with instant `egui` repaint wakeups, eliminating UI-thread freezes while browsing files on Linux, macOS, and Windows.
- **Crash-Safe Debounced Autosave Recovery**: Automatically writes atomic lossless `.cdxml` recovery snapshots for dirty tabs every 15 seconds (`~/.config/chiralcraft/autosave/`), cleans them up on normal save/close/exit, and presents a non-blocking `Restore All` / `Dismiss` banner on next launch if unsaved work is recovered.
- **Non-Molecule Canvas Selection & Editing**: Clicking arrows, curves, graphics, tables, TLC plates, energy profiles, or gel plates with `Marquee`/`Lasso` highlights them with a cyan selection frame, enabling `Delete`/`Backspace` (with Undo), arrow-key nudging, `Escape` deselection, and double-click inspection (`Object Inspector` / `Energy Profile`).
- **Green Chemistry Metrics in Stoichiometry Grid**: Added live **% Atom Economy**, **% Reaction Mass Efficiency (RME)**, and **E-Factor** calculations with an interactive `Yield %` control.
- **Copyable IUPAC InChIKey Across GUI & CLI**: Surfaced the 27-character IUPAC InChIKey with 1-click copy in the Right Studio Dock `Props` tab, floating `Analysis` palette, and `chiralcraft analyze` CLI output.

### Changed
- **Automated Release Notes & Node 24 Actions**: Updated `.github/workflows/release.yml` to extract versioned release notes directly from `CHANGELOG.md` and upgraded CI/Release workflows to `actions/checkout@v6`, `actions/upload-artifact@v7`, and `actions/download-artifact@v8`.
- **Documentation Sync**: Updated `README.md` and `docs/ARCHITECTURE.md` to reflect the current 518 curated nicknames, 43 dialogs, and 246 workspace tests.

## [1.1.2] - 2026-12-11

### Fixed
- **Full GUI Interactability, Navigation & Dark-Theme Polish**:
  - Added full-screen `Order::Foreground` modal backdrops and `Escape` dismissal across all 42 modal dialogs, active canvas drags, and flyouts, plus `Enter` submission on single-line dialogs and menu/popup shortcut guards so canvas hotkeys never bleed through open menus or dialogs.
  - Enabled `Marquee`/`Lasso` dragging (with Undo/Redo) and `Eraser` sweep across all non-molecule canvas objects (arrows, curves, graphics, tables, TLC plates, energy profiles, gel plates, and aromatic circles), aligned caption hit-testing with text alignment, added double-click caption editing, fixed click-outside commit on inline atom editing, and fixed `Hover + Enter` inline editor framing.
  - Fixed MDI navigation (minimized strips remain reachable above maximized tabs, clipped titlebars, scrollbar track clicks, anchored un-maximize dragging, and unified tab switching) and cached right-click OS clipboard probing.
  - Removed hardcoded light `CD_WINDOW_BG` overrides across toolbars, status bar, and 18+ floating palettes/studios so `DarkChrome` and `DarkSlide` themes are crisp and readable throughout; added scroll areas and responsive layouts across all constrained floating studios, tables, NMR/HRMS/UV-Vis plots, Command Palette, and PubChem/ChEMBL Search.
  - Fixed 3D Viewer dihedral angle sign, crystallographic axis snaps, CPK picking radius, Light-Stage contrast, per-tab unit cells, and `Play 3D` vibrational animation persistence; exposed live QC job spinner & `Cancel` across ORCA/Gaussian/DFT-Dock xTB runs and enabled empty-canvas Quantum/Exp IR plotting.
- **Chemistry, Spectroscopy & Cheminformatics Accuracy**:
  - Fixed Radical / Lone-Pair `1 ↔ 2` GUI encoding alignment, benzene/aromatic alternate Kekulé resonance (`kekulize_aromatic_bonds_excluding`), dekekulized (`order == 6`) 5-ring heterocycle/Cp⁻/tropylium aromaticity, UFF-lite aromatic/dative bond orders and flat-ring puckering, CIP `spheres()` parent grouping / 3D / Rule-2 stereochemistry, isotope formula formatting, radioactive exact masses, and pH/tautomer/stereoisomer/resonance edge cases.
  - Hardened IUPAC naming & Name→SMILES (`tetra`, multipliers, `o-/m-/p-`, bond-order substituents, amine/amide/ester/enone/isomer/disconnected guards, alphabetical tie-breaking), ¹H/¹³C/2D NMR (WL aromatic symmetry & ring-restricted shifts), FT-IR, UV-Vis, MedChem CNS MPO basic-pKa & D/T handling, 18e⁻ Green CBC ligand classification, polymer BigSMILES, ELN monoisotopic `[M+H]+` SI text, and molarity/assay reagent volume calculations (`n-BuLi`, `NaH`, `m-CPBA`).
  - Cleaned 19 scraped sample-document titles from shipped nicknames and fixed `Moz`, `DNP`, `Dmt`, `Histidine` SMILES, reversed/prefixed nickname expansion, and moved-molecule contraction.
- **File Interchange, Security & MCP Reliability**:
  - Added pre-allocation PNG dimension/memory guards in `decode_png_rgba`, O(`n`) mobile-H clamping in InChI parsing, HTTPS-only `curl` redirects, and `zenity`/`kdialog` fallback separation on Linux/Windows/macOS.
  - Fixed IUPAC InChIKey `/q` & short-`minor` doubling, isotope-neutral InChI main formula, InChI `/h`/`/q`/bond-order perception & `.inchi` loading, binary CDX `CDXPoint3D` `(z, y, x)` byte order & CDX↔CDXML round-trip fidelity, lossy `Save As` detection for `.cdx`/`.cds`/`.xyz`/`.smi`, physical 3D distance scaling (`1.50 Å`) & PDB `CONECT` preservation, Gaussian `Def2TZVP` & local xTB spin-multiplicity parity, 5-column G98/xTB & Molden parsing, JCAMP-DX `(XYM..XYM)`/`$$`/DIFDUP parsing, `.rxn` arrow round-trip, SVG/PNG/PDF/EMF/EPS/SLN/TGF/SKC/CML rendering & round-trips (including `gel_plates` inside `DocumentScene`), and MCP JSON-RPC 2.0 validation + SMILES search mode.

## [1.1.1] - 2026-11-27

### Added
- **Cross-Platform Native OS File Dialogs**: Zero-dependency native Open/Save dialogs (`zenity`/`kdialog` on Linux/FreeBSD, `osascript` on macOS, PowerShell `System.Windows.Forms` on Windows) across Open, Insert File, Save As, Quantum Deck export/import, FT-IR SVG/`.jdx`/`.csv`/QC/experimental overlays, LaTeX `.tex`, Virtual Screening `.sdf`, Stoichiometry `.csv`, and JCAMP-DX NMR overlays — removing all hardcoded `/tmp/chiralcraft-*` UI export buttons/paths.
- **Retrosynthesis Discoverability & Starter Examples**: Promoted Retrosynthesis, Multi-Spectroscopy, MedChem Scorecard, and Quantum Chemistry to top-level `Structure` menu entries; kept Quick Studio buttons visible in the Right Studio Dock `Props` tab even on a blank canvas; added automatic disconnection analysis on open/edit and 1-click starter targets (`Acetanilide`, `Aspirin`, `Biphenyl`, `Sulfanilamide`), plus a Quick Start guide and step-by-step Retrosynthesis documentation in `README.md` and `docs/FEATURES.md`.

### Fixed
- **Window & Studio Dock Layout Polish**: Rendered the Right Studio Dock before `CentralPanel` and constrained all floating studio windows (`3D Viewer`, `Multi-Spectroscopy`, `Retrosynthesis`, `Quantum`, `MedChem`, `HRMS`, `Markush`, `Isomers`, `Organometallic`, `Energy Profile`, `ELN/GHS`, `LaTeX`, `Screening`, `Object Inspector`, `Compare Documents`) to the workspace area so floating windows never overlap the right dock; new document tabs now start maximized with a clean full-bleed canvas.
- **Non-Overlapping On-Canvas NMR `δ` Badges & Retrosynthesis Schemes**: Replaced fixed-offset NMR shift labels with outward radial placement and 2D atom/badge collision repulsion, and sized retrosynthesis `⇒` arrows dynamically to fit reaction titles without overlapping synthons.
- **Bridged-Cage & Macrocycle IUPAC Naming**: Added exact graph-topology recognition for `adamantane`, `norbornane`, `cubane`, `bicyclo[2.2.2]octane`, `decahydronaphthalene (decalin)`, `18-crown-6`, and `porphine`.

## [1.1.0] - 2026-11-27

### Added
- **Multi-Backend FT-IR Studio**: Unified `IrPrediction` engine supporting Instant Rules (expanded with ring-strained carbonyls, anhydrides, aldehyde Fermi doublets, primary/secondary `NH₂` doublets, terminal alkynes, benzene OOP patterns, alkene OOP wags, `P=O`, `S–H`, `Si–O`, and `M–C≡O`), local async **GFN2-xTB / GFN-FF** (`--ohess`), **ORCA**, and **Gaussian** harmonic frequency runners with SMILES/method caching and safe GNOME `/usr/bin/orca` rejection.
- **Full Quantum Vibrational & Normal-Mode Parsers**: Parse harmonic frequencies, `km/mol` IR intensities, symmetry labels, imaginary mode counts, and `3N` Cartesian normal-mode displacements from **ORCA `.out`** (`VIBRATIONAL FREQUENCIES` + `IR SPECTRUM` + `NORMAL MODES`), **Gaussian `.log`** (including `HPModes` deduplication), **xTB `g98.out` / `vibspectrum`**, and **Molden `.molden`** files.
- **3D Normal-Mode Vibration Animation**: Play/pause live harmonic normal-mode vibrations in the 3D Viewer with adjustable amplitude and displacement vector arrows.
- **Experimental IR Overlay & Quantitative Matching**: Full IUPAC JCAMP-DX **ASDF** decoder (`AFFN`, `PAC`, `SQZ`, `DIF` checkpointing, `DUP`), `MICROMETERS` → `cm⁻¹` conversion, `%T` ↔ `Absorbance` preservation, 2-column `.csv`/`.tsv`/`.dpt`/`.txt` lab IR importer, optional NIST Chemistry WebBook `.jdx` lookup, live **HQI %** & **Pearson r** comparison, experimental peak picking, scroll-wheel zoom, and SVG/`.jdx`/`.csv` export.
- **Pure-Rust Explicit-H 3D Builder**: Automatically materializes 3D hydrogens + UFF pre-optimization for ORCA, Gaussian, and xTB input decks, plus a cached DFT deck preview and optional `--features ml-ir` backend trait seam.
- **MCP Server (19 Tools)**: Enriched `parse_quantum_output` with intensities & imaginary modes, and added `parse_jcamp_ir` and `run_xtb_ir`.

### Fixed
- **Core 2D Canvas Drawing UX**:
  - Ring (`Benzene`, `Cyclohexane`, etc.) and Chair tools now work on both click and drag (drag-to-rotate / drag-to-pick fusion side with anti-overlap flipping and bay atom auto-welding) with live hover and drag ghost previews.
  - Bond dragging auto-merges when the fixed-length/fixed-angle snapped endpoint lands on an existing atom, closing rings bond-by-bond cleanly with zero duplicate overlapping carbons.
  - Clicking atoms with Solid Bond now alternates trans zig-zag along chains and bisects the widest angular gap on 2-/3-/4-coordinate centers instead of curling or overlapping.
  - Acyclic Chain tool now attaches directly to existing atoms instead of stamping a disconnected fragment.
  - Clicking existing bonds with Wedge, HashWedge, HollowWedge, or Dative tools flips bond direction (`Begin ↔ End`); clicking a double bond with DoubleBond cycles alignment.
  - Double-clicking an atom with Marquee, Lasso, or Text opens inline atom editing immediately.
  - Dragging with Eraser sweeps and erases atoms/bonds in a single Undo step.
  - Added single-atom vertex dragging (with auto-weld on drop) and zoom-scaled screen-pixel hit tolerances (`atom_hit_tol` / `bond_hit_tol`).
- **Windows Release Packaging**: Excluded intermediate `.wixpdb` files from GitHub Release asset uploads.

## [1.0.0] - 2026-11-27

### Added
- **Publication-Grade 2D Drawing**: IUPAC 2008 (`GR-1`–`GR-10`) rendering, 16 clean-room journal stylesheets, 11 built-in template libraries (including Haworth sugars, macrocycles, bridged cages, lab glassware, BioGraphics, and organometallic catalysts), crossing-bond bridge clearance, smart reverse-order group typing, catalytic cycle layout, and live linked property/name captions.
- **Lossless Round-Trip Media (WordCraft / DeckCraft)**: Editable SVG (`<chiralcraft:document>`), Editable PNG (`tEXt` chunk), and Editable Vector PDF 1.4 with full extension persistence (energy profiles, table cell contents, TLC spot colors/labels/eluent), `--edit-svg` auto-save-on-close, and Wayland/X11 `image/svg+xml` clipboard support.
- **Interactive 3D & Crystal Viewer + UFF Force-Field**: Drag-to-orbit Ball & Stick / Stick / Space-Filling / Wireframe modes, `.xyz` / `.cif` / `.pdb` / VASP `POSCAR`/`CONTCAR` import with crystallographic unit-cell wireframe, pure-Rust UFF-lite 3D geometry optimization, click-to-measure distances/angles/dihedrals, and 3D rear-opacity depth cueing.
- **Computational Chemistry Bridge**: Export ORCA (`.inp`), Gaussian (`.gjf`), and xTB decks and parse `.out`/`.log` results (SCF energy, HOMO/LUMO gap, dipole moment, DFT IR frequencies, optimized 3D geometry).
- **Medicinal Chemistry, HRMS & Synthesis Suite**: Lipinski/Veber/Ghose/CNS MPO/QED/Fsp³/SA scorecard with live PAINS canvas highlights, exact 118-element HRMS isotope envelope & adduct simulator, physiological pH microspecies & pI, tautomer/stereoisomer/resonance enumerators, curved-arrow electron pushing, Markush R-group SAR grid, and offline retrosynthesis advisor.
- **Multi-Spectroscopy, Organometallics, Kinetics, ELN & LaTeX**: Simulated FT-IR (`%T`), UV–Vis $\lambda_{\max}$ & color swatch, 2D NMR (`COSY`/`HSQC`/`HMBC`), JCAMP-DX `.jdx` experimental NMR overlay, 18-electron Green CBC analyzer, Reaction Energy Profile (`ΔG‡`) & Eyring/Boltzmann kinetics, Polymer $M_n$/$M_w$/Đ & BigSMILES, ELN SI procedure generator + GHS safety handbook, `\chemfig`/TikZ LaTeX export, and multi-compound SDF/SMILES virtual screening.
- **Desktop Ergonomics & AI MCP Server**: Unified right-side tabbed Studio Dock, persistent `~/.config/chiralcraft/config.json`, `Ctrl+Scroll` zoom-to-cursor, middle-mouse pan, OS drag-and-drop, `:` / `F4` Command Palette, independent Light/Dark/Dark-Slide themes, Linux `.desktop` + MIME installer, and 17-tool stdio MCP server (`chiralcraft --mcp`).
