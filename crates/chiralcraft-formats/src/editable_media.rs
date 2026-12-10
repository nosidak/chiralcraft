//! Lossless Editable PNG (`tEXt` metadata chunk) & Native Vector PDF 1.4 Export/Import.
//!
//! Enables true round-trip editing not just for SVG, but also for raster PNG figures
//! (embedding the lossless CDXML chemical graph inside a standard PNG `tEXt` chunk
//! `ChiralCraftDocument`) and publication-grade vector PDFs (pure-Rust PDF 1.4 with
//! embedded lossless `%CHIRALCRAFT_CDXML_B64:` payload).

use chiralcraft_chem::{get_element, BondDisplay, CcVal, ChemMolecule};

const PNG_SIG: [u8; 8] = [137, 80, 78, 71, 13, 10, 26, 10];
const PNG_TEXT_KEYWORD: &[u8] = b"ChiralCraftDocument";
const PDF_B64_PREFIX: &str = "%CHIRALCRAFT_CDXML_B64:";

fn crc32(data: &[u8]) -> u32 {
    let mut crc = 0xFFFF_FFFF_u32;
    for &b in data {
        crc ^= b as u32;
        for _ in 0..8 {
            if (crc & 1) != 0 {
                crc = (crc >> 1) ^ 0xEDB8_8320;
            } else {
                crc >>= 1;
            }
        }
    }
    !crc
}

/// Encodes a raw RGBA8 framebuffer (`width * height * 4` bytes) into a standard PNG byte stream.
pub fn encode_rgba_png(rgba: &[u8], width: u32, height: u32) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    {
        let mut enc = png::Encoder::new(&mut out, width, height);
        enc.set_color(png::ColorType::Rgba);
        enc.set_depth(png::BitDepth::Eight);
        let mut writer = enc.write_header().map_err(|e| e.to_string())?;
        writer.write_image_data(rgba).map_err(|e| e.to_string())?;
    }
    Ok(out)
}

/// Standard RFC 4648 Base64 encoder (zero dependencies).
pub fn base64_encode(input: &[u8]) -> String {
    const TBL: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(((input.len() + 2) / 3) * 4);
    for chunk in input.chunks(3) {
        let b0 = chunk[0] as u32;
        let b1 = if chunk.len() > 1 { chunk[1] as u32 } else { 0 };
        let b2 = if chunk.len() > 2 { chunk[2] as u32 } else { 0 };
        let n = (b0 << 16) | (b1 << 8) | b2;
        out.push(TBL[((n >> 18) & 63) as usize] as char);
        out.push(TBL[((n >> 12) & 63) as usize] as char);
        out.push(if chunk.len() > 1 { TBL[((n >> 6) & 63) as usize] as char } else { '=' });
        out.push(if chunk.len() > 2 { TBL[(n & 63) as usize] as char } else { '=' });
    }
    out
}

/// Standard RFC 4648 Base64 decoder (ignores ASCII whitespace).
pub fn base64_decode(input: &str) -> Result<Vec<u8>, String> {
    let val = |c: u8| -> Option<u32> {
        match c {
            b'A'..=b'Z' => Some((c - b'A') as u32),
            b'a'..=b'z' => Some((c - b'a' + 26) as u32),
            b'0'..=b'9' => Some((c - b'0' + 52) as u32),
            b'+' => Some(62),
            b'/' => Some(63),
            _ => None,
        }
    };
    let clean: Vec<u8> = input
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .collect();
    if clean.len() % 4 != 0 {
        return Err("Invalid base64 length".to_string());
    }
    let mut out = Vec::with_capacity((clean.len() / 4) * 3);
    let num_chunks = clean.len() / 4;
    for (ci, chunk) in clean.chunks(4).enumerate() {
        let is_last = ci + 1 == num_chunks;
        let v0 = val(chunk[0]).ok_or_else(|| "Bad base64 char".to_string())?;
        let v1 = val(chunk[1]).ok_or_else(|| "Bad base64 char".to_string())?;
        let pad2 = chunk[2] == b'=';
        let pad3 = chunk[3] == b'=';
        if (pad2 || pad3) && !is_last {
            return Err("Invalid base64 mid-stream padding".to_string());
        }
        if pad2 && !pad3 {
            return Err("Invalid base64 padding".to_string());
        }
        let v2 = if pad2 { 0 } else { val(chunk[2]).ok_or_else(|| "Bad base64 char".to_string())? };
        let v3 = if pad3 { 0 } else { val(chunk[3]).ok_or_else(|| "Bad base64 char".to_string())? };
        let n = (v0 << 18) | (v1 << 12) | (v2 << 6) | v3;
        out.push(((n >> 16) & 0xFF) as u8);
        if !pad2 {
            out.push(((n >> 8) & 0xFF) as u8);
        }
        if !pad3 {
            out.push((n & 0xFF) as u8);
        }
    }
    Ok(out)
}

/// Injects a standard PNG `tEXt` chunk (`ChiralCraftDocument\0<base64(cdxml)>`) right before `IEND`.
/// The output remains a 100% compliant PNG readable by every browser, image viewer, and office suite.
pub fn embed_chiralcraft_cdxml_in_png(png_bytes: &[u8], cdxml_xml: &str) -> Vec<u8> {
    if png_bytes.len() < 20 || &png_bytes[..8] != PNG_SIG {
        return png_bytes.to_vec();
    }
    let encoded = base64_encode(cdxml_xml.as_bytes());
    let mut payload = Vec::with_capacity(PNG_TEXT_KEYWORD.len() + 1 + encoded.len());
    payload.extend_from_slice(PNG_TEXT_KEYWORD);
    payload.push(0);
    payload.extend_from_slice(encoded.as_bytes());

    let mut text_chunk = Vec::with_capacity(12 + payload.len());
    text_chunk.extend_from_slice(&(payload.len() as u32).to_be_bytes());
    text_chunk.extend_from_slice(b"tEXt");
    text_chunk.extend_from_slice(&payload);
    let c = crc32(&text_chunk[4..]);
    text_chunk.extend_from_slice(&c.to_be_bytes());

    // Walk chunks and splice before IEND (replacing any previous ChiralCraftDocument chunk)
    let mut out = Vec::with_capacity(png_bytes.len() + text_chunk.len());
    out.extend_from_slice(&PNG_SIG);
    let mut pos = 8usize;
    let mut inserted = false;
    while pos.checked_add(12).is_some_and(|e| e <= png_bytes.len()) {
        let len = u32::from_be_bytes([
            png_bytes[pos],
            png_bytes[pos + 1],
            png_bytes[pos + 2],
            png_bytes[pos + 3],
        ]) as usize;
        let ctype = &png_bytes[pos + 4..pos + 8];
        let Some(total) = len.checked_add(12) else { break; };
        let Some(end) = pos.checked_add(total) else { break; };
        if end > png_bytes.len() {
            break;
        }
        let chunk_data = &png_bytes[pos + 8..pos + 8 + len];
        if ctype == b"tEXt"
            && chunk_data.starts_with(PNG_TEXT_KEYWORD)
            && chunk_data.get(PNG_TEXT_KEYWORD.len()) == Some(&0)
        {
            pos = end;
            continue;
        }
        if ctype == b"IEND" && !inserted {
            out.extend_from_slice(&text_chunk);
            inserted = true;
        }
        out.extend_from_slice(&png_bytes[pos..end]);
        pos = end;
    }
    if !inserted {
        out.extend_from_slice(&text_chunk);
    }
    out
}

/// Extracts an embedded ChiralCraft CDXML document from a PNG `tEXt` chunk, if present.
pub fn extract_chiralcraft_cdxml_from_png(png_bytes: &[u8]) -> Option<String> {
    if png_bytes.len() < 20 || &png_bytes[..8] != PNG_SIG {
        return None;
    }
    let mut pos = 8usize;
    while pos.checked_add(12).is_some_and(|e| e <= png_bytes.len()) {
        let len = u32::from_be_bytes([
            png_bytes[pos],
            png_bytes[pos + 1],
            png_bytes[pos + 2],
            png_bytes[pos + 3],
        ]) as usize;
        let ctype = &png_bytes[pos + 4..pos + 8];
        let total = len.checked_add(12)?;
        let end = pos.checked_add(total)?;
        if end > png_bytes.len() {
            break;
        }
        if ctype == b"tEXt" {
            let expected_crc = u32::from_be_bytes([
                png_bytes[end - 4],
                png_bytes[end - 3],
                png_bytes[end - 2],
                png_bytes[end - 1],
            ]);
            let actual_crc = crc32(&png_bytes[pos + 4..pos + 8 + len]);
            if actual_crc == expected_crc {
                let data = &png_bytes[pos + 8..pos + 8 + len];
                if let Some(nul) = data.iter().position(|&b| b == 0) {
                    if &data[..nul] == PNG_TEXT_KEYWORD {
                        let b64 = std::str::from_utf8(&data[nul + 1..]).ok()?;
                        let decoded = base64_decode(b64).ok()?;
                        return String::from_utf8(decoded).ok();
                    }
                }
            }
        }
        pos = end;
    }
    None
}

/// Lightweight caption descriptor for vector PDF rendering.
#[derive(Debug, Clone)]
pub struct PdfCaptionItem {
    pub x: f64,
    pub y: f64,
    pub text: String,
}

/// Lightweight reaction arrow descriptor for vector PDF rendering.
#[derive(Debug, Clone)]
pub struct PdfArrowItem {
    pub tail: (f64, f64),
    pub head: (f64, f64),
}

fn escape_pdf_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '(' => out.push_str("\\("),
            ')' => out.push_str("\\)"),
            c if c.is_ascii() && !c.is_ascii_control() => out.push(c),
            '°' => out.push_str("\\260"),       // WinAnsi 0xB0
            '±' => out.push_str("\\261"),       // WinAnsi 0xB1
            'µ' | 'μ' => out.push_str("\\265"), // WinAnsi 0xB5
            '·' | '•' => out.push_str("\\267"), // WinAnsi 0xB7
            '×' => out.push_str("\\327"),       // WinAnsi 0xD7
            'α' => out.push_str("alpha"),
            'β' => out.push_str("beta"),
            'γ' => out.push_str("gamma"),
            'Δ' => out.push_str("Delta"),
            'δ' => out.push_str("d"),
            '–' | '—' => out.push('-'),
            '₀' => out.push('0'),
            '₁' => out.push('1'),
            '₂' => out.push('2'),
            '₃' => out.push('3'),
            '₄' => out.push('4'),
            '₅' => out.push('5'),
            '₆' => out.push('6'),
            '₇' => out.push('7'),
            '₈' => out.push('8'),
            '₉' => out.push('9'),
            '⁺' => out.push('+'),
            '⁻' => out.push('-'),
            _ => out.push(' '),
        }
    }
    out
}

/// Renders molecules, arrows, and captions to a pure-Rust publication-grade vector **PDF 1.4**
/// containing an embedded lossless ChiralCraft CDXML payload for round-trip reopening!
pub fn scene_to_editable_pdf(
    molecules: &[ChemMolecule],
    arrows: &[PdfArrowItem],
    captions: &[PdfCaptionItem],
    cdxml_xml: &str,
    title: &str,
    dark_ink: bool,
    padding_pt: f64,
) -> Vec<u8> {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut expand = |x: f64, y: f64| {
        if x.is_finite() && y.is_finite() {
            min_x = min_x.min(x);
            min_y = min_y.min(y);
            max_x = max_x.max(x);
            max_y = max_y.max(y);
        }
    };
    for m in molecules {
        for a in &m.atoms {
            if a.visible {
                expand(a.x, a.y);
            }
        }
    }
    for ar in arrows {
        expand(ar.tail.0, ar.tail.1);
        expand(ar.head.0, ar.head.1);
    }
    for c in captions {
        expand(c.x, c.y);
        let lines: Vec<&str> = c.text.split('\n').collect();
        let max_chars = lines
            .iter()
            .map(|l| l.trim_end_matches('\r').chars().count())
            .max()
            .unwrap_or(0);
        let est_w = (max_chars as f64) * 5.4;
        let line_step = 11.5;
        let est_h = ((lines.len().saturating_sub(1)) as f64) * line_step + 10.0;
        expand(c.x, c.y - 7.0);
        expand(c.x + est_w, c.y + est_h);
    }
    if !min_x.is_finite() {
        min_x = 0.0;
        min_y = 0.0;
        max_x = 240.0;
        max_y = 140.0;
    }
    let pad = padding_pt.max(12.0);
    let page_w = ((max_x - min_x) + 2.0 * pad).max(100.0);
    let page_h = ((max_y - min_y) + 2.0 * pad).max(80.0);
    let tx = |x: f64| (x - min_x) + pad;
    let ty = |y: f64| page_h - ((y - min_y) + pad); // PDF origin is bottom-left!

    let mut content = String::new();
    if dark_ink {
        content.push_str("0.118 0.133 0.165 rg\n");
        content.push_str(&format!("0 0 {page_w:.2} {page_h:.2} re f\n"));
        content.push_str("0.949 0.961 0.976 RG 0.949 0.961 0.976 rg\n");
    } else {
        content.push_str("0 0 0 RG 0 0 0 rg\n");
    }
    content.push_str("0.85 w 1 J 1 j\n");

    for mol in molecules {
        let val = CcVal::compute(mol);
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
            let len = dx.hypot(dy).max(1e-3);
            let nx = -dy / len;
            let ny = dx / len;
            match b.display {
                BondDisplay::WedgeBegin | BondDisplay::WedgeEnd => {
                    let (sx, sy, ex, ey) = if b.display == BondDisplay::WedgeBegin {
                        (x1, y1, x2, y2)
                    } else {
                        (x2, y2, x1, y1)
                    };
                    let hw = 2.0;
                    content.push_str(&format!(
                        "{sx:.2} {sy:.2} m {:.2} {:.2} l {:.2} {:.2} l h f\n",
                        ex + nx * hw, ey + ny * hw, ex - nx * hw, ey - ny * hw
                    ));
                }
                BondDisplay::HollowWedgeBegin | BondDisplay::HollowWedgeEnd => {
                    let (sx, sy, ex, ey) = if b.display == BondDisplay::HollowWedgeBegin {
                        (x1, y1, x2, y2)
                    } else {
                        (x2, y2, x1, y1)
                    };
                    let hw = 2.0;
                    content.push_str(&format!(
                        "{sx:.2} {sy:.2} m {:.2} {:.2} l {:.2} {:.2} l h S\n",
                        ex + nx * hw, ey + ny * hw, ex - nx * hw, ey - ny * hw
                    ));
                }
                BondDisplay::WedgedHashBegin | BondDisplay::WedgedHashEnd => {
                    let (sx, sy, ex, ey) = if b.display == BondDisplay::WedgedHashBegin {
                        (x1, y1, x2, y2)
                    } else {
                        (x2, y2, x1, y1)
                    };
                    let steps = ((len / 2.5).round() as usize).clamp(4, 64);
                    for s in 1..=steps {
                        let t = s as f64 / steps as f64;
                        let cx = sx + (ex - sx) * t;
                        let cy = sy + (ey - sy) * t;
                        let hw = 2.0 * t;
                        content.push_str(&format!(
                            "{:.2} {:.2} m {:.2} {:.2} l S\n",
                            cx + nx * hw, cy + ny * hw, cx - nx * hw, cy - ny * hw
                        ));
                    }
                }
                BondDisplay::Hash | BondDisplay::Dash => {
                    content.push_str(&format!("[2.2 1.8] 0 d {x1:.2} {y1:.2} m {x2:.2} {y2:.2} l S [] 0 d\n"));
                }
                BondDisplay::Wavy => {
                    let steps = ((len / 2.2).round() as usize).clamp(6, 64);
                    content.push_str(&format!("{x1:.2} {y1:.2} m "));
                    for s in 1..=steps {
                        let t = s as f64 / steps as f64;
                        let wave = (t * std::f64::consts::PI * (steps as f64 * 0.5)).sin() * 1.4;
                        let wx = x1 + dx * t + nx * wave;
                        let wy = y1 + dy * t + ny * wave;
                        content.push_str(&format!("{wx:.2} {wy:.2} l "));
                    }
                    content.push_str("S\n");
                }
                BondDisplay::Bold => {
                    content.push_str(&format!("2.1 w {x1:.2} {y1:.2} m {x2:.2} {y2:.2} l S 0.85 w\n"));
                }
                BondDisplay::Dative => {
                    let ux = dx / len;
                    let uy = dy / len;
                    let ah = 4.5_f64.min(len * 0.35);
                    let aw = 1.8;
                    content.push_str(&format!("{x1:.2} {y1:.2} m {x2:.2} {y2:.2} l S\n"));
                    content.push_str(&format!(
                        "{x2:.2} {y2:.2} m {:.2} {:.2} l {:.2} {:.2} l h f\n",
                        x2 - ux * ah + nx * aw, y2 - uy * ah + ny * aw,
                        x2 - ux * ah - nx * aw, y2 - uy * ah - ny * aw,
                    ));
                }
                _ => {
                    if b.order == 6 {
                        let off = 1.4;
                        content.push_str(&format!(
                            "{:.2} {:.2} m {:.2} {:.2} l S\n[2.2 1.8] 0 d {:.2} {:.2} m {:.2} {:.2} l S [] 0 d\n",
                            x1 - nx * off, y1 - ny * off, x2 - nx * off, y2 - ny * off,
                            x1 + nx * off, y1 + ny * off, x2 + nx * off, y2 + ny * off,
                        ));
                    } else if b.order == 4 {
                        for off in [-2.7, -0.9, 0.9, 2.7] {
                            content.push_str(&format!(
                                "{:.2} {:.2} m {:.2} {:.2} l S\n",
                                x1 + nx * off, y1 + ny * off, x2 + nx * off, y2 + ny * off,
                            ));
                        }
                    } else if b.order == 2 {
                        let off = 1.4;
                        content.push_str(&format!(
                            "{:.2} {:.2} m {:.2} {:.2} l S\n{:.2} {:.2} m {:.2} {:.2} l S\n",
                            x1 + nx * off, y1 + ny * off, x2 + nx * off, y2 + ny * off,
                            x1 - nx * off, y1 - ny * off, x2 - nx * off, y2 - ny * off,
                        ));
                    } else if b.order == 3 {
                        let off = 2.1;
                        content.push_str(&format!(
                            "{x1:.2} {y1:.2} m {x2:.2} {y2:.2} l S\n{:.2} {:.2} m {:.2} {:.2} l S\n{:.2} {:.2} m {:.2} {:.2} l S\n",
                            x1 + nx * off, y1 + ny * off, x2 + nx * off, y2 + ny * off,
                            x1 - nx * off, y1 - ny * off, x2 - nx * off, y2 - ny * off,
                        ));
                    } else {
                        content.push_str(&format!("{x1:.2} {y1:.2} m {x2:.2} {y2:.2} l S\n"));
                    }
                }
            }
        }
        for (ai, a) in mol.atoms.iter().enumerate() {
            if !a.visible {
                continue;
            }
            let deg = mol
                .bonds
                .iter()
                .filter(|b| b.visible && (b.begin_atom == ai || b.end_atom == ai))
                .count();
            let lbl = if let Some(l) = a.label.as_deref().filter(|s| !s.is_empty()) {
                Some(l.to_string())
            } else if a.z != 6 || a.charge != 0 || a.isotope != 0 || a.radical != 0 || deg == 0 {
                let sym = match a.z {
                    0 => "*",
                    225 => "D",
                    226 => "T",
                    _ => get_element(a.z).map(|e| e.symbol).unwrap_or("?"),
                };
                let h = val.implicit_h_counts.get(ai).copied().unwrap_or(0);
                let mut s = String::new();
                if a.isotope > 0 {
                    s.push_str(&a.isotope.to_string());
                }
                s.push_str(sym);
                if h == 1 { s.push('H'); } else if h > 1 { s.push_str(&format!("H{h}")); }
                if a.charge > 1 {
                    s.push_str(&format!("{}+", a.charge));
                } else if a.charge == 1 {
                    s.push('+');
                } else if a.charge == -1 {
                    s.push('-');
                } else if a.charge < -1 {
                    s.push_str(&format!("{}-", a.charge.unsigned_abs()));
                }
                match a.radical {
                    1 => s.push('•'),
                    2 | 3 => s.push(':'),
                    _ => {}
                }
                Some(s)
            } else {
                None
            };
            if let Some(txt) = lbl {
                let px = tx(a.x);
                let py = ty(a.y);
                let bw = (txt.chars().count() as f64 * 5.2).max(8.0);
                // Knock out underlying bond junction with background fill
                if dark_ink {
                    content.push_str(&format!("0.118 0.133 0.165 rg {:.2} {:.2} {:.2} 9.5 re f 0.949 0.961 0.976 rg\n", px - bw * 0.5, py - 4.5, bw));
                } else {
                    content.push_str(&format!("1 1 1 rg {:.2} {:.2} {:.2} 9.5 re f 0 0 0 rg\n", px - bw * 0.5, py - 4.5, bw));
                }
                content.push_str(&format!(
                    "BT /F1 9.5 Tf {:.2} {:.2} Td ({}) Tj ET\n",
                    px - bw * 0.42,
                    py - 3.2,
                    escape_pdf_str(&txt)
                ));
            }
        }
    }

    for ar in arrows {
        let (x1, y1) = (tx(ar.tail.0), ty(ar.tail.1));
        let (x2, y2) = (tx(ar.head.0), ty(ar.head.1));
        let dx = x2 - x1;
        let dy = y2 - y1;
        let len = dx.hypot(dy).max(1e-3);
        let ux = dx / len;
        let uy = dy / len;
        let nx = -uy;
        let ny = ux;
        content.push_str(&format!("{x1:.2} {y1:.2} m {x2:.2} {y2:.2} l S\n"));
        content.push_str(&format!(
            "{x2:.2} {y2:.2} m {:.2} {:.2} l {:.2} {:.2} l h f\n",
            x2 - ux * 5.5 + nx * 2.2, y2 - uy * 5.5 + ny * 2.2,
            x2 - ux * 5.5 - nx * 2.2, y2 - uy * 5.5 - ny * 2.2,
        ));
    }
    for cap in captions {
        let px = tx(cap.x);
        let py = ty(cap.y);
        let lines: Vec<&str> = cap.text.split('\n').collect();
        content.push_str(&format!("BT /F1 9.5 Tf {px:.2} {:.2} Td ", py - 3.0));
        for (li, line) in lines.iter().enumerate() {
            if li > 0 {
                content.push_str("0 -11.5 Td ");
            }
            content.push_str(&format!(
                "({}) Tj ",
                escape_pdf_str(line.trim_end_matches('\r'))
            ));
        }
        content.push_str("ET\n");
    }

    let cdxml_b64 = base64_encode(cdxml_xml.as_bytes());
    let mut pdf = Vec::new();
    pdf.extend_from_slice(b"%PDF-1.4\n%\xE2\xE3\xCF\xD3\n");
    let mut offsets = vec![0usize];

    let push_obj = |pdf: &mut Vec<u8>, offsets: &mut Vec<usize>, id: usize, body: &str| {
        offsets.push(pdf.len());
        pdf.extend_from_slice(format!("{id} 0 obj\n{body}\nendobj\n").as_bytes());
    };

    push_obj(&mut pdf, &mut offsets, 1, "<< /Type /Catalog /Pages 2 0 R >>");
    push_obj(&mut pdf, &mut offsets, 2, "<< /Type /Pages /Kids [3 0 R] /Count 1 >>");
    push_obj(
        &mut pdf,
        &mut offsets,
        3,
        &format!(
            "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {page_w:.2} {page_h:.2}] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>"
        ),
    );
    push_obj(
        &mut pdf,
        &mut offsets,
        4,
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>",
    );
    push_obj(
        &mut pdf,
        &mut offsets,
        5,
        &format!("<< /Length {} >>\nstream\n{}endstream", content.len(), content),
    );
    push_obj(
        &mut pdf,
        &mut offsets,
        6,
        &format!(
            "<< /Title ({}) /Creator (ChiralCraft 1.0) /Producer (ChiralCraft Vector PDF Engine) >>",
            escape_pdf_str(title)
        ),
    );

    // Embed the ChiralCraft CDXML payload comment BEFORE xref so %%EOF is always the final bytes
    // (satisfying ISO 32000-1 / PDF 1.4 §7.5.5 1024-byte %%EOF tail window regardless of diagram size!).
    pdf.extend_from_slice(format!("{PDF_B64_PREFIX}{cdxml_b64}\n").as_bytes());
    let xref_pos = pdf.len();
    pdf.extend_from_slice(format!("xref\n0 {}\n0000000000 65535 f \n", offsets.len()).as_bytes());
    for &off in offsets.iter().skip(1) {
        pdf.extend_from_slice(format!("{off:010} 00000 n \n").as_bytes());
    }
    pdf.extend_from_slice(
        format!(
            "trailer\n<< /Size {} /Root 1 0 R /Info 6 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n",
            offsets.len()
        )
        .as_bytes(),
    );
    pdf
}

/// Extracts an embedded lossless ChiralCraft CDXML document from an exported PDF, if present.
pub fn extract_chiralcraft_cdxml_from_pdf(pdf_bytes: &[u8]) -> Option<String> {
    let text = String::from_utf8_lossy(pdf_bytes);
    let idx = text.rfind(PDF_B64_PREFIX)?;
    let rest = &text[idx + PDF_B64_PREFIX.len()..];
    let b64 = rest.lines().next()?.trim();
    let decoded = base64_decode(b64).ok()?;
    String::from_utf8(decoded).ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{molecule_to_png, smiles_to_molecule};

    #[test]
    fn test_editable_png_and_pdf_lossless_roundtrip() {
        let mol = smiles_to_molecule("CCO").expect("ethanol");
        let raw_png = molecule_to_png(&mol, 2.0);
        let sample_cdxml = "<CDXML><page><fragment id=\"1\"/></page></CDXML>";
        let ed_png = embed_chiralcraft_cdxml_in_png(&raw_png, sample_cdxml);
        assert_eq!(&ed_png[..8], &PNG_SIG);
        assert!(crate::decode_png_rgba(&ed_png).is_some(), "Editable PNG must still decode cleanly");
        assert_eq!(
            extract_chiralcraft_cdxml_from_png(&ed_png).as_deref(),
            Some(sample_cdxml)
        );

        let ed_pdf = scene_to_editable_pdf(
            &[mol],
            &[PdfArrowItem { tail: (10.0, 10.0), head: (50.0, 10.0) }],
            &[PdfCaptionItem { x: 20.0, y: 30.0, text: "Ethanol".into() }],
            sample_cdxml,
            "Ethanol",
            false,
            18.0,
        );
        assert!(ed_pdf.starts_with(b"%PDF-1.4"));
        assert!(String::from_utf8_lossy(&ed_pdf).contains("%%EOF"));
        assert_eq!(
            extract_chiralcraft_cdxml_from_pdf(&ed_pdf).as_deref(),
            Some(sample_cdxml)
        );
    }

    #[test]
    fn test_pdf_isolated_methane_multiline_caption_and_symbols() {
        let mut methane = smiles_to_molecule("C").expect("methane");
        methane.atoms[0].x = 10.0;
        methane.atoms[0].y = 10.0;

        let mut exotic = ChemMolecule::default();
        let mut c_iso = chiralcraft_chem::ChemAtom::new(1, 6);
        c_iso.x = 40.0;
        c_iso.y = 10.0;
        c_iso.isotope = 13;
        c_iso.radical = 1;
        let mut d_atom = chiralcraft_chem::ChemAtom::new(2, 225);
        d_atom.x = 60.0;
        d_atom.y = 10.0;
        let mut t_atom = chiralcraft_chem::ChemAtom::new(3, 226);
        t_atom.x = 80.0;
        t_atom.y = 10.0;
        let mut c_ar1 = chiralcraft_chem::ChemAtom::new(4, 6);
        c_ar1.x = 40.0;
        c_ar1.y = 25.0;
        let mut c_ar2 = chiralcraft_chem::ChemAtom::new(5, 6);
        c_ar2.x = 60.0;
        c_ar2.y = 25.0;
        exotic.atoms.extend([c_iso, d_atom, t_atom, c_ar1, c_ar2]);
        exotic.add_bond(1, 0, 1, 1, BondDisplay::HollowWedgeBegin);
        exotic.add_bond(2, 3, 4, 6, BondDisplay::Solid);
        exotic.add_bond(3, 4, 2, 1, BondDisplay::Dative);

        let caption = PdfCaptionItem {
            x: 10.0,
            y: 45.0,
            text: "25 °C ± 1 °C (long caption line for MediaBox expansion)\n10 µM × 2 Δγ".to_string(),
        };
        let pdf_bytes = scene_to_editable_pdf(
            &[methane, exotic],
            &[],
            &[caption],
            "<CDXML/>",
            "Test",
            false,
            14.0,
        );
        let text = String::from_utf8_lossy(&pdf_bytes);
        assert!(text.contains("/Encoding /WinAnsiEncoding"));
        assert!(text.contains("(CH4) Tj"), "isolated methane must render CH4");
        assert!(text.contains("(13CH2\\267) Tj"), "isotopic/radical carbon missing");
        assert!(text.contains("(D) Tj"), "deuterium must render as D");
        assert!(text.contains("(T) Tj"), "tritium must render as T");
        assert!(text.contains("0 -11.5 Td"), "multi-line caption must step vertically");
        assert!(text.contains("25 \\260C \\261 1 \\260C"), "WinAnsi degree/plus-minus escapes missing");
        assert!(text.contains("10 \\265M \\327 2 Deltagamma"), "WinAnsi mu/times/Delta/gamma escapes missing");
        assert!(text.contains("[2.2 1.8] 0 d"), "aromatic dashed bond missing");
        assert!(text.contains(" h S\n"), "hollow wedge stroked triangle missing");
        // Verify MediaBox width expanded for the 55-char caption (~300pt > default 100pt).
        let mb_start = text.find("/MediaBox [0 0 ").expect("MediaBox missing") + "/MediaBox [0 0 ".len();
        let mb_w: f64 = text[mb_start..]
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!(mb_w > 250.0, "MediaBox width should expand for caption: {mb_w}");
    }
}
