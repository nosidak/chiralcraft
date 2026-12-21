//! Zero-Dependency Cross-Platform Native OS File Dialogs (Open / Save)
//! and Safe Default Export Paths (Linux, macOS, Windows, FreeBSD).
//!
//! Avoids C/GTK/Win32 crate link issues across all 6 release targets by invoking the OS's built-in
//! file dialog service when available (`zenity` / `kdialog` on Linux/FreeBSD, `osascript` on macOS,
//! PowerShell `System.Windows.Forms` on Windows) and falling back cleanly in headless/test environments.

use std::path::PathBuf;
use std::process::{Command, Stdio};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DialogOutcome {
    Selected(String),
    Cancelled,
    Unavailable,
}

#[derive(Debug, Clone)]
pub enum AsyncDialogPurpose {
    OpenFile,
    InsertFile { tab_id: u64 },
    SaveAs,
    SaveEditablePng { tab_id: u64 },
    ApplyStylesheet,
    OpenJcampNmr,
    OpenJcampIr,
    OpenQuantumOut,
    OpenQuantumIr,
    OpenScreeningLib,
    SaveText {
        suggested_name: String,
        content: String,
        label: String,
    },
}

pub struct PendingFileDialog {
    pub purpose: AsyncDialogPurpose,
    rx: std::sync::mpsc::Receiver<DialogOutcome>,
}

impl PendingFileDialog {
    /// Spawns a non-blocking native OS "Open File" dialog on a background thread and wakes `ctx`
    /// as soon as the user picks a file or cancels.
    pub fn spawn_open(
        purpose: AsyncDialogPurpose,
        title: &str,
        extensions: &[&str],
        ctx: egui::Context,
    ) -> Self {
        let (tx, rx) = std::sync::mpsc::channel();
        #[cfg(test)]
        {
            let _ = (title, extensions);
            let _ = tx.send(DialogOutcome::Cancelled);
            ctx.request_repaint();
            Self { purpose, rx }
        }
        #[cfg(not(test))]
        {
            let title_owned = title.to_string();
            let exts_owned: Vec<String> = extensions.iter().map(|s| (*s).to_string()).collect();
            std::thread::spawn(move || {
                let ext_refs: Vec<&str> = exts_owned.iter().map(String::as_str).collect();
                let outcome = pick_open_file_outcome(&title_owned, &ext_refs);
                let _ = tx.send(outcome);
                ctx.request_repaint();
            });
            Self { purpose, rx }
        }
    }

    /// Spawns a non-blocking native OS "Save File" dialog on a background thread and wakes `ctx`
    /// as soon as the user picks a destination or cancels.
    pub fn spawn_save(
        purpose: AsyncDialogPurpose,
        title: &str,
        suggested_name: &str,
        ctx: egui::Context,
    ) -> Self {
        let (tx, rx) = std::sync::mpsc::channel();
        #[cfg(test)]
        {
            let _ = (title, suggested_name);
            let outcome = match &purpose {
                AsyncDialogPurpose::SaveText { suggested_name, .. } => {
                    let safe_name = fallback_export_path(suggested_name)
                        .file_name()
                        .map(|s| s.to_os_string())
                        .unwrap_or_else(|| "chiralcraft-export".into());
                    let p = std::env::temp_dir().join(safe_name);
                    DialogOutcome::Selected(p.to_string_lossy().to_string())
                }
                _ => DialogOutcome::Unavailable,
            };
            let _ = tx.send(outcome);
            ctx.request_repaint();
            Self { purpose, rx }
        }
        #[cfg(not(test))]
        {
            let title_owned = title.to_string();
            let name_owned = suggested_name.to_string();
            std::thread::spawn(move || {
                let outcome = pick_save_file_outcome(&title_owned, &name_owned);
                let _ = tx.send(outcome);
                ctx.request_repaint();
            });
            Self { purpose, rx }
        }
    }

    /// Non-blocking poll for completion of the background file dialog.
    pub fn try_recv(&self) -> Option<DialogOutcome> {
        match self.rx.try_recv() {
            Ok(outcome) => Some(outcome),
            Err(std::sync::mpsc::TryRecvError::Empty) => None,
            Err(std::sync::mpsc::TryRecvError::Disconnected) => Some(DialogOutcome::Unavailable),
        }
    }
}

/// Returns a cross-platform default directory for saving exported files (`~/Documents`, `~/Desktop`,
/// `$HOME` / `%USERPROFILE%`, or `std::env::temp_dir()` as last resort — never hardcoded `/tmp`).
pub fn default_export_dir() -> PathBuf {
    if cfg!(test) {
        return std::env::temp_dir();
    }
    let home = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(PathBuf::from);
    if let Some(h) = home {
        let docs = h.join("Documents");
        if docs.is_dir() {
            return docs;
        }
        if h.is_dir() {
            return h;
        }
    }
    std::env::temp_dir()
}

/// Builds a cross-platform fallback file path for `suggested_name` inside `default_export_dir()`.
pub fn fallback_export_path(suggested_name: &str) -> PathBuf {
    let safe_name = std::path::Path::new(suggested_name)
        .file_name()
        .and_then(|s| s.to_str())
        .filter(|s| !s.is_empty())
        .unwrap_or("chiralcraft-export");
    default_export_dir().join(safe_name)
}

/// Extracts the chosen path from a dialog helper's stdout. Only the trailing line terminator is
/// stripped: leading/trailing spaces are legal in file names and must be preserved.
fn dialog_stdout_path(stdout: &[u8]) -> String {
    let s = String::from_utf8_lossy(stdout);
    let first = s.lines().next().unwrap_or("");
    first.trim_end_matches(['\r', '\n']).to_string()
}

/// Opens a native OS "Open File" dialog, distinguishing user cancel from an unavailable dialog backend.
pub fn pick_open_file_outcome(title: &str, extensions: &[&str]) -> DialogOutcome {
    if cfg!(test) {
        return DialogOutcome::Unavailable;
    }

    #[cfg(target_os = "windows")]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x08000000;
        let filter_pats: Vec<String> = extensions
            .iter()
            .filter(|e| e.chars().all(|c| c.is_ascii_alphanumeric()))
            .map(|e| format!("*.{e}"))
            .collect();
        let filter = if filter_pats.is_empty() {
            "All files (*.*)|*.*".to_string()
        } else {
            let joined = filter_pats.join(";");
            format!("Supported ({joined})|{joined}|All files (*.*)|*.*")
        };
        // UTF-8 stdout: the default OEM code page mangles non-ASCII paths.
        const PS_OPEN: &str = "[Console]::OutputEncoding = [System.Text.Encoding]::UTF8; \
            Add-Type -AssemblyName System.Windows.Forms; \
            $owner = New-Object System.Windows.Forms.Form; \
            $owner.TopMost = $true; \
            $d = New-Object System.Windows.Forms.OpenFileDialog; \
            $d.Title = $env:CC_DLG_TITLE; \
            $d.Filter = $env:CC_DLG_FILTER; \
            if ($d.ShowDialog($owner) -eq 'OK') { Write-Output $d.FileName }; \
            $owner.Dispose()";
        let mut cmd = Command::new("powershell");
        cmd.args(["-NoProfile", "-WindowStyle", "Hidden", "-STA", "-Command", PS_OPEN])
            .env("CC_DLG_TITLE", title)
            .env("CC_DLG_FILTER", &filter)
            .stdin(Stdio::null())
            .creation_flags(CREATE_NO_WINDOW);
        return match cmd.output() {
            Ok(out) => {
                if out.status.success() {
                    let s = dialog_stdout_path(&out.stdout);
                    if !s.is_empty() {
                        return DialogOutcome::Selected(s);
                    }
                    DialogOutcome::Cancelled
                } else {
                    DialogOutcome::Unavailable
                }
            }
            Err(_) => DialogOutcome::Unavailable,
        };
    }

    #[cfg(target_os = "macos")]
    {
        let clean_exts: Vec<&str> = extensions
            .iter()
            .copied()
            .filter(|e| !e.is_empty() && e.chars().all(|c| c.is_ascii_alphanumeric()))
            .collect();
        let res = if clean_exts.is_empty() {
            const OSA_OPEN: &str = "on run argv\nPOSIX path of (choose file with prompt (item 1 of argv))\nend run";
            Command::new("osascript")
                .args(["-e", OSA_OPEN, "--", title])
                .stdin(Stdio::null())
                .output()
        } else {
            const OSA_OPEN_TYPED: &str = "on run argv\nPOSIX path of (choose file with prompt (item 1 of argv) of type (items 2 thru -1 of argv))\nend run";
            let mut cmd = Command::new("osascript");
            cmd.args(["-e", OSA_OPEN_TYPED, "--", title]);
            for ext in &clean_exts {
                cmd.arg(ext);
            }
            cmd.stdin(Stdio::null()).output()
        };
        return match res {
            Ok(out) => {
                if out.status.success() {
                    let s = dialog_stdout_path(&out.stdout);
                    if !s.is_empty() {
                        return DialogOutcome::Selected(s);
                    }
                    DialogOutcome::Cancelled
                } else {
                    let stderr = String::from_utf8_lossy(&out.stderr);
                    if stderr.contains("-128")
                        || stderr.to_ascii_lowercase().contains("user cancel")
                    {
                        DialogOutcome::Cancelled
                    } else {
                        DialogOutcome::Unavailable
                    }
                }
            }
            Err(_) => DialogOutcome::Unavailable,
        };
    }

    #[cfg(all(unix, not(target_os = "macos")))]
    {
        // 1. Try zenity (GNOME / GTK / most Linux desktops)
        let mut zcmd = Command::new("zenity");
        zcmd.args(["--file-selection", "--title", title]);
        if !extensions.is_empty() {
            let pats: Vec<String> = extensions
                .iter()
                .filter(|e| e.chars().all(|c| c.is_ascii_alphanumeric()))
                .map(|e| format!("*.{e}"))
                .collect();
            if !pats.is_empty() {
                zcmd.arg(format!("--file-filter=Supported | {}", pats.join(" ")));
                zcmd.arg("--file-filter=All files | *");
            }
        }
        if let Ok(out) = zcmd.stdin(Stdio::null()).output() {
            if out.status.success() {
                let s = dialog_stdout_path(&out.stdout);
                if !s.is_empty() {
                    return DialogOutcome::Selected(s);
                }
            }
            if out.status.code() == Some(1) {
                return DialogOutcome::Cancelled;
            }
        }

        // 2. Fallback to kdialog (KDE / Plasma)
        let filter = if extensions.is_empty() {
            "*".to_string()
        } else {
            extensions
                .iter()
                .filter(|e| e.chars().all(|c| c.is_ascii_alphanumeric()))
                .map(|e| format!("*.{e}"))
                .collect::<Vec<_>>()
                .join(" ")
        };
        if let Ok(out) = Command::new("kdialog")
            .args(["--title", title, "--getopenfilename", &default_export_dir().to_string_lossy(), &filter])
            .stdin(Stdio::null())
            .output()
        {
            if out.status.success() {
                let s = dialog_stdout_path(&out.stdout);
                if !s.is_empty() {
                    return DialogOutcome::Selected(s);
                }
            }
            if out.status.code() == Some(1) {
                return DialogOutcome::Cancelled;
            }
        }
        DialogOutcome::Unavailable
    }
}

/// Opens a native OS "Open File" dialog and returns the selected path, or `None` if cancelled / headless.
#[allow(dead_code)]
pub fn pick_open_file(title: &str, extensions: &[&str]) -> Option<String> {
    match pick_open_file_outcome(title, extensions) {
        DialogOutcome::Selected(p) => Some(p),
        DialogOutcome::Cancelled | DialogOutcome::Unavailable => None,
    }
}

/// Opens a native OS "Save File" dialog with `suggested_name`, distinguishing user cancel from
/// an unavailable dialog backend.
pub fn pick_save_file_outcome(title: &str, suggested_name: &str) -> DialogOutcome {
    if cfg!(test) {
        return DialogOutcome::Unavailable;
    }
    let safe_name = std::path::Path::new(suggested_name)
        .file_name()
        .and_then(|s| s.to_str())
        .filter(|s| !s.is_empty())
        .unwrap_or("chiralcraft-export");
    let default_path = fallback_export_path(safe_name);

    #[cfg(target_os = "windows")]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x08000000;
        let initial_dir = default_path
            .parent()
            .map(|p| p.to_string_lossy().to_string())
            .unwrap_or_default();
        const PS_SAVE: &str = "[Console]::OutputEncoding = [System.Text.Encoding]::UTF8; \
            Add-Type -AssemblyName System.Windows.Forms; \
            $owner = New-Object System.Windows.Forms.Form; \
            $owner.TopMost = $true; \
            $d = New-Object System.Windows.Forms.SaveFileDialog; \
            $d.Title = $env:CC_DLG_TITLE; \
            $d.FileName = $env:CC_DLG_FILENAME; \
            if ($env:CC_DLG_DIR) { $d.InitialDirectory = $env:CC_DLG_DIR }; \
            if ($d.ShowDialog($owner) -eq 'OK') { Write-Output $d.FileName }; \
            $owner.Dispose()";
        let mut cmd = Command::new("powershell");
        cmd.args(["-NoProfile", "-WindowStyle", "Hidden", "-STA", "-Command", PS_SAVE])
            .env("CC_DLG_TITLE", title)
            .env("CC_DLG_FILENAME", safe_name)
            .env("CC_DLG_DIR", &initial_dir)
            .stdin(Stdio::null())
            .creation_flags(CREATE_NO_WINDOW);
        return match cmd.output() {
            Ok(out) => {
                if out.status.success() {
                    let s = dialog_stdout_path(&out.stdout);
                    if !s.is_empty() {
                        return DialogOutcome::Selected(s);
                    }
                }
                DialogOutcome::Cancelled
            }
            Err(_) => DialogOutcome::Unavailable,
        };
    }

    #[cfg(target_os = "macos")]
    {
        let default_dir = default_path
            .parent()
            .map(|p| p.to_string_lossy().to_string())
            .unwrap_or_default();
        let res = if default_dir.is_empty() {
            const OSA_SAVE: &str = "on run argv\nPOSIX path of (choose file name with prompt (item 1 of argv) default name (item 2 of argv))\nend run";
            Command::new("osascript")
                .args(["-e", OSA_SAVE, "--", title, safe_name])
                .stdin(Stdio::null())
                .output()
        } else {
            const OSA_SAVE_DIR: &str = "on run argv\nPOSIX path of (choose file name with prompt (item 1 of argv) default name (item 2 of argv) default location (POSIX file (item 3 of argv)))\nend run";
            Command::new("osascript")
                .args(["-e", OSA_SAVE_DIR, "--", title, safe_name, &default_dir])
                .stdin(Stdio::null())
                .output()
        };
        return match res {
            Ok(out) => {
                if out.status.success() {
                    let s = dialog_stdout_path(&out.stdout);
                    if !s.is_empty() {
                        return DialogOutcome::Selected(s);
                    }
                }
                DialogOutcome::Cancelled
            }
            Err(_) => DialogOutcome::Unavailable,
        };
    }

    #[cfg(all(unix, not(target_os = "macos")))]
    {
        let default_str = default_path.to_string_lossy().to_string();
        if let Ok(out) = Command::new("zenity")
            .args([
                "--file-selection",
                "--save",
                "--confirm-overwrite",
                "--title",
                title,
                "--filename",
                &default_str,
            ])
            .stdin(Stdio::null())
            .output()
        {
            if out.status.success() {
                let s = dialog_stdout_path(&out.stdout);
                if !s.is_empty() {
                    return DialogOutcome::Selected(s);
                }
            }
            if out.status.code() == Some(1) {
                return DialogOutcome::Cancelled;
            }
        }
        if let Ok(out) = Command::new("kdialog")
            .args(["--title", title, "--getsavefilename", &default_str])
            .stdin(Stdio::null())
            .output()
        {
            if out.status.success() {
                let s = dialog_stdout_path(&out.stdout);
                if !s.is_empty() {
                    return DialogOutcome::Selected(s);
                }
            }
            if out.status.code() == Some(1) {
                return DialogOutcome::Cancelled;
            }
        }
        DialogOutcome::Unavailable
    }
}

/// Opens a native OS "Save File" dialog with `suggested_name`, returning the chosen path.
/// Returns `None` if cancelled or in headless/test environments.
#[allow(dead_code)]
pub fn pick_save_file(title: &str, suggested_name: &str) -> Option<String> {
    match pick_save_file_outcome(title, suggested_name) {
        DialogOutcome::Selected(p) => Some(p),
        DialogOutcome::Cancelled | DialogOutcome::Unavailable => None,
    }
}

/// Saves `content` using a native OS Save dialog (falling back to `~/Documents/<suggested_name>`
/// only when running headless/without a native dialog binary, never `/tmp/...`).
#[allow(dead_code)]
pub fn save_text_with_dialog(title: &str, suggested_name: &str, content: &str) -> Result<Option<String>, String> {
    if cfg!(test) {
        let safe_name = fallback_export_path(suggested_name)
            .file_name()
            .map(|s| s.to_os_string())
            .unwrap_or_else(|| "chiralcraft-export".into());
        let p = std::env::temp_dir().join(safe_name);
        let ps = p.to_string_lossy().to_string();
        crate::io_bridge::atomic_write_text(&ps, content)?;
        return Ok(Some(ps));
    }
    match pick_save_file_outcome(title, suggested_name) {
        DialogOutcome::Selected(chosen) => {
            crate::io_bridge::atomic_write_text(&chosen, content)?;
            Ok(Some(chosen))
        }
        DialogOutcome::Cancelled => Ok(None),
        DialogOutcome::Unavailable => {
            let fallback = fallback_export_path(suggested_name);
            let ps = fallback.to_string_lossy().to_string();
            crate::io_bridge::atomic_write_text(&ps, content)?;
            Ok(Some(ps))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_default_export_dir_is_non_empty_and_not_hardcoded_unix_tmp() {
        let dir = default_export_dir();
        assert!(!dir.as_os_str().is_empty());
        let p = fallback_export_path("aspirin-ftir.svg");
        assert!(p.file_name().and_then(|s| s.to_str()) == Some("aspirin-ftir.svg"));
    }

    #[test]
    fn test_dialog_stdout_path_keeps_spaces_and_strips_newline() {
        assert_eq!(dialog_stdout_path(b"/home/u/ my file .mol \n"), "/home/u/ my file .mol ");
        assert_eq!(dialog_stdout_path(b"C:\\x\\a.cdxml\r\n"), "C:\\x\\a.cdxml");
        assert_eq!(dialog_stdout_path(b""), "");
    }

    #[test]
    fn test_save_text_with_dialog_rejects_traversal_in_suggested_name() {
        let p = save_text_with_dialog("t", "../../audit_b_traversal.txt", "x").unwrap().unwrap();
        let pb = std::path::PathBuf::from(&p);
        assert_eq!(pb.parent(), Some(std::env::temp_dir().as_path()));
        let _ = std::fs::remove_file(pb);
    }

    #[test]
    fn test_dialog_outcome_variants_and_test_mode() {
        assert_eq!(
            pick_open_file_outcome("Open", &["cdxml", "mol"]),
            DialogOutcome::Unavailable
        );
        assert!(pick_open_file("Open", &["cdxml", "mol"]).is_none());
        assert_eq!(
            pick_save_file_outcome("Save", "demo.cdxml"),
            DialogOutcome::Unavailable
        );
        assert!(pick_save_file("Save", "demo.cdxml").is_none());
        assert_ne!(DialogOutcome::Selected("a.mol".to_string()), DialogOutcome::Cancelled);
        assert_ne!(DialogOutcome::Cancelled, DialogOutcome::Unavailable);
    }

    #[test]
    fn test_pending_file_dialog_try_recv_reports_unavailable_on_disconnect() {
        let (tx, rx) = std::sync::mpsc::channel();
        let pending = PendingFileDialog {
            purpose: AsyncDialogPurpose::OpenQuantumIr,
            rx,
        };
        assert_eq!(pending.try_recv(), None);
        drop(tx);
        assert_eq!(pending.try_recv(), Some(DialogOutcome::Unavailable));
        let (_tx2, rx2) = std::sync::mpsc::channel();
        let insert_pending = PendingFileDialog {
            purpose: AsyncDialogPurpose::InsertFile { tab_id: 7 },
            rx: rx2,
        };
        assert!(matches!(insert_pending.purpose, AsyncDialogPurpose::InsertFile { tab_id: 7 }));
    }

    #[test]
    fn test_pending_file_dialog_spawn_save_delivers_non_blocking() {
        let ctx = egui::Context::default();
        let pending = PendingFileDialog::spawn_save(
            AsyncDialogPurpose::SaveText {
                suggested_name: "../../demo-async.txt".to_string(),
                content: "hello".to_string(),
                label: "Demo".to_string(),
            },
            "Save Demo",
            "../../demo-async.txt",
            ctx,
        );
        let outcome = pending
            .try_recv()
            .expect("test-mode spawn_save must deliver a deterministic outcome without blocking");
        match outcome {
            DialogOutcome::Selected(p) => {
                let pb = std::path::PathBuf::from(&p);
                assert_eq!(pb.parent(), Some(std::env::temp_dir().as_path()));
                assert_eq!(pb.file_name().and_then(|s| s.to_str()), Some("demo-async.txt"));
            }
            other => panic!("expected DialogOutcome::Selected, got {other:?}"),
        }
    }
}
