//! Starts a run that keeps going after the interface or the terminal closes.

use std::fs::File;
use std::process::{Command, Stdio};

/// The equivalent shell command, to show and copy.
pub fn command_line(config: &str, log: &str) -> String {
    let q = |s: &str| if s.chars().all(|c| c.is_ascii_alphanumeric() || "/._-".contains(c)) { s.to_string() } else { format!("'{}'", s.replace('\'', "'\\''")) };
    let exe = std::env::current_exe().map_or("aktina".into(), |p| p.to_string_lossy().into_owned());
    format!("nohup {} run {} > {} 2>&1 &", q(&exe), q(config), q(log))
}

/// Start `aktina run CONFIG` detached, with all output in `log`. Returns the process id.
pub fn detached(config: &str, log: &str) -> Result<u32, String> {
    if let Some(d) = std::path::Path::new(log).parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
    }
    let out = File::create(log).map_err(|e| format!("{log}: {e}"))?;
    let err = out.try_clone().map_err(|e| e.to_string())?;
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    let mut c = Command::new(exe);
    c.args(["run", config]).stdin(Stdio::null()).stdout(out).stderr(err);
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        // SAFETY: setsid is async-signal-safe. A new session has no terminal, so closing one cannot
        // stop the run (the effect of nohup).
        unsafe {
            c.pre_exec(|| {
                if libc::setsid() == -1 { Err(std::io::Error::last_os_error()) } else { Ok(()) }
            });
        }
    }
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        c.creation_flags(0x0000_0208); // DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP
    }
    c.spawn().map(|p| p.id()).map_err(|e| format!("could not start the run: {e}"))
}
