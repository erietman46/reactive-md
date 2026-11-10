//! How a run ends, and the stop requests that end it early.
//!
//! A run ends `completed` (every cycle ran), `interrupted` (a stop
//! request: a termination signal of a batch scheduler at its time limit,
//! or Ctrl-C) or `failed` (an illegal state stopped a cycle: a panic in
//! the moves, the time steps or the samplers). The run checks the stop
//! request after every cycle; a failed cycle rolls the boxes back to
//! the restart point kept in memory (the last trajectory cycle; without
//! a trajectory the last observed one). Either
//! way the run closes like a completed one, with the cycles it
//! completed: the averages, the end-of-stage tables, the final state (a
//! restart point) and the reports. The status ends the stdout report
//! (`Status`) and is a set of root attributes of `output.h5` (`running`
//! until the file is closed).

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

/// How a run ended.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RunStatus {
    /// Every cycle ran.
    Completed,
    /// A stop request ended the run early; the reason.
    Interrupted(String),
    /// An illegal state stopped a cycle; the error message.
    Failed(String),
}

impl RunStatus {
    /// `completed`, `interrupted` or `failed`.
    pub fn name(&self) -> &'static str {
        match self {
            RunStatus::Completed => "completed",
            RunStatus::Interrupted(_) => "interrupted",
            RunStatus::Failed(_) => "failed",
        }
    }

    /// The reason of an interrupted run, the error of a failed one; empty
    /// for a completed run.
    pub fn message(&self) -> &str {
        match self {
            RunStatus::Completed => "",
            RunStatus::Interrupted(m) | RunStatus::Failed(m) => m,
        }
    }

    /// The exit code of the binary: 0 completed, 1 failed, 2 interrupted.
    pub fn exit_code(&self) -> i32 {
        match self {
            RunStatus::Completed => 0,
            RunStatus::Failed(_) => 1,
            RunStatus::Interrupted(_) => 2,
        }
    }
}

/// The end of a run: its status, the cycles it completed per stage and
/// the cycle of its final state (counted over the whole run; older than
/// the last completed cycle after a failure, see `Checkpoint`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunEnd {
    /// How the run ended.
    pub status: RunStatus,
    /// The equilibration cycles completed.
    pub equilibration_cycles: usize,
    /// The production cycles completed.
    pub production_cycles: usize,
    /// The cycle of the final state, counted over the whole run.
    pub final_state_cycle: usize,
}

/// The termination signals [`Stop::on_signals`] handles.
#[cfg(unix)]
const SIGNALS: [i32; 4] = [
    signal_hook::consts::SIGTERM,
    signal_hook::consts::SIGINT,
    signal_hook::consts::SIGUSR1,
    signal_hook::consts::SIGHUP,
];
#[cfg(not(unix))]
const SIGNALS: [i32; 2] = [signal_hook::consts::SIGTERM, signal_hook::consts::SIGINT];

/// A stop request, shared with the signal handlers: the run checks it
/// after every cycle.
#[derive(Debug, Clone, Default)]
pub struct Stop {
    requested: Arc<AtomicBool>,
    /// The signal that set the request (0: set by [`Stop::request`]).
    signal: Arc<AtomicUsize>,
}

impl Stop {
    /// A request no signal sets.
    pub fn new() -> Stop {
        Stop::default()
    }

    /// A request set by SIGTERM (a batch scheduler at its time limit,
    /// `kill`), SIGINT (Ctrl-C), SIGUSR1 (a scheduler's early warning,
    /// e.g. SLURM `--signal=USR1@120`) or SIGHUP (Unix: the terminal or
    /// the ssh session of the run closed). A second signal exits at once
    /// with code `128 + signal`.
    ///
    /// # Errors
    ///
    /// When a handler cannot be registered.
    pub fn on_signals() -> std::io::Result<Stop> {
        let stop = Stop::new();
        for signal in SIGNALS {
            // Registered first, so it sees the flag before the first
            // signal sets it.
            signal_hook::flag::register_conditional_shutdown(
                signal,
                128 + signal,
                Arc::clone(&stop.requested),
            )?;
            signal_hook::flag::register_usize(signal, Arc::clone(&stop.signal), signal as usize)?;
            signal_hook::flag::register(signal, Arc::clone(&stop.requested))?;
        }
        Ok(stop)
    }

    /// Request the stop by hand.
    #[cfg(test)]
    pub fn request(&self) {
        self.requested.store(true, Ordering::SeqCst);
    }

    /// The reason of a pending request: `signal SIGTERM` and so on, or
    /// `stop requested`.
    pub fn requested(&self) -> Option<String> {
        if !self.requested.load(Ordering::SeqCst) {
            return None;
        }
        let signal = self.signal.load(Ordering::SeqCst) as i32;
        Some(
            match signal_hook::low_level::signal_name(signal).filter(|_| signal != 0) {
                Some(name) => format!("signal {name}"),
                None => "stop requested".to_string(),
            },
        )
    }
}

/// The message of a caught panic.
pub fn panic_message(payload: &(dyn std::any::Any + Send)) -> String {
    if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else if let Some(s) = payload.downcast_ref::<&str>() {
        (*s).to_string()
    } else {
        "unknown error".to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_status_names_its_message_and_exit_code() {
        let ends = [
            (RunStatus::Completed, "completed", "", 0),
            (
                RunStatus::Failed("Error X !!!".into()),
                "failed",
                "Error X !!!",
                1,
            ),
            (
                RunStatus::Interrupted("signal SIGTERM".into()),
                "interrupted",
                "signal SIGTERM",
                2,
            ),
        ];
        for (status, name, message, code) in ends {
            assert_eq!(
                (status.name(), status.message(), status.exit_code()),
                (name, message, code)
            );
        }
    }

    #[test]
    fn a_request_by_hand_or_by_signal_names_its_reason() {
        let stop = Stop::new();
        assert_eq!(stop.requested(), None);
        stop.request();
        assert_eq!(stop.requested().as_deref(), Some("stop requested"));
        let by_signal = Stop::new();
        by_signal
            .signal
            .store(signal_hook::consts::SIGTERM as usize, Ordering::SeqCst);
        by_signal.request();
        assert_eq!(by_signal.requested().as_deref(), Some("signal SIGTERM"));
    }

    #[test]
    fn panic_messages_of_both_payload_types() {
        let string = std::panic::catch_unwind(|| panic!("Error {} !!!", "A")).unwrap_err();
        assert_eq!(panic_message(&*string), "Error A !!!");
        let literal =
            std::panic::catch_unwind(|| std::panic::panic_any("Error B !!!")).unwrap_err();
        assert_eq!(panic_message(&*literal), "Error B !!!");
    }
}
