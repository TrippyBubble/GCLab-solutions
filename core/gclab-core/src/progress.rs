//! Progress of long computations and their cancellation: the bridge installs a callback for the duration of a call, and
//! the computation reports the fraction of the work done and, when needed, the stage and the number of steps completed.
//! The callback is invoked only from the thread in which the core call was started.

use std::cell::RefCell;

type Callback = Box<dyn FnMut(f64, i64, i64, i64) -> bool>;
thread_local! { static CB: RefCell<Option<Callback>> = const { RefCell::new(None) }; }

/// A call to `f` with the progress callback `cb(fraction, stage, done, total)` (returning false means: interrupt).
pub fn with<R>(cb: Callback, f: impl FnOnce() -> R) -> R {
    CB.with(|c| *c.borrow_mut() = Some(cb));
    struct Reset;
    impl Drop for Reset { fn drop(&mut self) { CB.with(|c| *c.borrow_mut() = None); } }
    let _g = Reset;
    f()
}

/// Report the fraction of the work done (0…1); false — the computation has been asked to stop.
pub fn report(fraction: f64) -> bool { report_stage(0, 0, 0, fraction) }

/// The same, with the computation's stage and a count of the stage's steps.
pub fn report_stage(stage: i64, done: i64, total: i64, fraction: f64) -> bool {
    CB.with(|c| match c.borrow_mut().as_mut() { Some(cb) => cb(fraction, stage, done, total), None => true })
}
