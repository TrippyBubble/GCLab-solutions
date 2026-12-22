//! Parallel computation on standard-library threads (no external dependencies): the order of the result matches the input.

use std::sync::atomic::{AtomicUsize, Ordering};

use std::time::{Duration, Instant};

/// How many threads may be occupied: the number of logical cores (at most 16), or `GCLAB_THREADS` when it is set
/// (1 — everything in the calling thread; that way batch processing in K processes does not start K × cores threads).
pub fn threads() -> usize {
    static T: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *T.get_or_init(|| {
        let auto = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(16);
        std::env::var("GCLAB_THREADS").ok().and_then(|v| v.trim().parse::<usize>().ok()).filter(|&n| n >= 1).map_or(auto, |n| n.min(64))
    })
}

/// How much of a list is computed in the calling thread before the other threads are brought in. Starting a thread
/// costs tens of microseconds, so short work (a batch of Tm values, the restriction digest of a plasmid) is faster
/// without them, and under load (several processes at once) extra threads only take cores from one another.
const SERIAL_BUDGET: Duration = Duration::from_micros(400);

/// A map over the elements on several threads; for short lists and short work it runs on the current thread.
/// The result and its order do not depend on the number of threads: every element is computed by the same `f`.
pub fn map<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let t = threads();
    if t <= 1 || items.len() < 8 { return items.iter().map(&f).collect(); }
    // First in the calling thread, until the budget runs out: a short list is simply finished here.
    let started = Instant::now();
    let mut head: Vec<R> = Vec::with_capacity(items.len());
    for it in items {
        head.push(f(it));
        if started.elapsed() >= SERIAL_BUDGET { break; }
    }
    let done = head.len();
    if done == items.len() { return head; }
    let rest = &items[done..];
    // As many threads as give each one about a budget's worth of work (estimated from what has already been computed),
    // but never fewer than two: elements can differ in cost, and the estimate from the first ones may turn out too low.
    let per_item = started.elapsed().as_secs_f64() / done as f64;
    let work = per_item * rest.len() as f64;
    let k = ((work / SERIAL_BUDGET.as_secs_f64()) as usize).max(2).min(t).min(rest.len());
    if k <= 1 { head.extend(rest.iter().map(&f)); return head; }
    let next = AtomicUsize::new(0);
    let worker = || {
        let mut out = vec![];
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= rest.len() { break; }
            out.push((i, f(&rest[i])));
        }
        out
    };
    let mut parts: Vec<Vec<(usize, R)>> = std::thread::scope(|s| {
        let hs: Vec<_> = (1..k).map(|_| s.spawn(&worker)).collect();
        let mine = worker();
        let mut all = vec![mine];
        all.extend(hs.into_iter().map(|h| h.join().expect("worker")));
        all
    });
    let mut all: Vec<(usize, R)> = parts.drain(..).flatten().collect();
    all.sort_unstable_by_key(|p| p.0);
    head.extend(all.into_iter().map(|p| p.1));
    head
}

/// Two independent computations at once: the second in its own thread. With one thread (`GCLAB_THREADS=1`, or a
/// platform without threads, such as WebAssembly in a browser) they run one after the other.
pub fn join<A, B: Send>(first: impl FnOnce() -> A, second: impl FnOnce() -> B + Send) -> (A, B) {
    if threads() <= 1 { return (first(), second()); }
    std::thread::scope(|s| {
        let h = s.spawn(second);
        let a = first();
        (a, h.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
    })
}

/// A map on several threads; the calling thread waits for finished elements and after each one calls `on_done(how many
/// are ready)`. Returning false from `on_done` stops the computation: None (the elements already started are finished).
pub fn map_progress<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync, mut on_done: impl FnMut(usize) -> bool) -> Option<Vec<R>> {
    use std::sync::atomic::AtomicBool;
    use std::sync::mpsc;
    let t = threads().min(items.len()).max(1);
    if t <= 1 {
        let mut out = Vec::with_capacity(items.len());
        for it in items {
            out.push(f(it));
            if !on_done(out.len()) { return None; }
        }
        return Some(out);
    }
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    let (tx, rx) = mpsc::channel::<(usize, R)>();
    let mut slots: Vec<Option<R>> = (0..items.len()).map(|_| None).collect();
    let mut cancelled = false;
    std::thread::scope(|s| {
        for _ in 0..t {
            let tx = tx.clone();
            let (next, stop, f) = (&next, &stop, &f);
            s.spawn(move || loop {
                if stop.load(Ordering::Relaxed) { break; }
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= items.len() { break; }
                if tx.send((i, f(&items[i]))).is_err() { break; }
            });
        }
        drop(tx);
        let mut done = 0;
        for (i, r) in rx {
            slots[i] = Some(r);
            done += 1;
            if !cancelled && !on_done(done) { cancelled = true; stop.store(true, Ordering::Relaxed); }
        }
    });
    if cancelled { return None; }
    Some(slots.into_iter().map(|x| x.expect("result")).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn map_keeps_order_for_short_and_long_work() {
        let short: Vec<u64> = (0..1000).collect();
        assert_eq!(map(&short, |x| x * 3), short.iter().map(|x| x * 3).collect::<Vec<_>>());
        // Long-running elements: the calling thread's budget runs out and the rest is divided between the threads.
        let long: Vec<u64> = (0..64).collect();
        let slow = |x: &u64| { let t = Instant::now(); while t.elapsed() < Duration::from_micros(150) {} x + 1 };
        assert_eq!(map(&long, slow), long.iter().map(|x| x + 1).collect::<Vec<_>>());
        assert!(map(&Vec::<u8>::new(), |x| *x).is_empty());
    }
}
