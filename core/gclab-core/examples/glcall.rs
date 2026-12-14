//! Calling the core from the command line — for cross-checks and measurements.
//! Input (stdin): lines of «method<TAB>JSON array of arguments». Output: one JSON line of the result per call
//! (an error is a line of «!» followed by the error's JSON). `--time N`: repeat every call N times and print to stderr
//! «method<TAB>shortest time, ms»; `--quiet` — do not print the results.
use std::io::{BufRead, Write};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut repeat = 0usize;
    let mut quiet = false;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--time" => { repeat = args.get(i + 1).and_then(|s| s.parse().ok()).unwrap_or(1); i += 1; }
            "--quiet" => quiet = true,
            _ => {}
        }
        i += 1;
    }
    let stdin = std::io::stdin();
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    for line in stdin.lock().lines() {
        let line = line.expect("stdin");
        let Some((method, a)) = line.split_once('\t') else { continue };
        let mut best = f64::INFINITY;
        let mut result = gclab_core::api::call(method, a.as_bytes());
        for _ in 0..repeat {
            let t = Instant::now();
            result = gclab_core::api::call(method, a.as_bytes());
            best = best.min(t.elapsed().as_secs_f64() * 1000.0);
        }
        if repeat > 0 { eprintln!("{method}\t{best:.4}"); }
        if !quiet {
            match &result {
                Ok(v) => { out.write_all(v).unwrap(); }
                Err(e) => { out.write_all(b"!").unwrap(); out.write_all(e).unwrap(); }
            }
            out.write_all(b"\n").unwrap();
        }
    }
}
