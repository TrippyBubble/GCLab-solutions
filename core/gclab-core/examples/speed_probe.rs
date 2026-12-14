//! Measuring core calls without Python: `speed_probe <directory with {method,args}.json> [repeats] [directory for the replies]`.
use std::time::Instant;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let dir = &a[1];
    let reps: usize = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(15);
    let out = a.get(3);
    let only = std::env::var("ONLY").ok();
    let mut names: Vec<_> = std::fs::read_dir(dir).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.extension().map_or(false, |x| x == "json")).collect();
    names.sort();
    for p in names {
        let stem = p.file_stem().unwrap().to_string_lossy().to_string();
        if let Some(o) = &only { if !stem.contains(o.as_str()) { continue; } }
        let v: serde_json::Value = serde_json::from_slice(&std::fs::read(&p).unwrap()).unwrap();
        let m = v["method"].as_str().unwrap().to_string();
        let args = serde_json::to_vec(&v["args"]).unwrap();
        let mut res = gclab_core::api::call(&m, &args);
        let mut ts = Vec::new();
        let t_all = Instant::now();
        for _ in 0..reps.max(3) {
            let t = Instant::now();
            res = gclab_core::api::call(&m, &args);
            ts.push(t.elapsed().as_secs_f64() * 1e3);
            if t_all.elapsed().as_secs_f64() > 20.0 && ts.len() >= 3 { break; }
        }
        ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let r = res.as_ref().map(|v| v.len()).unwrap_or(0);
        println!("{stem:<16} median {:10.4} ms  min {:10.4} ms  out {} B{}", ts[ts.len() / 2], ts[0], r, if res.is_err() { "  ERR" } else { "" });
        if let Some(o) = out { std::fs::write(format!("{o}/{stem}.out"), res.unwrap_or_else(|e| e)).unwrap(); }
    }
}
