//! `cargo run -p gclab-devserver`: the built UI (ui/dist) and the engine on http://127.0.0.1:4318, so the
//! interface can be developed and checked in a browser. POST /rpc {"method", "params"} answers
//! {"ok": value} or {"error": {...}}, the same as the Tauri command.

use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use tiny_http::{Header, Method, Response, Server};

fn main() {
    let addr = std::env::var("GCLAB_ADDR").unwrap_or_else(|_| "127.0.0.1:4318".into());
    let root: PathBuf = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../ui/dist");
    let server = Server::http(&addr).expect("port is busy");
    eprintln!("GCLab in a browser: http://{addr}");
    for mut req in server.incoming_requests() {
        let url = req.url().split('?').next().unwrap_or("/").to_string();
        if req.method() == &Method::Post && url == "/rpc" {
            let mut body = String::new();
            let _ = req.as_reader().read_to_string(&mut body);
            let v: Value = serde_json::from_str(&body).unwrap_or(Value::Null);
            let method = v["method"].as_str().unwrap_or("").to_string();
            let answer = match gclab_engine::call(&method, v["params"].clone()) {
                Ok(ok) => json!({ "ok": ok }),
                Err(e) => json!({ "error": e }),
            };
            let _ = req.respond(Response::from_string(answer.to_string()).with_header(Header::from_bytes("Content-Type", "application/json").unwrap()));
            continue;
        }
        let rel = if url == "/" { "index.html".to_string() } else { url.trim_start_matches('/').to_string() };
        let path = root.join(&rel);
        let ok = !rel.contains("..") && path.is_file();
        let path = if ok { path } else { root.join("index.html") };
        match std::fs::read(&path) {
            Ok(bytes) => {
                let mime = match path.extension().and_then(|e| e.to_str()).unwrap_or("") {
                    "html" => "text/html; charset=utf-8",
                    "js" => "text/javascript",
                    "css" => "text/css",
                    "svg" => "image/svg+xml",
                    "png" => "image/png",
                    "woff2" => "font/woff2",
                    _ => "application/octet-stream",
                };
                let _ = req.respond(Response::from_data(bytes).with_header(Header::from_bytes("Content-Type", mime).unwrap()));
            }
            Err(_) => { let _ = req.respond(Response::from_string("run npm run build first").with_status_code(404)); }
        }
    }
}
