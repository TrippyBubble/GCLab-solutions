//! GCLab as a tool for AI assistants: a Model Context Protocol server.
//!
//! `GCLab --mcp` runs this instead of opening a window: JSON-RPC 2.0 messages arrive on stdin, one per line,
//! and the answers go to stdout, one per line (the stdio transport of MCP). Everything else the app writes
//! goes to stderr, because anything on stdout that is not a message breaks the connection.
//!
//! The tools are thin wrappers over `gclab_engine::call`, so an assistant gets the same numbers as the window:
//! no calculation lives here. The server holds no document of its own — every tool names a file in the project
//! folder, reads it, computes, and answers. That is why it can run beside an open GCLab window without the two
//! fighting over a file; the one thing it never does is edit a file in place (`save_sequence` only writes new
//! files).

use serde_json::{json, Value};
use std::io::{BufRead, Write};

mod tools;

pub use tools::TOOLS;

/// The MCP revisions this server answers with. An assistant asks for one in `initialize`; a version we know is
/// echoed back, anything else gets our newest, which is what the specification asks for.
const PROTOCOL_VERSIONS: [&str; 3] = ["2025-06-18", "2025-03-26", "2024-11-05"];

/// Error codes of JSON-RPC 2.0.
const METHOD_NOT_FOUND: i64 = -32601;
const INVALID_PARAMS: i64 = -32602;

/// Reads messages from stdin and writes the answers to stdout until the input ends (the assistant closed the
/// connection, which is how MCP clients stop a server).
pub fn serve() {
    let stdin = std::io::stdin();
    let mut out = std::io::stdout();
    for line in stdin.lock().lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() { continue; }
        let Some(answer) = handle_line(&line) else { continue };
        if writeln!(out, "{answer}").is_err() { break; }
        let _ = out.flush();
    }
}

/// One line in, at most one line out: a notification (a message with no `id`) is answered with nothing, as
/// JSON-RPC requires.
fn handle_line(line: &str) -> Option<Value> {
    let message: Value = match serde_json::from_str(line) {
        Ok(v) => v,
        // -32700 is the parse error of JSON-RPC; without an id the answer carries a null one.
        Err(e) => return Some(json!({ "jsonrpc": "2.0", "id": Value::Null, "error": { "code": -32700, "message": e.to_string() } })),
    };
    let id = message.get("id").cloned();
    let method = message.get("method").and_then(Value::as_str).unwrap_or("");
    let params = message.get("params").cloned().unwrap_or(Value::Null);
    let result = dispatch(method, params);
    let id = id?;
    Some(match result {
        Ok(value) => json!({ "jsonrpc": "2.0", "id": id, "result": value }),
        Err((code, message)) => json!({ "jsonrpc": "2.0", "id": id, "error": { "code": code, "message": message } }),
    })
}

fn dispatch(method: &str, params: Value) -> Result<Value, (i64, String)> {
    match method {
        "initialize" => {
            let asked = params.get("protocolVersion").and_then(Value::as_str).unwrap_or("");
            let version = if PROTOCOL_VERSIONS.contains(&asked) { asked } else { PROTOCOL_VERSIONS[0] };
            Ok(json!({
                "protocolVersion": version,
                "capabilities": { "tools": { "listChanged": false } },
                "serverInfo": { "name": "gclab", "title": "GCLab", "version": gclab_engine::APP_VERSION },
                "instructions": instructions(),
            }))
        }
        "ping" => Ok(json!({})),
        "tools/list" => Ok(json!({ "tools": TOOLS.iter().map(tools::describe).collect::<Vec<_>>() })),
        "tools/call" => {
            let name = params.get("name").and_then(Value::as_str).unwrap_or("").to_string();
            let arguments = params.get("arguments").cloned().unwrap_or(json!({}));
            if !TOOLS.iter().any(|t| t.name == name) {
                return Err((INVALID_PARAMS, format!("no such tool: {name}")));
            }
            // A tool that fails answers as a result with `isError`, not as a JSON-RPC error: the assistant is
            // meant to see the text and try something else (MCP, "Tool execution errors").
            Ok(match tools::call(&name, &arguments) {
                Ok(text) => json!({ "content": [{ "type": "text", "text": text }], "isError": false }),
                Err(e) => json!({ "content": [{ "type": "text", "text": e }], "isError": true }),
            })
        }
        // Lists an assistant may ask for even when the server does not offer them.
        "resources/list" => Ok(json!({ "resources": [] })),
        "prompts/list" => Ok(json!({ "prompts": [] })),
        _ if method.starts_with("notifications/") => Ok(Value::Null),
        _ => Err((METHOD_NOT_FOUND, format!("no such method: {method}"))),
    }
}

fn instructions() -> String {
    format!(
        "GCLab works with DNA sequence files in the user's project folder ({}). Name a file by its file name, \
         for example \"pUC19 (example).gb\"; `list_sequences` shows what is there. Positions in answers and \
         arguments are 1-based and inclusive, as they are shown in GCLab and written in GenBank files. \
         Calculations are done by the GCLab core, so the numbers are the ones the user sees in the app. \
         Tools never change an existing file: `save_sequence` writes a new file beside the others.",
        tools::project_folder().display()
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ask(method: &str, params: Value) -> Value {
        let line = json!({ "jsonrpc": "2.0", "id": 1, "method": method, "params": params }).to_string();
        handle_line(&line).expect("a request is answered")
    }

    #[test]
    fn initialize_answers_with_the_asked_protocol_version() {
        let r = ask("initialize", json!({ "protocolVersion": "2024-11-05" }));
        assert_eq!(r["result"]["protocolVersion"], "2024-11-05");
        assert_eq!(r["result"]["serverInfo"]["name"], "gclab");
        assert_eq!(r["result"]["capabilities"]["tools"]["listChanged"], false);
        // an unknown version gets ours
        let r = ask("initialize", json!({ "protocolVersion": "1999-01-01" }));
        assert_eq!(r["result"]["protocolVersion"], PROTOCOL_VERSIONS[0]);
    }

    #[test]
    fn a_notification_is_not_answered() {
        let line = json!({ "jsonrpc": "2.0", "method": "notifications/initialized" }).to_string();
        assert!(handle_line(&line).is_none());
    }

    #[test]
    fn every_tool_is_listed_with_a_schema() {
        let r = ask("tools/list", Value::Null);
        let listed = r["result"]["tools"].as_array().expect("a list").clone();
        assert_eq!(listed.len(), TOOLS.len());
        for t in &listed {
            assert!(t["name"].is_string() && t["description"].is_string());
            assert_eq!(t["inputSchema"]["type"], "object");
            assert!(t["inputSchema"]["properties"].is_object());
        }
    }

    #[test]
    fn an_unknown_method_and_an_unknown_tool_answer_an_error() {
        assert_eq!(ask("no.such", Value::Null)["error"]["code"], METHOD_NOT_FOUND);
        assert_eq!(ask("tools/call", json!({ "name": "no_such_tool" }))["error"]["code"], INVALID_PARAMS);
    }

    #[test]
    fn a_tool_that_fails_answers_as_a_result_with_is_error() {
        let r = ask("tools/call", json!({ "name": "dna_tools", "arguments": { "sequence": "ACGT", "what": "no such thing" } }));
        assert!(r.get("error").is_none(), "a failing tool is not a JSON-RPC error");
        assert_eq!(r["result"]["isError"], true);
        assert!(r["result"]["content"][0]["text"].as_str().unwrap().contains("what"));
    }

    #[test]
    fn broken_json_answers_a_parse_error() {
        let r = handle_line("{not json").expect("an answer");
        assert_eq!(r["error"]["code"], -32700);
    }
}
