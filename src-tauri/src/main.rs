// No console window on Windows in release builds.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

fn main() {
    // `GCLab --mcp` is the app as a tool for an AI assistant: it speaks the Model Context Protocol on stdin and
    // stdout and opens no window. The assistant starts it itself; see docs/mcp.md.
    if std::env::args().skip(1).any(|a| a == "--mcp") {
        gclab_app::run_mcp();
        return;
    }
    gclab_app::run()
}
