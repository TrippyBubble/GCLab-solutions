//! The desktop shell. All logic lives in `gclab-engine` (and the GCLab core behind it); this file only
//! opens the window and carries calls between it and the engine.

use serde_json::Value;
use tauri::Emitter;

/// The one command of the app: `method` and `params` go straight to the engine. Core work runs on a
/// blocking thread so the window stays responsive.
#[tauri::command]
async fn rpc(method: String, params: Option<Value>) -> Result<Value, gclab_engine::CallError> {
    tauri::async_runtime::spawn_blocking(move || gclab_engine::call(&method, params.unwrap_or(Value::Null)))
        .await
        .unwrap_or_else(|e| Err(gclab_engine::CallError { message: format!("The calculation stopped: {e}"), core: None }))
}

/// GCLab as a tool for AI assistants: the Model Context Protocol over stdin and stdout, no window. On Windows
/// the release build is linked as a windows subsystem binary, which has no console attached when a parent
/// process starts it; the standard handles the assistant gives it still work, which is all this needs.
pub fn run_mcp() {
    gclab_mcp::serve()
}

pub fn run() {
    tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        // updates from the release feed in tauri.conf.json, checked against the public key there
        .plugin(tauri_plugin_updater::Builder::new().build())
        .plugin(tauri_plugin_process::init())
        // "Report a problem": opens the mail client or the issue form in the browser (URLs allowed in capabilities)
        .plugin(tauri_plugin_opener::init())
        .menu(|app| {
            use tauri::menu::{MenuBuilder, MenuItemBuilder, PredefinedMenuItem, SubmenuBuilder};
            // Items with a `gc-` id are the app's own: the window gets them as a `gc-menu` event and decides what
            // they mean (undo of the molecule or of a text field, depending on where the cursor is).
            let item = |id: &str, title: &str, key: Option<&str>| {
                let b = MenuItemBuilder::with_id(format!("gc-{id}"), title);
                match key { Some(k) => b.accelerator(k), None => b }.build(app)
            };
            let file = SubmenuBuilder::new(app, "File")
                .item(&item("new", "New…", Some("CmdOrCtrl+N"))?)
                .item(&item("open", "Open…", Some("CmdOrCtrl+O"))?)
                .item(&item("import", "Add Files to the Folder…", None)?)
                .item(&item("ncbi", "Download from NCBI…", None)?)
                .separator()
                .item(&item("save", "Save", Some("CmdOrCtrl+S"))?)
                .item(&item("close", "Close Tab", Some("CmdOrCtrl+W"))?)
                .build()?;
            let edit = SubmenuBuilder::new(app, "Edit")
                .item(&item("undo", "Undo", Some("CmdOrCtrl+Z"))?)
                .item(&item("redo", "Redo", Some("CmdOrCtrl+Shift+Z"))?)
                .separator()
                .item(&PredefinedMenuItem::cut(app, Some("Cut"))?)
                .item(&PredefinedMenuItem::copy(app, Some("Copy"))?)
                .item(&PredefinedMenuItem::paste(app, Some("Paste"))?)
                .item(&item("select-all", "Select All", Some("CmdOrCtrl+A"))?)
                .separator()
                .item(&item("find", "Find in Sequence…", Some("CmdOrCtrl+F"))?)
                .build()?;
            let gclab = SubmenuBuilder::new(app, "GCLab")
                .item(&item("about", "About GCLab", None)?)
                .item(&item("settings", "Settings…", Some("CmdOrCtrl+,"))?)
                .separator()
                .item(&PredefinedMenuItem::hide(app, Some("Hide GCLab"))?)
                .item(&PredefinedMenuItem::hide_others(app, Some("Hide Others"))?)
                .separator()
                .item(&PredefinedMenuItem::quit(app, Some("Quit GCLab"))?)
                .build()?;
            let view = SubmenuBuilder::new(app, "View")
                .item(&item("files", "File List", Some("CmdOrCtrl+Shift+L"))?)
                .item(&item("theme", "Light or Dark Theme", None)?)
                .build()?;
            let window = SubmenuBuilder::new(app, "Window")
                .item(&PredefinedMenuItem::minimize(app, Some("Minimize"))?)
                .item(&PredefinedMenuItem::maximize(app, Some("Zoom"))?)
                .item(&PredefinedMenuItem::fullscreen(app, Some("Full Screen"))?)
                .build()?;
            MenuBuilder::new(app).items(&[&gclab, &file, &edit, &view, &window]).build()
        })
        .on_menu_event(|app, event| {
            if let Some(what) = event.id().as_ref().strip_prefix("gc-") {
                let _ = app.emit("gc-menu", what);
            }
        })
        .invoke_handler(tauri::generate_handler![rpc])
        .run(tauri::generate_context!())
        .expect("GCLab could not start");
}
