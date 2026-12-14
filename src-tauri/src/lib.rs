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
        .unwrap_or_else(|e| Err(gclab_engine::CallError { message: format!("Расчёт прервался: {e}"), core: None }))
}

pub fn run() {
    tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        .menu(|app| {
            use tauri::menu::{MenuBuilder, MenuItemBuilder, PredefinedMenuItem, SubmenuBuilder};
            // Items with a `gc-` id are the app's own: the window gets them as a `gc-menu` event and decides what
            // they mean (undo of the molecule or of a text field, depending on where the cursor is).
            let item = |id: &str, title: &str, key: Option<&str>| {
                let b = MenuItemBuilder::with_id(format!("gc-{id}"), title);
                match key { Some(k) => b.accelerator(k), None => b }.build(app)
            };
            let file = SubmenuBuilder::new(app, "Файл")
                .item(&item("new", "Создать…", Some("CmdOrCtrl+N"))?)
                .item(&item("open", "Открыть…", Some("CmdOrCtrl+O"))?)
                .item(&item("import", "Добавить файлы в папку…", None)?)
                .item(&item("ncbi", "Загрузить из NCBI…", None)?)
                .separator()
                .item(&item("save", "Сохранить", Some("CmdOrCtrl+S"))?)
                .item(&item("close", "Закрыть вкладку", Some("CmdOrCtrl+W"))?)
                .build()?;
            let edit = SubmenuBuilder::new(app, "Правка")
                .item(&item("undo", "Отменить", Some("CmdOrCtrl+Z"))?)
                .item(&item("redo", "Повторить", Some("CmdOrCtrl+Shift+Z"))?)
                .separator()
                .item(&PredefinedMenuItem::cut(app, Some("Вырезать"))?)
                .item(&PredefinedMenuItem::copy(app, Some("Копировать"))?)
                .item(&PredefinedMenuItem::paste(app, Some("Вставить"))?)
                .item(&item("select-all", "Выделить всё", Some("CmdOrCtrl+A"))?)
                .separator()
                .item(&item("find", "Найти в последовательности…", Some("CmdOrCtrl+F"))?)
                .build()?;
            let gclab = SubmenuBuilder::new(app, "GCLab")
                .item(&item("about", "О программе GCLab", None)?)
                .item(&item("settings", "Настройки…", Some("CmdOrCtrl+,"))?)
                .separator()
                .item(&PredefinedMenuItem::hide(app, Some("Скрыть GCLab"))?)
                .item(&PredefinedMenuItem::hide_others(app, Some("Скрыть остальные"))?)
                .separator()
                .item(&PredefinedMenuItem::quit(app, Some("Завершить GCLab"))?)
                .build()?;
            let view = SubmenuBuilder::new(app, "Вид")
                .item(&item("files", "Список файлов", Some("CmdOrCtrl+Shift+L"))?)
                .item(&item("theme", "Светлая или тёмная тема", None)?)
                .build()?;
            let window = SubmenuBuilder::new(app, "Окно")
                .item(&PredefinedMenuItem::minimize(app, Some("Свернуть"))?)
                .item(&PredefinedMenuItem::maximize(app, Some("Увеличить"))?)
                .item(&PredefinedMenuItem::fullscreen(app, Some("Во весь экран"))?)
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
