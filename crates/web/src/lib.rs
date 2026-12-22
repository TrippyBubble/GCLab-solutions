//! GCLab in a browser: the engine built for `wasm32-wasip1`. The page (see `ui/src/web`) gives the module an
//! in-memory file system, writes a request `{"method", "params"}` into its memory and reads the answer
//! `{"ok"}` or `{"error"}` back, the same as `crates/devserver` does over HTTP.

use serde_json::{json, Value};

/// Memory for a request of `len` bytes; `gc_call` frees it.
#[no_mangle]
pub extern "C" fn gc_alloc(len: usize) -> *mut u8 {
    Box::into_raw(vec![0u8; len].into_boxed_slice()) as *mut u8
}

/// Runs one request. The answer is a block of 4 bytes of length (little-endian) followed by JSON; `gc_free` frees it.
///
/// # Safety
/// `ptr` must come from `gc_alloc(len)` and must not be used after the call.
#[no_mangle]
pub unsafe extern "C" fn gc_call(ptr: *mut u8, len: usize) -> *mut u8 {
    let body = Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, len));
    let v: Value = serde_json::from_slice(&body).unwrap_or(Value::Null);
    drop(body);
    let method = v["method"].as_str().unwrap_or("").to_string();
    let answer = match gclab_engine::call(&method, v["params"].clone()) {
        Ok(ok) => json!({ "ok": ok }),
        Err(e) => json!({ "error": e }),
    };
    let text = answer.to_string().into_bytes();
    let mut out = Vec::with_capacity(4 + text.len());
    out.extend_from_slice(&(text.len() as u32).to_le_bytes());
    out.extend_from_slice(&text);
    Box::into_raw(out.into_boxed_slice()) as *mut u8
}

/// Frees an answer of `gc_call`; `len` is its whole length, the 4 bytes included.
///
/// # Safety
/// `ptr` must come from `gc_call` and must not be used after the call.
#[no_mangle]
pub unsafe extern "C" fn gc_free(ptr: *mut u8, len: usize) {
    drop(Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, len)));
}
