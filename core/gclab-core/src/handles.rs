//! Long-lived core objects addressed by number: the things that are expensive to build and that the application uses
//! many times in a row (for example the sequence index for a batch of Sanger reads). The application frees the number itself.

use std::any::Any;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

static STORE: Mutex<Option<(u64, HashMap<u64, Arc<dyn Any + Send + Sync>>)>> = Mutex::new(None);

pub fn put<T: Any + Send + Sync>(v: T) -> u64 {
    let mut g = STORE.lock().unwrap_or_else(|e| e.into_inner());
    let (next, map) = g.get_or_insert_with(|| (1, HashMap::new()));
    let id = *next;
    *next += 1;
    map.insert(id, Arc::new(v));
    id
}

pub fn get<T: Any + Send + Sync>(id: u64) -> Option<Arc<T>> {
    let g = STORE.lock().unwrap_or_else(|e| e.into_inner());
    g.as_ref()?.1.get(&id).cloned().and_then(|a| a.downcast::<T>().ok())
}

pub fn drop_handle(id: u64) {
    let mut g = STORE.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((_, map)) = g.as_mut() { map.remove(&id); }
}
