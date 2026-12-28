//! C entry points for MemoryManagerModule.
//!
//! The Fortran memory manager keeps a record per variable, with the id the
//! store gives it, and views the store's values through pointers.
//!
//! # Safety
//! Strings are null-terminated; `shape` holds `rank` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::{CStr, c_char, c_void};
use std::sync::{LazyLock, Mutex};

use super::{CharstrReader, Kind, MemoryStore};

/// The hybrid's single store (AGENTS.md).
static STORE: LazyLock<Mutex<MemoryStore>> = LazyLock::new(|| Mutex::new(MemoryStore::new()));

const INTEGER: i32 = 1;
const DOUBLE: i32 = 2;
const LOGICAL: i32 = 3;

fn kind(k: i32) -> Kind {
    match k {
        INTEGER => Kind::Integer,
        DOUBLE => Kind::Double,
        LOGICAL => Kind::Logical,
        _ => panic!("unknown memory kind {k}"),
    }
}

unsafe fn str_arg<'a>(s: *const c_char) -> &'a str {
    unsafe { CStr::from_ptr(s).to_str().unwrap_or("") }
}

unsafe fn shape_arg(rank: i32, shape: *const i32) -> Vec<usize> {
    let mut out = Vec::new();
    for i in 0..rank.max(0) as usize {
        out.push(unsafe { *shape.add(i) }.max(0) as usize);
    }
    out
}

/// Add a variable with zeroed values; return its id and set `data` to them.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mem_rs_allocate(
    path: *const c_char,
    name: *const c_char,
    kind_code: *const i32,
    rank: *const i32,
    shape: *const i32,
    data: *mut *mut c_void,
) -> i32 {
    unsafe {
        let mut store = STORE.lock().unwrap();
        let id = store.allocate(
            str_arg(path),
            str_arg(name),
            kind(*kind_code),
            &shape_arg(*rank, shape),
        );
        *data = store.vars[id - 1].data() as *mut c_void;
        id as i32
    }
}

/// Add a variable for values owned elsewhere; return its id.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mem_rs_checkin(
    path: *const c_char,
    name: *const c_char,
    kind_code: *const i32,
    rank: *const i32,
    shape: *const i32,
    data: *mut c_void,
    master_path: *const c_char,
    master_name: *const c_char,
) -> i32 {
    unsafe {
        let id = STORE.lock().unwrap().checkin(
            str_arg(path),
            str_arg(name),
            kind(*kind_code),
            &shape_arg(*rank, shape),
            data as *mut u8,
            str_arg(master_path),
            str_arg(master_name),
        );
        id as i32
    }
}

/// Add a variable that views `n` Fortran character strings of length `len`
/// at `data` (`rank` 0 for a scalar); return its id.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mem_rs_view_strings(
    path: *const c_char,
    name: *const c_char,
    len: *const i32,
    rank: *const i32,
    n: *const i32,
    data: *mut c_void,
) -> i32 {
    unsafe {
        let shape = if *rank > 0 {
            vec![(*n).max(0) as usize]
        } else {
            Vec::new()
        };
        let id = STORE.lock().unwrap().view_strings(
            str_arg(path),
            str_arg(name),
            (*len).max(0) as usize,
            &shape,
            data as *mut u8,
        );
        id as i32
    }
}

/// Add a variable for the `n` strings of the `CharacterStringType` array of
/// Fortran record `handle`; return its id.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mem_rs_view_charstr(
    path: *const c_char,
    name: *const c_char,
    len: *const i32,
    n: *const i32,
    handle: *mut c_void,
) -> i32 {
    unsafe {
        let id = STORE.lock().unwrap().view_charstr(
            str_arg(path),
            str_arg(name),
            (*len).max(0) as usize,
            (*n).max(0) as usize,
            handle as *mut u8,
        );
        id as i32
    }
}

/// Set the Fortran function that reads the strings of a
/// `CharacterStringType` array.
#[unsafe(no_mangle)]
pub extern "C" fn mem_rs_set_charstr_reader(f: CharstrReader) {
    STORE.lock().unwrap().charstr_reader = Some(f);
}

/// View the `n` strings of a variable at their new address `data`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mem_rs_move_strings(id: *const i32, n: *const i32, data: *mut c_void) {
    unsafe {
        STORE
            .lock()
            .unwrap()
            .move_strings(*id as usize, (*n).max(0) as usize, data as *mut u8);
    }
}

/// Give a variable a new shape, keeping the overlapping values; return the
/// address of its values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mem_rs_reallocate(
    id: *const i32,
    rank: *const i32,
    shape: *const i32,
) -> *mut c_void {
    unsafe {
        let mut store = STORE.lock().unwrap();
        let id = *id as usize;
        store.reallocate(id, &shape_arg(*rank, shape));
        store.vars[id - 1].data() as *mut c_void
    }
}

/// Point a variable at another variable's values, freeing its own.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mem_rs_reassign(id: *const i32, target_id: *const i32) {
    unsafe {
        STORE
            .lock()
            .unwrap()
            .reassign(*id as usize, *target_id as usize);
    }
}

/// Free a variable's values if the store owns them.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mem_rs_release(id: *const i32) {
    unsafe {
        STORE.lock().unwrap().release(*id as usize);
    }
}

/// Remove every variable.
#[unsafe(no_mangle)]
pub extern "C" fn mem_rs_clear() {
    STORE.lock().unwrap().clear();
}

/// Run `f` with the hybrid's store, for the entry points of a model that
/// read its variables.
pub fn with_store<R>(f: impl FnOnce(&mut MemoryStore) -> R) -> R {
    f(&mut STORE.lock().unwrap())
}
