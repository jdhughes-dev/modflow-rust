//! Store of named simulation variables (MemoryManager.f90).
//!
//! Each numeric variable is found by its memory path and name and holds its
//! values in a buffer the store owns, or points to values owned elsewhere.
//! A buffer never moves while its variable holds it, so Fortran can keep a
//! pointer to it until the variable is reallocated or released. Shapes are in
//! Fortran order (column first).

pub mod ffi;

use std::collections::HashMap;

/// Type of a variable's values. Fortran logicals are stored as 4-byte
/// integers. Character strings are always Fortran's: the store views those
/// of a fixed length where they are, and reads each string of a
/// `CharacterStringType` array (of any length) through the Fortran.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Kind {
    Integer,
    Double,
    Logical,
    Character(usize),
    CharacterString(usize),
}

/// Where a variable's values are.
#[derive(Debug)]
pub enum Storage {
    /// integers or logicals owned by the store
    Integers(Vec<i32>),
    /// doubles owned by the store
    Doubles(Vec<f64>),
    /// values owned elsewhere: an array checked in, or another variable's
    /// values after a reassignment
    Borrowed(*mut u8),
    /// values freed
    Released,
}

#[derive(Debug)]
pub struct Variable {
    pub path: String,
    pub name: String,
    pub kind: Kind,
    pub shape: Vec<usize>,
    pub storage: Storage,
    /// (path, name) of the variable whose values these are, if not this one
    pub master: Option<(String, String)>,
    pub nrealloc: u32,
}

// SAFETY: a borrowed address is only read through the Fortran that gave it,
// on the one thread the simulation runs on
unsafe impl Send for Variable {}

impl Variable {
    /// Number of values.
    pub fn len(&self) -> usize {
        self.shape.iter().product()
    }

    /// Whether the variable has no values.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Address of the values, or null once released.
    pub fn data(&mut self) -> *mut u8 {
        match &mut self.storage {
            Storage::Integers(v) => v.as_mut_ptr() as *mut u8,
            Storage::Doubles(v) => v.as_mut_ptr() as *mut u8,
            Storage::Borrowed(p) => *p,
            Storage::Released => std::ptr::null_mut(),
        }
    }
}

/// Zeroed storage for `n` values of a kind.
fn new_storage(kind: Kind, n: usize) -> Storage {
    match kind {
        Kind::Integer | Kind::Logical => Storage::Integers(vec![0; n]),
        Kind::Double => Storage::Doubles(vec![0.0; n]),
        Kind::Character(_) | Kind::CharacterString(_) => Storage::Released,
    }
}

/// The Fortran function that copies string `i` (1-based) of the
/// `CharacterStringType` array of a Fortran record, `handle`, to `out`, at
/// most `len` characters, and returns the string's length.
pub type CharstrReader = extern "C" fn(handle: *mut u8, i: i32, out: *mut u8, len: i32) -> i32;

/// Variables in the order they were added. A variable's id is its position
/// plus one, so 0 can mean none. The same path and name may be added more
/// than once, as in the Fortran; the index finds the first.
#[derive(Debug, Default)]
pub struct MemoryStore {
    vars: Vec<Variable>,
    index: HashMap<(String, String), usize>,
    /// how strings of `CharacterStringType` arrays are read
    pub charstr_reader: Option<CharstrReader>,
}

impl MemoryStore {
    pub fn new() -> Self {
        Self::default()
    }

    /// Variable with an id.
    pub fn get(&self, id: usize) -> Option<&Variable> {
        self.vars.get(id.checked_sub(1)?)
    }

    fn get_mut(&mut self, id: usize) -> Option<&mut Variable> {
        self.vars.get_mut(id.checked_sub(1)?)
    }

    /// Id of the first variable added with a path and name.
    pub fn find(&self, path: &str, name: &str) -> Option<usize> {
        self.index
            .get(&(path.to_string(), name.to_string()))
            .copied()
    }

    /// Address of the values of the variable with a path and name, or null
    /// when there is none or its values were freed.
    pub fn data_of(&mut self, path: &str, name: &str) -> *mut u8 {
        match self.find(path, name) {
            Some(id) => self.vars[id - 1].data(),
            None => std::ptr::null_mut(),
        }
    }

    /// Number of values of the variable with a path and name, or 0.
    pub fn len_of(&self, path: &str, name: &str) -> usize {
        match self.find(path, name) {
            Some(id) => self.vars[id - 1].len(),
            None => 0,
        }
    }

    /// The value of the scalar variable with a path and name, or the
    /// default when there is none.
    ///
    /// # Safety
    /// The variable holds a value of type `T`.
    pub unsafe fn scalar<T: Copy + Default>(&mut self, path: &str, name: &str) -> T {
        let p = self.data_of(path, name) as *const T;
        if p.is_null() {
            T::default()
        } else {
            unsafe { *p }
        }
    }

    fn add(&mut self, var: Variable) -> usize {
        self.vars.push(var);
        let id = self.vars.len();
        let v = &self.vars[id - 1];
        self.index
            .entry((v.path.clone(), v.name.clone()))
            .or_insert(id);
        id
    }

    /// Add a variable with zeroed values; return its id.
    pub fn allocate(&mut self, path: &str, name: &str, kind: Kind, shape: &[usize]) -> usize {
        let n = shape.iter().product();
        self.add(Variable {
            path: path.to_string(),
            name: name.to_string(),
            kind,
            shape: shape.to_vec(),
            storage: new_storage(kind, n),
            master: None,
            nrealloc: 0,
        })
    }

    /// Add a variable for values owned elsewhere; return its id.
    #[allow(clippy::too_many_arguments)]
    pub fn checkin(
        &mut self,
        path: &str,
        name: &str,
        kind: Kind,
        shape: &[usize],
        data: *mut u8,
        master_path: &str,
        master_name: &str,
    ) -> usize {
        self.add(Variable {
            path: path.to_string(),
            name: name.to_string(),
            kind,
            shape: shape.to_vec(),
            storage: Storage::Borrowed(data),
            master: Some((master_path.to_string(), master_name.to_string())),
            nrealloc: 0,
        })
    }

    /// Add a variable that views Fortran character strings of length `len`
    /// at `data`; return its id.
    pub fn view_strings(
        &mut self,
        path: &str,
        name: &str,
        len: usize,
        shape: &[usize],
        data: *mut u8,
    ) -> usize {
        self.add(Variable {
            path: path.to_string(),
            name: name.to_string(),
            kind: Kind::Character(len),
            shape: shape.to_vec(),
            storage: Storage::Borrowed(data),
            master: None,
            nrealloc: 0,
        })
    }

    /// Add a variable for the `CharacterStringType` array of the Fortran
    /// record `handle`, its strings read with `charstr_reader`; return its
    /// id.
    pub fn view_charstr(
        &mut self,
        path: &str,
        name: &str,
        len: usize,
        n: usize,
        handle: *mut u8,
    ) -> usize {
        self.add(Variable {
            path: path.to_string(),
            name: name.to_string(),
            kind: Kind::CharacterString(len),
            shape: vec![n],
            storage: Storage::Borrowed(handle),
            master: None,
            nrealloc: 0,
        })
    }

    /// View the strings of a variable at their new address after Fortran
    /// reallocated them with `n` values.
    pub fn move_strings(&mut self, id: usize, n: usize, data: *mut u8) {
        if let Some(var) = self.get_mut(id) {
            var.storage = Storage::Borrowed(data);
            var.shape = vec![n];
            var.nrealloc += 1;
        }
    }

    /// The character strings of the variable with a path and name, without
    /// trailing blanks; empty when there is none.
    pub fn strings(&mut self, path: &str, name: &str) -> Vec<String> {
        let Some(id) = self.find(path, name) else {
            return Vec::new();
        };
        let reader = self.charstr_reader;
        let var = &mut self.vars[id - 1];
        let n = var.len();
        let p = var.data();
        if p.is_null() {
            return Vec::new();
        }
        let len = match var.kind {
            Kind::Character(len) if len > 0 => len,
            Kind::CharacterString(_) => {
                let Some(read) = reader else {
                    return Vec::new();
                };
                return (1..=n as i32).map(|i| read_charstr(read, p, i)).collect();
            }
            _ => return Vec::new(),
        };
        // SAFETY: Fortran holds n strings of len bytes at p
        let bytes = unsafe { std::slice::from_raw_parts(p, n * len) };
        bytes
            .chunks(len)
            .map(|c| String::from_utf8_lossy(c).trim_end().to_string())
            .collect()
    }

    /// Write `values` to the first strings of the fixed-length character
    /// variable with a path and name, each padded with blanks or cut to the
    /// variable's length; returns false when there is no such variable.
    pub fn set_strings(&mut self, path: &str, name: &str, values: &[String]) -> bool {
        let Some(id) = self.find(path, name) else {
            return false;
        };
        let var = &mut self.vars[id - 1];
        let Kind::Character(len) = var.kind else {
            return false;
        };
        let n = var.len().min(values.len());
        let p = var.data();
        if p.is_null() {
            return n == 0;
        }
        // SAFETY: Fortran holds var.len() strings of len bytes at p
        let bytes = unsafe { std::slice::from_raw_parts_mut(p, n * len) };
        for (chunk, v) in bytes.chunks_mut(len).zip(values) {
            chunk.fill(b' ');
            let k = v.len().min(len);
            chunk[..k].copy_from_slice(&v.as_bytes()[..k]);
        }
        true
    }

    /// The character string of the scalar variable with a path and name,
    /// without trailing blanks; empty when there is none.
    pub fn string(&mut self, path: &str, name: &str) -> String {
        self.strings(path, name)
            .into_iter()
            .next()
            .unwrap_or_default()
    }

    /// Give a variable a new shape and its own zeroed values, keeping the
    /// values where the old and new shapes overlap. Values it borrowed are
    /// copied, not freed.
    pub fn reallocate(&mut self, id: usize, shape: &[usize]) {
        let Some(var) = self.get_mut(id) else {
            return;
        };
        let mut new = new_storage(var.kind, shape.iter().product());
        // the first dimension is a column of a 2d array
        let (old_ncol, old_nrow) = columns_rows(&var.shape);
        let (ncol, nrow) = columns_rows(shape);
        let old = var.data();
        if !old.is_null() {
            for i in 0..old_nrow.min(nrow) {
                for j in 0..old_ncol.min(ncol) {
                    let from = i * old_ncol + j;
                    let to = i * ncol + j;
                    // SAFETY: from < old length and to < new length
                    unsafe {
                        match &mut new {
                            Storage::Integers(v) => v[to] = *(old as *const i32).add(from),
                            Storage::Doubles(v) => v[to] = *(old as *const f64).add(from),
                            _ => {}
                        }
                    }
                }
            }
        }
        var.storage = new;
        var.shape = shape.to_vec();
        var.master = None;
        var.nrealloc += 1;
    }

    /// Point a variable at another variable's values, freeing its own.
    pub fn reassign(&mut self, id: usize, target_id: usize) {
        let Some(target) = self.get_mut(target_id) else {
            return;
        };
        let data = target.data();
        let shape = target.shape.clone();
        let master = (target.path.clone(), target.name.clone());
        let Some(var) = self.get_mut(id) else {
            return;
        };
        var.storage = Storage::Borrowed(data);
        var.shape = shape;
        var.master = Some(master);
    }

    /// Free a variable's values if the store owns them.
    pub fn release(&mut self, id: usize) {
        if let Some(var) = self.get_mut(id) {
            var.storage = Storage::Released;
        }
    }

    /// Remove every variable.
    pub fn clear(&mut self) {
        self.vars.clear();
        self.index.clear();
    }
}

/// String `i` (1-based) of the `CharacterStringType` array of Fortran
/// record `handle`, without trailing blanks.
fn read_charstr(read: CharstrReader, handle: *mut u8, i: i32) -> String {
    let mut buf = vec![b' '; 64];
    let mut n = read(handle, i, buf.as_mut_ptr(), buf.len() as i32).max(0) as usize;
    if n > buf.len() {
        buf.resize(n, b' ');
        n = read(handle, i, buf.as_mut_ptr(), buf.len() as i32).max(0) as usize;
    }
    String::from_utf8_lossy(&buf[..n.min(buf.len())])
        .trim_end()
        .to_string()
}

/// Columns and rows of a 1d or 2d shape; a 1d array is one row.
fn columns_rows(shape: &[usize]) -> (usize, usize) {
    match shape {
        [] => (1, 1),
        [n] => (*n, 1),
        [ncol, nrow, ..] => (*ncol, *nrow),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn doubles(store: &mut MemoryStore, id: usize) -> Vec<f64> {
        let var = store.get_mut(id).unwrap();
        let n = var.len();
        let p = var.data() as *const f64;
        (0..n).map(|i| unsafe { *p.add(i) }).collect()
    }

    #[test]
    fn allocated_values_are_zero_and_stay_in_place() {
        let mut store = MemoryStore::new();
        let id = store.allocate("GWF/NPF", "K", Kind::Double, &[3]);
        let p = store.get_mut(id).unwrap().data();
        store.allocate("GWF/NPF", "K33", Kind::Double, &[100]);
        assert_eq!(store.get_mut(id).unwrap().data(), p);
        assert_eq!(doubles(&mut store, id), [0.0, 0.0, 0.0]);
        assert_eq!(store.find("GWF/NPF", "K33"), Some(2));
    }

    #[test]
    fn reallocation_keeps_the_overlap_of_each_column() {
        let mut store = MemoryStore::new();
        let id = store.allocate("A", "X", Kind::Double, &[2, 2]);
        let p = store.get_mut(id).unwrap().data() as *mut f64;
        for (i, v) in [1.0, 2.0, 3.0, 4.0].iter().enumerate() {
            unsafe { *p.add(i) = *v };
        }
        store.reallocate(id, &[3, 1]);
        assert_eq!(doubles(&mut store, id), [1.0, 2.0, 0.0]);
        assert_eq!(store.get(id).unwrap().nrealloc, 1);
    }

    #[test]
    fn reassigned_variables_share_values_and_duplicates_stay_apart() {
        let mut store = MemoryStore::new();
        let a = store.allocate("A", "X", Kind::Integer, &[4]);
        let b = store.allocate("B", "X", Kind::Integer, &[1]);
        store.reassign(b, a);
        let pa = store.get_mut(a).unwrap().data();
        assert_eq!(store.get_mut(b).unwrap().data(), pa);
        assert_eq!(store.get(b).unwrap().shape, [4]);
        let again = store.allocate("A", "X", Kind::Integer, &[2]);
        assert_ne!(again, a);
        assert_eq!(store.find("A", "X"), Some(a));
        store.release(a);
        assert!(store.get_mut(a).unwrap().data().is_null());
    }

    #[test]
    fn strings_are_read_where_fortran_keeps_them() {
        let mut store = MemoryStore::new();
        let mut a = *b"STAGE COND  ";
        store.view_strings("P", "AUXNAME", 6, &[2], a.as_mut_ptr());
        assert_eq!(store.strings("P", "AUXNAME"), ["STAGE", "COND"]);
        let mut b = *b"TRANSIENT   ";
        store.view_strings("P", "STORAGE", 12, &[], b.as_mut_ptr());
        assert_eq!(store.string("P", "STORAGE"), "TRANSIENT");
        let mut c = *b"      X     RCH   ";
        let id = store.find("P", "AUXNAME").unwrap();
        store.move_strings(id, 3, c.as_mut_ptr());
        assert_eq!(store.strings("P", "AUXNAME"), ["", "X", "RCH"]);
        assert!(store.strings("P", "NONE").is_empty());
        assert!(store.set_strings(
            "P",
            "AUXNAME",
            &["AB".to_string(), "TOOLONGNAME".to_string()]
        ));
        assert_eq!(store.strings("P", "AUXNAME"), ["AB", "TOOLON", "RCH"]);
    }

    /// Strings of a fake Fortran record: a list of Rust strings.
    extern "C" fn read_test(handle: *mut u8, i: i32, out: *mut u8, len: i32) -> i32 {
        let list = unsafe { &*(handle as *const Vec<String>) };
        let s = list[(i - 1) as usize].as_bytes();
        let n = s.len().min(len as usize);
        unsafe { std::ptr::copy_nonoverlapping(s.as_ptr(), out, n) };
        s.len() as i32
    }

    #[test]
    fn character_string_arrays_are_read_through_the_fortran() {
        let mut store = MemoryStore::new();
        let mut list = vec!["PRINT".to_string(), "x".repeat(100), "SAVE  ".to_string()];
        let handle = &mut list as *mut Vec<String> as *mut u8;
        let id = store.view_charstr("OC", "OCACTION", 300, 2, handle);
        assert!(store.strings("OC", "OCACTION").is_empty());
        store.charstr_reader = Some(read_test);
        assert_eq!(
            store.strings("OC", "OCACTION"),
            ["PRINT".to_string(), "x".repeat(100)]
        );
        store.move_strings(id, 3, handle);
        assert_eq!(store.strings("OC", "OCACTION")[2], "SAVE");
        store.release(id);
        assert!(store.strings("OC", "OCACTION").is_empty());
    }
}
