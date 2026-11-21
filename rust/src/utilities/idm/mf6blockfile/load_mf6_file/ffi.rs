//! C entry points for LoadMf6FileModule.
//!
//! A file is read once into a handle; the Fortran loader then copies each
//! value of its non-list blocks into the memory manager. Values are 1-based,
//! as the Fortran stores them.
//!
//! # Safety
//! Strings are null-terminated; output buffers hold at least the length
//! passed with them.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::{CStr, c_char};
use std::path::Path;
use std::sync::Mutex;

use super::{DisKind, LoadContext, Mark, ModelGrid, load_blocks};
use crate::utilities::idm::definition;
use crate::utilities::idm::input_definition::{ComponentDef, ParamDef, ParamType};
use crate::utilities::idm::input_value::{BlockData, SignedIndex, TsDouble, Value};

const KEYWORD: i32 = 1;
const INTEGER: i32 = 2;
const DOUBLE: i32 = 3;
const STRING: i32 = 4;
const STRINGS: i32 = 5;
const INTEGER_ARRAY: i32 = 6;
const DOUBLE_ARRAY: i32 = 7;

/// One value to store, named by its DFN tag.
#[derive(Debug, Default, PartialEq)]
struct Item {
    tag: &'static str,
    kind: i32,
    ints: Vec<i32>,
    dbls: Vec<f64>,
    strs: Vec<String>,
    /// block lines read before the value is stored, and the array files it
    /// opened
    mark: Mark,
}

impl Item {
    fn len(&self) -> usize {
        match self.kind {
            KEYWORD => 0,
            INTEGER | INTEGER_ARRAY => self.ints.len(),
            DOUBLE | DOUBLE_ARRAY => self.dbls.len(),
            _ => self.strs.len(),
        }
    }
}

/// Non-list blocks of one file, in file order.
#[derive(Debug, Default)]
struct StaticFile {
    blocks: Vec<(&'static str, Vec<Item>)>,
}

/// Files open between `idm_rs_open` and `idm_rs_close`. The hybrid has one
/// simulation, so this is its single instance (AGENTS.md).
static FILES: Mutex<Vec<Option<StaticFile>>> = Mutex::new(Vec::new());

fn index1(i: Option<u32>) -> i32 {
    i.map_or(0, |v| v as i32 + 1)
}

fn signed1(s: SignedIndex) -> i32 {
    let v = s.index as i32 + 1;
    if s.negative { -v } else { v }
}

/// Add the values the Fortran loader stores for one parameter.
fn flatten(p: &'static ParamDef, v: &Value, out: &mut Vec<Item>) -> Result<(), String> {
    let item = |kind| Item {
        tag: p.tag,
        kind,
        ..Item::default()
    };
    match v {
        Value::Keyword => out.push(item(KEYWORD)),
        Value::Int(i) => out.push(Item {
            ints: vec![*i],
            ..item(INTEGER)
        }),
        Value::Index(i) => out.push(Item {
            ints: vec![index1(*i)],
            ..item(INTEGER)
        }),
        Value::SignedIndex(s) => out.push(Item {
            ints: vec![signed1(*s)],
            ..item(INTEGER)
        }),
        Value::Double(d) | Value::TsDouble(TsDouble::Value(d)) => out.push(Item {
            dbls: vec![*d],
            ..item(DOUBLE)
        }),
        Value::Str(s) => out.push(Item {
            strs: vec![s.clone()],
            ..item(STRING)
        }),
        Value::Strings(s) => out.push(Item {
            strs: s.clone(),
            ..item(STRINGS)
        }),
        Value::IntArray(a) => out.push(Item {
            ints: a.data.clone(),
            ..item(INTEGER_ARRAY)
        }),
        Value::IndexArray(a) => out.push(Item {
            ints: a.data.iter().map(|i| index1(*i)).collect(),
            ..item(INTEGER_ARRAY)
        }),
        Value::DoubleArray(a) => out.push(Item {
            dbls: a.data.clone(),
            ..item(DOUBLE_ARRAY)
        }),
        Value::Record(members) => {
            // the Fortran does not store the first keyword of a PRINT_FORMAT
            // record, e.g. HEAD in "HEAD PRINT_FORMAT ..."
            let skip = usize::from(members.get(1).is_some_and(|(q, _)| q.tag == "PRINT_FORMAT"));
            for (q, mv) in &members[skip..] {
                if matches!(mv, Value::IntArray(_) | Value::DoubleArray(_)) {
                    return Err(format!("array in record {}", p.tag));
                }
                flatten(q, mv, out)?;
            }
            // the Fortran stores the untagged FORMAT that ends a format
            // record, empty when it is not given
            if let ParamType::Record(names) = p.ptype
                && names
                    .last()
                    .is_some_and(|n| n.eq_ignore_ascii_case("FORMAT"))
                && members.len() + 1 == names.len()
            {
                out.push(Item {
                    tag: "FORMAT",
                    strs: vec![String::new()],
                    ..item(STRING)
                });
            }
        }
        Value::TsDouble(TsDouble::Series(_)) => {
            return Err(format!("time series name for {}", p.tag));
        }
        Value::CellId(_) | Value::Table(_) => {
            return Err(format!("{} is not a scalar or array", p.tag));
        }
    }
    Ok(())
}

/// Items for the non-list blocks the Fortran loader reads one tag at a time.
fn static_blocks(
    blocks: &[BlockData],
    marks: &[Vec<Mark>],
    def: &ComponentDef,
) -> Result<StaticFile, String> {
    let mut file = StaticFile::default();
    for (ib, b) in blocks.iter().enumerate() {
        let Some(bdef) = def.block(b.name) else {
            continue;
        };
        // list blocks and repeating blocks stay with the Fortran reader
        if bdef.aggregate || bdef.block_variable {
            continue;
        }
        if file.blocks.iter().any(|(n, _)| *n == b.name) {
            continue;
        }
        let mut items = Vec::new();
        for (iv, (p, v)) in b.values.iter().enumerate() {
            let n = items.len();
            flatten(p, v, &mut items)?;
            // values without a mark are stored after the block is skipped
            let mark = marks
                .get(ib)
                .and_then(|m| m.get(iv))
                .copied()
                .unwrap_or(Mark {
                    line: usize::MAX,
                    nopened: 0,
                });
            for (i, it) in items[n..].iter_mut().enumerate() {
                it.mark = Mark {
                    nopened: if i == 0 { mark.nopened } else { 0 },
                    ..mark
                };
            }
        }
        file.blocks.push((b.name, items));
    }
    Ok(file)
}

fn grid(distype: i32, shape: &[i32]) -> Option<ModelGrid> {
    let kind = match distype {
        1 => DisKind::Dis,
        2 => DisKind::Disv,
        3 => DisKind::Disu,
        // DISV1D and DISV2D, shaped [NODES]; DISV2D leaves DISENUM undefined
        102 | 202 => DisKind::Disv1d,
        0 if shape.len() == 1 => DisKind::Disv1d,
        201 => DisKind::Dis2d,
        _ => return None,
    };
    Some(ModelGrid {
        kind,
        shape: shape.iter().map(|v| (*v).max(0) as usize).collect(),
    })
}

/// Read the static blocks of a file.
fn open(
    component: &str,
    subcomponent: &str,
    fname: &str,
    grid: Option<&ModelGrid>,
) -> Result<StaticFile, String> {
    let def = definition(component, subcomponent)
        .ok_or_else(|| format!("no definition for {component} {subcomponent}"))?;
    let ctx = LoadContext {
        grid,
        grid_b: None,
        // stop at the first period block
        nper: Some(0),
    };
    let file = load_blocks(def, Path::new(fname), Path::new("."), ctx, false)
        .map_err(|e| e.to_string())?;
    static_blocks(&file.blocks, &file.marks, def)
}

unsafe fn str_arg<'a>(s: *const c_char) -> &'a str {
    unsafe { CStr::from_ptr(s) }.to_str().unwrap_or("")
}

/// Copy a string into a blank-padded Fortran buffer; return its length.
unsafe fn put_str(s: &str, buf: *mut c_char, lenbuf: i32) -> i32 {
    let n = lenbuf.max(0) as usize;
    let out = unsafe { std::slice::from_raw_parts_mut(buf as *mut u8, n) };
    out.fill(b' ');
    let b = s.as_bytes();
    let m = b.len().min(n);
    out[..m].copy_from_slice(&b[..m]);
    m as i32
}

fn with_item<T>(h: i32, iblock: i32, item: i32, f: impl FnOnce(&Item) -> T) -> Option<T> {
    let files = FILES.lock().ok()?;
    let file = files.get((h - 1) as usize)?.as_ref()?;
    let (_, items) = file.blocks.get((iblock - 1) as usize)?;
    items.get((item - 1) as usize).map(f)
}

/// Read a file; return 0 and a handle, or 1 and a message.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_open(
    component: *const c_char,
    subcomponent: *const c_char,
    fname: *const c_char,
    distype: *const i32,
    mshape: *const i32,
    nmshape: *const i32,
    handle: *mut i32,
    errmsg: *mut c_char,
    lenerr: *const i32,
) -> i32 {
    unsafe {
        let shape = std::slice::from_raw_parts(mshape, (*nmshape).max(0) as usize);
        let g = grid(*distype, shape);
        match open(
            str_arg(component),
            str_arg(subcomponent),
            str_arg(fname),
            g.as_ref(),
        ) {
            Ok(file) => {
                let mut files = FILES.lock().expect("loader store");
                let h = match files.iter().position(Option::is_none) {
                    Some(i) => {
                        files[i] = Some(file);
                        i
                    }
                    None => {
                        files.push(Some(file));
                        files.len() - 1
                    }
                };
                *handle = h as i32 + 1;
                0
            }
            Err(e) => {
                *handle = 0;
                put_str(&e, errmsg, *lenerr);
                1
            }
        }
    }
}

/// Release a file.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_close(handle: *const i32) {
    let h = unsafe { *handle };
    if let Ok(mut files) = FILES.lock()
        && let Some(f) = files.get_mut((h - 1).max(0) as usize)
    {
        *f = None;
    }
}

/// Position (1-based) of a block and its number of items; 0 if not read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_block(
    handle: *const i32,
    blockname: *const c_char,
    nitems: *mut i32,
) -> i32 {
    unsafe {
        *nitems = 0;
        let name = str_arg(blockname);
        let Ok(files) = FILES.lock() else {
            return 0;
        };
        let Some(Some(file)) = files.get((*handle - 1).max(0) as usize) else {
            return 0;
        };
        match file
            .blocks
            .iter()
            .position(|(n, _)| n.eq_ignore_ascii_case(name))
        {
            Some(i) => {
                *nitems = file.blocks[i].1.len() as i32;
                i as i32 + 1
            }
            None => 0,
        }
    }
}

/// Tag, kind, and number of values of an item.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_item(
    handle: *const i32,
    iblock: *const i32,
    item: *const i32,
    tag: *mut c_char,
    lentag: *const i32,
    kind: *mut i32,
    nvals: *mut i32,
) {
    unsafe {
        let r = with_item(*handle, *iblock, *item, |it| (it.tag, it.kind, it.len()));
        let (t, k, n) = r.unwrap_or(("", 0, 0));
        put_str(t, tag, *lentag);
        *kind = k;
        *nvals = n as i32;
    }
}

/// Return the number of block lines read before an item is stored, and the
/// array files it opened.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_item_mark(
    handle: *const i32,
    iblock: *const i32,
    item: *const i32,
    line: *mut i32,
    nopened: *mut i32,
) {
    unsafe {
        let m = with_item(*handle, *iblock, *item, |it| it.mark).unwrap_or_default();
        *line = m.line.min(i32::MAX as usize) as i32;
        *nopened = m.nopened as i32;
    }
}

/// Copy the integers of an item.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_item_ints(
    handle: *const i32,
    iblock: *const i32,
    item: *const i32,
    buf: *mut i32,
    nbuf: *const i32,
) {
    unsafe {
        let out = std::slice::from_raw_parts_mut(buf, (*nbuf).max(0) as usize);
        with_item(*handle, *iblock, *item, |it| {
            let m = it.ints.len().min(out.len());
            out[..m].copy_from_slice(&it.ints[..m]);
        });
    }
}

/// Copy the doubles of an item.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_item_dbls(
    handle: *const i32,
    iblock: *const i32,
    item: *const i32,
    buf: *mut f64,
    nbuf: *const i32,
) {
    unsafe {
        let out = std::slice::from_raw_parts_mut(buf, (*nbuf).max(0) as usize);
        with_item(*handle, *iblock, *item, |it| {
            let m = it.dbls.len().min(out.len());
            out[..m].copy_from_slice(&it.dbls[..m]);
        });
    }
}

/// Copy string `istr` (1-based) of an item; return its length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_item_str(
    handle: *const i32,
    iblock: *const i32,
    item: *const i32,
    istr: *const i32,
    buf: *mut c_char,
    lenbuf: *const i32,
) -> i32 {
    unsafe {
        let s = with_item(*handle, *iblock, *item, |it| {
            it.strs.get((*istr - 1).max(0) as usize).cloned()
        })
        .flatten()
        .unwrap_or_default();
        put_str(&s, buf, *lenbuf)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write(dir: &Path, name: &str, text: &str) -> String {
        let p = dir.join(name);
        std::fs::write(&p, text).unwrap();
        p.to_string_lossy().into_owned()
    }

    #[test]
    fn dis_blocks_are_flattened_in_file_order() {
        let dir = std::env::temp_dir().join("mf6_ffi_dis");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.dis",
            "BEGIN OPTIONS\n  LENGTH_UNITS meters\n  NOGRB\nEND OPTIONS\n\
             BEGIN DIMENSIONS\n  NLAY 1\n  NROW 2\n  NCOL 3\nEND DIMENSIONS\n\
             BEGIN GRIDDATA\n  DELR\n  CONSTANT 10.\n  DELC\n  INTERNAL\n  1. 2.\n\
               TOP\n  CONSTANT 5.\n  BOTM LAYERED\n  CONSTANT 0.\n\
               IDOMAIN\n  INTERNAL\n  1 1 1 1 0 1\nEND GRIDDATA\n",
        );
        let file = open("GWF", "DIS", &f, None).unwrap();
        let names: Vec<_> = file.blocks.iter().map(|(n, _)| *n).collect();
        assert_eq!(names, ["OPTIONS", "DIMENSIONS", "GRIDDATA"]);
        let opts = &file.blocks[0].1;
        assert_eq!(opts[0].tag, "LENGTH_UNITS");
        assert_eq!(opts[0].strs, ["METERS"]);
        assert_eq!(opts[1].kind, KEYWORD);
        let dims = &file.blocks[1].1;
        assert_eq!(dims[2].ints, [3]);
        let grid = &file.blocks[2].1;
        assert_eq!(grid[1].dbls, [1., 2.]);
        assert_eq!(grid[4].ints, [1, 1, 1, 1, 0, 1]);
    }

    #[test]
    fn file_records_keep_the_name_and_print_format_skips_its_keyword() {
        let dir = std::env::temp_dir().join("mf6_ffi_oc");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.oc",
            "BEGIN OPTIONS\n  BUDGET FILEOUT a.cbc\n  HEAD FILEOUT a.hds\n\
               HEAD PRINT_FORMAT COLUMNS 10 WIDTH 15 DIGITS 6 GENERAL\nEND OPTIONS\n\
             BEGIN PERIOD 1\n  SAVE HEAD ALL\nEND PERIOD\n",
        );
        let file = open("GWF", "OC", &f, None).unwrap();
        let tags: Vec<_> = file.blocks[0].1.iter().map(|it| it.tag).collect();
        assert_eq!(tags[..2], ["BUDGETFILE", "HEADFILE"]);
        assert_eq!(tags[2], "PRINT_FORMAT");
        assert!(!tags[2..].contains(&"HEAD"));
        assert_eq!(file.blocks.len(), 1);
    }

    #[test]
    fn print_format_without_a_format_stores_it_empty() {
        let dir = std::env::temp_dir().join("mf6_ffi_oc_nofmt");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.oc",
            "BEGIN OPTIONS\n  HEAD PRINT_FORMAT COLUMNS 2 WIDTH 16 DIGITS 9\nEND OPTIONS\n",
        );
        let file = open("GWF", "OC", &f, None).unwrap();
        let last = file.blocks[0].1.last().unwrap();
        assert_eq!((last.tag, last.kind), ("FORMAT", STRING));
        assert_eq!(last.strs, [""]);
    }

    #[test]
    fn values_are_marked_with_their_line_and_files() {
        let dir = std::env::temp_dir().join("mf6_ffi_marks");
        std::fs::create_dir_all(&dir).unwrap();
        write(&dir, "top.txt", "5. 5. 5.\n5. 5. 5.\n");
        let top = dir.join("top.txt").to_string_lossy().into_owned();
        let f = write(
            &dir,
            "a.dis",
            &format!(
                "BEGIN OPTIONS\n  LENGTH_UNITS meters\n# comment\n\n  NOGRB\nEND OPTIONS\n\
                 BEGIN DIMENSIONS\n  NLAY 1\n  NROW 2\n  NCOL 3\nEND DIMENSIONS\n\
                 BEGIN GRIDDATA\n  DELR\n  INTERNAL\n  1. 2. 3.\n  TOP\n  OPEN/CLOSE {top}\n\
                 END GRIDDATA\n"
            ),
        );
        let file = open("GWF", "DIS", &f, None).unwrap();
        let lines = |ib: usize| -> Vec<_> {
            file.blocks[ib]
                .1
                .iter()
                .map(|it| (it.mark.line, it.mark.nopened))
                .collect()
        };
        // comments and blank lines are not counted
        assert_eq!(lines(0), [(1, 0), (2, 0)]);
        // an array ends on its last data line; OPEN/CLOSE opens a file
        assert_eq!(lines(2)[..2], [(3, 0), (5, 1)]);
    }

    #[test]
    fn list_blocks_are_skipped() {
        let dir = std::env::temp_dir().join("mf6_ffi_exg");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.gwfgwf",
            "BEGIN OPTIONS\n  PRINT_FLOWS\nEND OPTIONS\n\
             BEGIN DIMENSIONS\n  NEXG 1\nEND DIMENSIONS\n\
             BEGIN EXCHANGEDATA\n  1 1 1  1 1 1  1 50. 50. 100.\nEND EXCHANGEDATA\n",
        );
        // no model grids: the cell ids are not read
        let file = open("EXG", "GWFGWF", &f, None).unwrap();
        let names: Vec<_> = file.blocks.iter().map(|(n, _)| *n).collect();
        assert_eq!(names, ["OPTIONS", "DIMENSIONS"]);
    }

    #[test]
    fn index_arrays_are_one_based() {
        assert_eq!(index1(Some(0)), 1);
        assert_eq!(index1(None), 0);
        assert_eq!(
            signed1(SignedIndex {
                index: 2,
                negative: true
            }),
            -3
        );
    }
}
