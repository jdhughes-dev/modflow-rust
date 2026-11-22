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

use super::{DisKind, LoadContext, Mark, ModelGrid, PeriodReader, load_blocks};
use crate::utilities::constants::DNODATA;
use crate::utilities::idm::definition;
use crate::utilities::idm::input_definition::{ComponentDef, ParamDef, ParamType};
use crate::utilities::idm::input_value::{
    BlockData, CellId, Column, SignedIndex, Table, TsDouble, Value,
};

const KEYWORD: i32 = 1;
const INTEGER: i32 = 2;
const DOUBLE: i32 = 3;
const STRING: i32 = 4;
const STRINGS: i32 = 5;
const INTEGER_ARRAY: i32 = 6;
const DOUBLE_ARRAY: i32 = 7;
/// array the Fortran reads from the model NetCDF file
const NETCDF_ARRAY: i32 = 8;
// list columns, one value (or ncelldim or width values) per row
const COL_INT: i32 = 11;
const COL_DOUBLE: i32 = 12;
const COL_STRING: i32 = 13;
const COL_CELLID: i32 = 14;
const COL_DOUBLE_N: i32 = 15;
/// count per row, then the values of all rows
const COL_INT_RAGGED: i32 = 16;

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
    /// rows of a list column
    nrow: usize,
}

impl Item {
    fn len(&self) -> usize {
        match self.kind {
            KEYWORD | NETCDF_ARRAY => 0,
            INTEGER | INTEGER_ARRAY | COL_INT | COL_CELLID | COL_INT_RAGGED => self.ints.len(),
            DOUBLE | DOUBLE_ARRAY | COL_DOUBLE | COL_DOUBLE_N => self.dbls.len(),
            _ => self.strs.len(),
        }
    }
}

/// Non-list blocks of one file, in file order, then the period block read
/// last.
#[derive(Default)]
struct StaticFile {
    blocks: Vec<(&'static str, Vec<Item>)>,
    /// reader of the period blocks; None once one cannot be read
    period: Option<Periods>,
    /// keystring lists are given as a column per member, not as text
    keystring: bool,
    /// position in `blocks` and 1-based number of each repeating block
    numbers: Vec<(usize, i32)>,
}

/// Period blocks still to be read, and the grids to read them with.
struct Periods {
    reader: PeriodReader,
    grid: Option<ModelGrid>,
    grid_b: Option<ModelGrid>,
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
        Value::Netcdf => out.push(item(NETCDF_ARRAY)),
        // an aux array of a period block: the aux name, then its array or
        // time-array-series name
        Value::Record(members) if p.tag == "AUX" => {
            let [(_, Value::Str(name)), (_, v)] = &members[..] else {
                return Err("invalid aux array".to_string());
            };
            let mut it = Item {
                strs: vec![name.clone()],
                ..item(STRING)
            };
            match v {
                Value::DoubleArray(a) => {
                    it.kind = DOUBLE_ARRAY;
                    it.dbls = a.data.clone();
                }
                Value::Str(s) => it.strs.push(s.clone()),
                Value::Netcdf => it.kind = NETCDF_ARRAY,
                _ => return Err(format!("invalid aux array {name}")),
            }
            out.push(it);
        }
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

/// Values of a time-series column, and the series names, blank where a
/// value is given.
fn ts_values(v: &[TsDouble]) -> (Vec<f64>, Vec<String>) {
    v.iter()
        .map(|t| match t {
            TsDouble::Value(d) => (*d, String::new()),
            TsDouble::Series(s) => (DNODATA, s.clone()),
        })
        .unzip()
}

/// Text of a keystring setting as the Fortran setting loaders store it,
/// e.g. "FREQUENCY 5" or "STEPS 1 2 3".
fn setting_text(tag: &str, values: &[(&'static ParamDef, Value)]) -> Result<String, String> {
    let mut words = vec![tag.to_string()];
    for (_, v) in values {
        match v {
            Value::Int(i) => words.push(i.to_string()),
            Value::Index(i) => words.push(index1(*i).to_string()),
            Value::Double(d) | Value::TsDouble(TsDouble::Value(d)) => words.push(format!("{d:e}")),
            Value::Str(s) => words.push(s.clone()),
            Value::IntArray(a) => words.extend(a.data.iter().map(|i| i.to_string())),
            Value::IndexArray(a) => words.extend(a.data.iter().map(|i| index1(*i).to_string())),
            Value::DoubleArray(a) => words.extend(a.data.iter().map(|d| format!("{d:e}"))),
            _ => return Err(format!("setting {tag} is not stored as text")),
        }
    }
    Ok(words.join(" "))
}

/// Items of a keystring list: the leading columns, the keyword that starts
/// each row's setting under the tag SETTING, then a column per keystring
/// member given, holding its value in the rows that set it.
fn keystring_items(t: &Table, ctx: &LoadContext) -> Result<Vec<Item>, String> {
    let mut lead = Table {
        nrow: t.nrow,
        columns: Vec::new(),
    };
    let mut settings = None;
    for (p, c) in &t.columns {
        match c {
            Column::Setting(v) => settings = Some(v),
            _ => lead.columns.push((*p, c.clone())),
        }
    }
    let settings = settings.ok_or("no keystring column")?;
    let mut items = Vec::new();
    table_items(&lead, ctx, false, &mut items)?;
    let mut heads = Vec::with_capacity(t.nrow);
    let mut members: Vec<Item> = Vec::new();
    for (irow, st) in settings.iter().enumerate() {
        // a record setting starts with its keyword, e.g. FLOWING_WELL
        let (head, values) = match st.values.split_first() {
            Some(((hp, Value::Keyword), rest)) => (hp.tag, rest),
            _ => (st.tag, &st.values[..]),
        };
        heads.push(head.to_string());
        for (mp, v) in values {
            let icol = match members.iter().position(|m| m.tag == mp.tag) {
                Some(i) => i,
                None => {
                    members.push(member_column(mp, v, t.nrow)?);
                    members.len() - 1
                }
            };
            let m = &mut members[icol];
            match (m.kind, v) {
                (COL_INT, Value::Int(i)) => m.ints[irow] = *i,
                (COL_INT, Value::Index(i)) => m.ints[irow] = index1(*i),
                (COL_DOUBLE, Value::Double(d) | Value::TsDouble(TsDouble::Value(d))) => {
                    m.dbls[irow] = *d
                }
                (COL_DOUBLE, Value::TsDouble(TsDouble::Series(n))) => m.strs[irow] = n.clone(),
                (COL_STRING, Value::Str(x)) => m.strs[irow] = x.clone(),
                // a keyword inside a record, e.g. FILEIN, is stored as given
                (COL_STRING, Value::Keyword) => m.strs[irow] = mp.tag.to_string(),
                _ => return Err(format!("keystring member {} is not a list column", mp.tag)),
            }
        }
    }
    items.push(Item {
        tag: "SETTING",
        kind: COL_STRING,
        nrow: t.nrow,
        strs: heads,
        ..Item::default()
    });
    items.extend(members);
    Ok(items)
}

/// Empty column of a keystring member, holding the values the Fortran
/// stores in rows that do not set it.
fn member_column(p: &'static ParamDef, v: &Value, nrow: usize) -> Result<Item, String> {
    let item = |kind| Item {
        tag: p.tag,
        kind,
        nrow,
        ..Item::default()
    };
    Ok(match v {
        Value::Int(_) | Value::Index(_) => Item {
            ints: vec![0; nrow],
            ..item(COL_INT)
        },
        Value::Double(_) | Value::TsDouble(_) => Item {
            dbls: vec![DNODATA; nrow],
            strs: vec![String::new(); nrow],
            ..item(COL_DOUBLE)
        },
        Value::Str(_) | Value::Keyword => Item {
            strs: vec![String::new(); nrow],
            ..item(COL_STRING)
        },
        _ => return Err(format!("keystring member {} is not a list column", p.tag)),
    })
}

/// Columns OCACTION, RTYPE, and SETTING of records such as "SAVE HEAD ALL",
/// in file order; None for a block of other values.
fn setting_records(values: &[(&'static ParamDef, Value)]) -> Option<Result<Vec<Item>, String>> {
    let rows: Vec<&[(&'static ParamDef, Value)]> = values
        .iter()
        .map(|(_, v)| match v {
            Value::Record(m) if m.len() == 3 && matches!(m[2].0.ptype, ParamType::Keystring(_)) => {
                Some(&m[..])
            }
            _ => None,
        })
        .collect::<Option<_>>()?;
    if rows.is_empty() {
        return None;
    }
    let column = |tag: &'static str, strs: Vec<String>| Item {
        tag,
        kind: COL_STRING,
        nrow: strs.len(),
        strs,
        ..Item::default()
    };
    let mut actions = Vec::new();
    let mut rtypes = Vec::new();
    let mut settings = Vec::new();
    for m in rows {
        let (Value::Keyword, Value::Str(rtype), Value::Record(r)) = (&m[0].1, &m[1].1, &m[2].1)
        else {
            return Some(Err(format!("invalid {} record", m[0].0.tag)));
        };
        let [(sp, Value::Record(sv))] = &r[..] else {
            return Some(Err(format!("invalid {} setting", m[0].0.tag)));
        };
        actions.push(m[0].0.tag.to_string());
        rtypes.push(rtype.clone());
        match setting_text(sp.tag, sv) {
            Ok(t) => settings.push(t),
            Err(e) => return Some(Err(e)),
        }
    }
    Some(Ok(vec![
        column("OCACTION", actions),
        column("RTYPE", rtypes),
        column("SETTING", settings),
    ]))
}

/// Add a column of each list column, values 1-based as the Fortran stores
/// them; a keystring column is stored as the text of each setting, under the
/// tag SETTING, when `settings` is set.
fn table_items(
    t: &Table,
    ctx: &LoadContext,
    settings: bool,
    out: &mut Vec<Item>,
) -> Result<(), String> {
    for (p, c) in &t.columns {
        let item = |kind| Item {
            tag: p.tag,
            kind,
            nrow: t.nrow,
            ..Item::default()
        };
        let it = match c {
            // a keyword column holds the keyword where it is given
            Column::Int(v) if p.ptype == ParamType::Keyword => Item {
                strs: v
                    .iter()
                    .map(|&k| {
                        if k != 0 {
                            p.tag.to_string()
                        } else {
                            String::new()
                        }
                    })
                    .collect(),
                ..item(COL_STRING)
            },
            Column::Int(v) => Item {
                ints: v.clone(),
                ..item(COL_INT)
            },
            Column::Index(v) => Item {
                ints: v.iter().map(|i| index1(*i)).collect(),
                ..item(COL_INT)
            },
            Column::SignedIndex(v) => Item {
                ints: v.iter().map(|s| signed1(*s)).collect(),
                ..item(COL_INT)
            },
            Column::Double(v) => Item {
                dbls: v.clone(),
                ..item(COL_DOUBLE)
            },
            Column::TsDouble(v) => {
                let (dbls, strs) = ts_values(v);
                Item {
                    dbls,
                    strs,
                    ..item(COL_DOUBLE)
                }
            }
            Column::Str(v) => Item {
                strs: v.clone(),
                ..item(COL_STRING)
            },
            Column::CellId(v) => {
                // a cell id of none is stored as zeros; with no cell ids at
                // all, the column is left as allocated (zeros)
                let grid = ctx.grid_for(p.tag);
                let width = match (grid, v.iter().flatten().next()) {
                    (Some(g), Some(_)) => g.ncelldim(),
                    _ => 0,
                };
                // DIS2D cell ids are held as DIS cell ids in layer 1
                let dis2d = grid.is_some_and(|g| g.kind == DisKind::Dis2d);
                let mut ints = Vec::new();
                for id in v.iter().filter(|_| width > 0) {
                    match id {
                        Some(CellId::Dis { row, col, .. }) if dis2d => {
                            ints.extend([*row as i32 + 1, *col as i32 + 1])
                        }
                        Some(CellId::Dis { layer, row, col }) => {
                            ints.extend([*layer as i32 + 1, *row as i32 + 1, *col as i32 + 1])
                        }
                        Some(CellId::Disv { layer, cell }) => {
                            ints.extend([*layer as i32 + 1, *cell as i32 + 1])
                        }
                        Some(CellId::Disu { node }) => ints.push(*node as i32 + 1),
                        None => ints.extend(std::iter::repeat_n(0, width)),
                    }
                }
                Item {
                    ints,
                    ..item(COL_CELLID)
                }
            }
            Column::DoubleN { data, .. } => Item {
                dbls: data.clone(),
                ..item(COL_DOUBLE_N)
            },
            Column::TsDoubleN { data, .. } => {
                let (dbls, strs) = ts_values(data);
                Item {
                    dbls,
                    strs,
                    ..item(COL_DOUBLE_N)
                }
            }
            Column::IntRagged(_) | Column::IndexRagged(_) | Column::SignedIndexRagged(_) => {
                let rows: Vec<Vec<i32>> = match c {
                    Column::IntRagged(v) => v.clone(),
                    Column::IndexRagged(v) => v
                        .iter()
                        .map(|r| r.iter().map(|i| index1(*i)).collect())
                        .collect(),
                    Column::SignedIndexRagged(v) => v
                        .iter()
                        .map(|r| r.iter().map(|s| signed1(*s)).collect())
                        .collect(),
                    _ => unreachable!(),
                };
                let mut ints: Vec<i32> = rows.iter().map(|r| r.len() as i32).collect();
                ints.extend(rows.into_iter().flatten());
                Item {
                    ints,
                    ..item(COL_INT_RAGGED)
                }
            }
            Column::Setting(v) if settings => Item {
                tag: "SETTING",
                strs: v
                    .iter()
                    .map(|st| setting_text(st.tag, &st.values))
                    .collect::<Result<_, _>>()?,
                ..item(COL_STRING)
            },
            Column::Setting(_) => return Err(format!("keystring column {}", p.tag)),
        };
        out.push(it);
    }
    Ok(())
}

/// Items for the non-list blocks the Fortran loader reads one tag at a time.
fn static_blocks(
    blocks: &[BlockData],
    marks: &[Vec<Mark>],
    def: &ComponentDef,
    ctx: &LoadContext,
) -> Result<StaticFile, String> {
    let mut file = StaticFile::default();
    for (ib, b) in blocks.iter().enumerate() {
        let Some(bdef) = def.block(b.name) else {
            continue;
        };
        // repeating lists, e.g. SOLUTIONGROUP, are found by number
        if bdef.block_variable {
            if let (true, Some(n)) = (bdef.aggregate, b.index)
                && let Ok(items) = group_items(b, marks.get(ib).map_or(&[], |m| m), ctx)
            {
                file.numbers.push((file.blocks.len(), n as i32 + 1));
                file.blocks.push((b.name, items));
            }
            continue;
        }
        if file.blocks.iter().any(|(n, _)| *n == b.name) {
            continue;
        }
        if bdef.aggregate {
            let mut items = Vec::new();
            // a list the Fortran cannot be given is left to the Fortran reader
            let table = b.values.iter().find_map(|(_, v)| match v {
                Value::Table(t) => Some(t),
                _ => None,
            });
            if let Some(t) = table
                && table_items(t, ctx, false, &mut items).is_ok()
            {
                file.blocks.push((b.name, items));
            }
            continue;
        }
        let items = param_items(&b.values, marks.get(ib).map_or(&[], |m| m))?;
        file.blocks.push((b.name, items));
    }
    Ok(file)
}

/// Columns of a repeating list whose scalars, e.g. MXITER in SOLUTIONGROUP,
/// are rows of tag and value, in file order, as the Fortran reads them.
fn group_items(b: &BlockData, marks: &[Mark], ctx: &LoadContext) -> Result<Vec<Item>, String> {
    let Some((_, Value::Table(t))) = b.values.first() else {
        return Err(format!("{} is not a list", b.name));
    };
    let mut items = Vec::new();
    table_items(t, ctx, false, &mut items)?;
    let extras = &b.values[1..];
    if extras.is_empty() {
        return Ok(items);
    }
    if items.len() < 2 || items.iter().any(|it| it.kind != COL_STRING) {
        return Err(format!("scalars in list {}", b.name));
    }
    for (iv, (p, v)) in extras.iter().enumerate() {
        let Value::Int(n) = v else {
            return Err(format!("{} in list {}", p.tag, b.name));
        };
        // line of the scalar in the block body
        let row = marks.get(iv + 1).ok_or("scalar not marked")?.line;
        for (ic, it) in items.iter_mut().enumerate() {
            let text = match ic {
                0 => p.tag.to_string(),
                1 => n.to_string(),
                _ => String::new(),
            };
            it.strs.insert(row.min(it.strs.len()), text);
            it.nrow += 1;
        }
    }
    Ok(items)
}

/// Items of a block read a tag at a time, each marked where its value was
/// read.
fn param_items(values: &[(&'static ParamDef, Value)], marks: &[Mark]) -> Result<Vec<Item>, String> {
    let mut items = Vec::new();
    for (iv, (p, v)) in values.iter().enumerate() {
        let n = items.len();
        flatten(p, v, &mut items)?;
        // values without a mark are stored after the block is skipped
        let mark = marks.get(iv).copied().unwrap_or(Mark {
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
    Ok(items)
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
    grid_b: Option<&ModelGrid>,
) -> Result<StaticFile, String> {
    let def = definition(component, subcomponent)
        .ok_or_else(|| format!("no definition for {component} {subcomponent}"))?;
    let ctx = LoadContext {
        grid,
        grid_b,
        // stop at the first period block
        nper: Some(0),
    };
    let path = Path::new(fname);
    // a list the reader rejects leaves the other blocks to it
    let file = load_blocks(def, path, Path::new("."), ctx, true)
        .or_else(|_| load_blocks(def, path, Path::new("."), ctx, false))
        .map_err(|e| e.to_string())?;
    let mut out = static_blocks(&file.blocks, &file.marks, def, &ctx)?;
    out.period = Some(Periods {
        reader: PeriodReader::new(def, file.blocks, file.rd),
        grid: grid.cloned(),
        grid_b: grid_b.cloned(),
    });
    Ok(out)
}

/// Read the next period block, which must be period `kper`, and add its
/// list columns or arrays as the last block. After an error no more are read.
fn next_period(file: &mut StaticFile, kper: i32) -> Result<(), String> {
    let r = read_period(file, kper);
    if r.is_err() {
        file.period = None;
    }
    r
}

fn read_period(file: &mut StaticFile, kper: i32) -> Result<(), String> {
    let p = file.period.as_mut().ok_or("period blocks are not read")?;
    let ctx = LoadContext {
        grid: p.grid.as_ref(),
        grid_b: p.grid_b.as_ref(),
        nper: None,
    };
    let block = p
        .reader
        .next(ctx)
        .map_err(|e| e.to_string())?
        .ok_or_else(|| format!("no PERIOD {kper} block"))?;
    if index1(block.index) != kper {
        return Err(format!(
            "PERIOD {} found where PERIOD {kper} was expected",
            index1(block.index)
        ));
    }
    let table = block.values.iter().find_map(|(_, v)| match v {
        Value::Table(t) => Some(t),
        _ => None,
    });
    let items = match table {
        Some(t) if file.keystring => keystring_items(t, &ctx)?,
        Some(t) => {
            let mut items = Vec::new();
            table_items(t, &ctx, true, &mut items)?;
            items
        }
        None => match setting_records(&block.values) {
            Some(items) => items?,
            // arrays, each stored after the line it ends on
            None => param_items(&block.values, p.reader.marks())?,
        },
    };
    file.blocks.retain(|(n, _)| *n != "PERIOD");
    file.blocks.push(("PERIOD", items));
    Ok(())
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
    distype_b: *const i32,
    mshape_b: *const i32,
    nmshape_b: *const i32,
    handle: *mut i32,
    errmsg: *mut c_char,
    lenerr: *const i32,
) -> i32 {
    unsafe {
        let shape = std::slice::from_raw_parts(mshape, (*nmshape).max(0) as usize);
        let g = grid(*distype, shape);
        let shape_b = std::slice::from_raw_parts(mshape_b, (*nmshape_b).max(0) as usize);
        let g_b = grid(*distype_b, shape_b);
        match open(
            str_arg(component),
            str_arg(subcomponent),
            str_arg(fname),
            g.as_ref(),
            g_b.as_ref(),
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

/// Read the next period block of a file, which must be period `kper`;
/// return 0 with its position and number of columns, or 1 and a message.
/// After a block that cannot be read, no more are read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_period(
    handle: *const i32,
    kper: *const i32,
    iblock: *mut i32,
    nitems: *mut i32,
    errmsg: *mut c_char,
    lenerr: *const i32,
) -> i32 {
    unsafe {
        *iblock = 0;
        *nitems = 0;
        let mut files = FILES.lock().expect("loader store");
        let Some(Some(file)) = files.get_mut((*handle - 1).max(0) as usize) else {
            put_str("no file", errmsg, *lenerr);
            return 1;
        };
        match next_period(file, *kper) {
            Ok(()) => {
                *iblock = file.blocks.len() as i32;
                *nitems = file.blocks.last().map_or(0, |(_, it)| it.len() as i32);
                0
            }
            Err(e) => {
                put_str(&e, errmsg, *lenerr);
                1
            }
        }
    }
}

/// Give the keystring lists of the period blocks of a file as a column per
/// member.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_keystring(handle: *const i32) {
    let h = unsafe { *handle };
    if let Ok(mut files) = FILES.lock()
        && let Some(Some(f)) = files.get_mut((h - 1).max(0) as usize)
    {
        f.keystring = true;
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
        // a repeating block is named with its number, e.g. "SOLUTIONGROUP 1"
        let found = match name.split_once(' ') {
            Some((name, num)) => file
                .numbers
                .iter()
                .find(|(i, n)| {
                    file.blocks[*i].0.eq_ignore_ascii_case(name) && num.trim().parse() == Ok(*n)
                })
                .map(|(i, _)| *i),
            None => file
                .blocks
                .iter()
                .position(|(n, _)| n.eq_ignore_ascii_case(name)),
        };
        match found {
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

/// Rows of a list column and the number of its strings.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn idm_rs_item_info(
    handle: *const i32,
    iblock: *const i32,
    item: *const i32,
    nrow: *mut i32,
    nstrs: *mut i32,
) {
    unsafe {
        let (r, n) =
            with_item(*handle, *iblock, *item, |it| (it.nrow, it.strs.len())).unwrap_or((0, 0));
        *nrow = r as i32;
        *nstrs = n as i32;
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
        let file = open("GWF", "DIS", &f, None, None).unwrap();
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

    /// Kind codes at the top of this file, from lines like
    /// `const KEYWORD: i32 = 1;`.
    fn rust_kind_codes() -> Vec<(String, i32)> {
        let mut codes = Vec::new();
        for line in include_str!("ffi.rs").lines() {
            let Some(rest) = line.strip_prefix("const ") else {
                continue;
            };
            let Some((name, value)) = rest.split_once(": i32 = ") else {
                continue;
            };
            let value = value.trim_end_matches(';');
            codes.push((name.to_string(), value.parse().unwrap()));
        }
        codes.sort();
        codes
    }

    /// Kind codes in LoadMf6File.f90, from lines like
    /// `integer(I4B), parameter :: RS_KEYWORD = 1`, without the RS_ prefix.
    fn fortran_kind_codes() -> Vec<(String, i32)> {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../src/Utilities/Idm/mf6blockfile/LoadMf6File.f90");
        let text = std::fs::read_to_string(path).unwrap();
        let mut codes = Vec::new();
        for line in text.lines() {
            let Some((_, rest)) = line.split_once("parameter :: RS_") else {
                continue;
            };
            let Some((name, value)) = rest.split_once('=') else {
                continue;
            };
            // drop a trailing comment
            let value = value.split('!').next().unwrap().trim();
            codes.push((name.trim().to_string(), value.parse().unwrap()));
        }
        codes.sort();
        codes
    }

    #[test]
    fn item_kinds_match_the_fortran() {
        let rust = rust_kind_codes();
        assert!(!rust.is_empty());
        assert_eq!(rust, fortran_kind_codes());
    }

    #[test]
    fn netcdf_arrays_are_left_to_the_fortran() {
        let dir = std::env::temp_dir().join("mf6_ffi_netcdf");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.dis",
            "BEGIN DIMENSIONS\n  NLAY 1\n  NROW 2\n  NCOL 3\nEND DIMENSIONS\n\
             BEGIN GRIDDATA\n  DELR NETCDF\n  DELC\n  CONSTANT 1.\n  TOP NETCDF\n\
               BOTM\n  CONSTANT 0.\nEND GRIDDATA\n",
        );
        let file = open("GWF", "DIS", &f, None, None).unwrap();
        let grid = &file.blocks[1].1;
        let kinds: Vec<_> = grid.iter().map(|it| (it.tag, it.kind, it.len())).collect();
        assert_eq!(
            kinds,
            [
                ("DELR", NETCDF_ARRAY, 0),
                ("DELC", DOUBLE_ARRAY, 2),
                ("TOP", NETCDF_ARRAY, 0),
                ("BOTM", DOUBLE_ARRAY, 6)
            ]
        );
        assert_eq!(grid[2].mark.line, 4);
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
        let file = open("GWF", "OC", &f, None, None).unwrap();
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
        let file = open("GWF", "OC", &f, None, None).unwrap();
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
        let file = open("GWF", "DIS", &f, None, None).unwrap();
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
    fn list_columns_are_one_based_with_counts_before_ragged_values() {
        let dir = std::env::temp_dir().join("mf6_ffi_disv");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.disv",
            "BEGIN DIMENSIONS\n  NLAY 1\n  NCPL 1\n  NVERT 4\nEND DIMENSIONS\n\
             BEGIN GRIDDATA\n  TOP\n  CONSTANT 1.\n  BOTM\n  CONSTANT 0.\nEND GRIDDATA\n\
             BEGIN VERTICES\n  1 0. 0.\n  2 0. 1.\n  3 1. 1.\n  4 1. 0.\nEND VERTICES\n\
             BEGIN CELL2D\n  1 0.5 0.5 4 1 2 3 4\nEND CELL2D\n",
        );
        let file = open("GWF", "DISV", &f, None, None).unwrap();
        let names: Vec<_> = file.blocks.iter().map(|(n, _)| *n).collect();
        assert_eq!(names, ["DIMENSIONS", "GRIDDATA", "VERTICES", "CELL2D"]);
        let verts = &file.blocks[2].1;
        assert_eq!((verts[0].kind, verts[0].nrow), (COL_INT, 4));
        assert_eq!(verts[0].ints, [1, 2, 3, 4]);
        let cell2d = &file.blocks[3].1;
        let icvert = cell2d.iter().find(|it| it.tag == "ICVERT").unwrap();
        assert_eq!(icvert.kind, COL_INT_RAGGED);
        assert_eq!(icvert.ints, [4, 1, 2, 3, 4]);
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
        let file = open("EXG", "GWFGWF", &f, None, None).unwrap();
        let names: Vec<_> = file.blocks.iter().map(|(n, _)| *n).collect();
        assert_eq!(names, ["OPTIONS", "DIMENSIONS"]);
    }

    #[test]
    fn solution_groups_are_found_by_number_with_scalars_as_rows() {
        let dir = std::env::temp_dir().join("mf6_ffi_simnam");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "mfsim.nam",
            "BEGIN TIMING\n  TDIS6 a.tdis\nEND TIMING\n\
             BEGIN MODELS\n  gwf6 a.nam a\n  gwf6 b.nam b\nEND MODELS\n\
             BEGIN EXCHANGES\nEND EXCHANGES\n\
             BEGIN SOLUTIONGROUP 1\n  ims6 a.ims a\n  mxiter 5\n  ims6 b.ims b\n\
             END SOLUTIONGROUP\n\
             BEGIN SOLUTIONGROUP 2\n  ims6 c.ims a b\nEND SOLUTIONGROUP\n",
        );
        let file = open("SIM", "NAM", &f, None, None).unwrap();
        let strs = |ib: usize, tag: &str| -> Vec<String> {
            let it = file.blocks[ib].1.iter().find(|it| it.tag == tag).unwrap();
            assert_eq!(it.nrow, it.strs.len());
            it.strs.clone()
        };
        let [(i1, 1), (i2, 2)] = file.numbers[..] else {
            panic!("{:?}", file.numbers)
        };
        assert_eq!(strs(i1, "SLNTYPE"), ["IMS6", "MXITER", "IMS6"]);
        assert_eq!(strs(i1, "SLNFNAME"), ["a.ims", "5", "b.ims"]);
        assert_eq!(strs(i1, "SLNMNAMES"), ["a", "", "b"]);
        assert_eq!(strs(i2, "SLNMNAMES"), ["a b"]);
    }

    #[test]
    fn dis2d_cell_ids_have_two_values() {
        let dir = std::env::temp_dir().join("mf6_ffi_olfgwf");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.olfgwf",
            "BEGIN DIMENSIONS\n  NEXG 1\nEND DIMENSIONS\n\
             BEGIN EXCHANGEDATA\n  1 3  1 1 3  1. 1.\nEND EXCHANGEDATA\n",
        );
        let olf = grid(201, &[1, 3]).unwrap();
        let gwf = grid(1, &[1, 1, 3]).unwrap();
        let file = open("EXG", "OLFGWF", &f, Some(&olf), Some(&gwf)).unwrap();
        let data = &file.blocks[1].1;
        let cellid = |tag| &data.iter().find(|it| it.tag == tag).unwrap().ints;
        assert_eq!(cellid("CELLIDM1"), &[1, 3]);
        assert_eq!(cellid("CELLIDM2"), &[1, 1, 3]);
    }

    #[test]
    fn period_blocks_are_read_one_at_a_time() {
        let dir = std::env::temp_dir().join("mf6_ffi_chd");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.chd",
            "BEGIN DIMENSIONS\n  MAXBOUND 2\nEND DIMENSIONS\n\
             BEGIN PERIOD 1\n  1 1 1 10.\n  1 1 3 5.\nEND PERIOD\n\
             BEGIN PERIOD 3\n  1 1 2 7.\nEND PERIOD\n",
        );
        let g = grid(1, &[1, 1, 3]).unwrap();
        let mut file = open("GWF", "CHD", &f, Some(&g), None).unwrap();
        assert_eq!(file.blocks.len(), 1);
        let column = |file: &StaticFile, tag| {
            let (name, items) = file.blocks.last().unwrap();
            assert_eq!(*name, "PERIOD");
            let it = items.iter().find(|it| it.tag == tag).unwrap();
            (it.ints.clone(), it.dbls.clone())
        };
        next_period(&mut file, 1).unwrap();
        assert_eq!(column(&file, "CELLID").0, [1, 1, 1, 1, 1, 3]);
        assert_eq!(column(&file, "HEAD").1, [10., 5.]);
        next_period(&mut file, 3).unwrap();
        assert_eq!(file.blocks.len(), 2);
        assert_eq!(column(&file, "CELLID").0, [1, 1, 2]);
        assert!(next_period(&mut file, 4).is_err());
        // no more periods are read after an error
        assert!(file.period.is_none());
    }

    #[test]
    fn period_arrays_are_marked_by_line() {
        let dir = std::env::temp_dir().join("mf6_ffi_rcha");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.rcha",
            "BEGIN OPTIONS\n  READASARRAYS\n  AUXILIARY CONC\nEND OPTIONS\n\
             BEGIN PERIOD 1\n  IRCH\n    CONSTANT 2\n  RECHARGE\n    INTERNAL\n    1. 2. 3.\n\
               CONC TIMEARRAYSERIES C1\nEND PERIOD\n",
        );
        let g = grid(1, &[2, 1, 3]).unwrap();
        let mut file = open("GWF", "RCHA", &f, Some(&g), None).unwrap();
        next_period(&mut file, 1).unwrap();
        let (_, items) = file.blocks.last().unwrap();
        let summary: Vec<_> = items
            .iter()
            .map(|it| (it.tag, it.kind, it.mark.line))
            .collect();
        assert_eq!(
            summary,
            [
                ("IRCH", INTEGER_ARRAY, 2),
                ("RECHARGE", DOUBLE_ARRAY, 5),
                ("AUX", STRING, 6)
            ]
        );
        assert_eq!(items[0].ints, [2, 2, 2]);
        assert_eq!(items[1].dbls, [1., 2., 3.]);
        assert_eq!(items[2].strs, ["CONC", "C1"]);
    }

    #[test]
    fn oc_records_are_settings_in_file_order() {
        let dir = std::env::temp_dir().join("mf6_ffi_ocperiod");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.oc",
            "BEGIN PERIOD 1\n  SAVE HEAD STEPS 1 3\n  print budget frequency 2\n\
               SAVE BUDGET LAST\nEND PERIOD\n",
        );
        let mut file = open("GWF", "OC", &f, None, None).unwrap();
        next_period(&mut file, 1).unwrap();
        let (_, items) = file.blocks.last().unwrap();
        let cols: Vec<_> = items.iter().map(|it| (it.tag, it.kind, it.nrow)).collect();
        assert_eq!(
            cols,
            [
                ("OCACTION", COL_STRING, 3),
                ("RTYPE", COL_STRING, 3),
                ("SETTING", COL_STRING, 3)
            ]
        );
        assert_eq!(items[0].strs, ["SAVE", "PRINT", "SAVE"]);
        assert_eq!(items[1].strs, ["HEAD", "BUDGET", "BUDGET"]);
        assert_eq!(items[2].strs, ["STEPS 1 3", "FREQUENCY 2", "LAST"]);
    }

    #[test]
    fn setting_columns_are_text_in_period_lists() {
        let dir = std::env::temp_dir().join("mf6_ffi_prp");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.prp",
            "BEGIN OPTIONS\nEND OPTIONS\n\
             BEGIN DIMENSIONS\n  NRELEASEPTS 0\nEND DIMENSIONS\n\
             BEGIN PACKAGEDATA\nEND PACKAGEDATA\n\
             BEGIN PERIOD 1\n  FRACTION 0.1 0.5\n  FIRST\nEND PERIOD\n",
        );
        let g = grid(1, &[1, 1, 2]).unwrap();
        let mut file = open("PRT", "PRP", &f, Some(&g), None).unwrap();
        next_period(&mut file, 1).unwrap();
        let (_, items) = file.blocks.last().unwrap();
        assert_eq!(items.len(), 1);
        assert_eq!((items[0].tag, items[0].kind), ("SETTING", COL_STRING));
        assert_eq!(items[0].strs, ["FRACTION 1e-1 5e-1", "FIRST"]);
    }

    #[test]
    fn keystring_lists_are_member_columns() {
        let dir = std::env::temp_dir().join("mf6_ffi_maw");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.maw",
            "BEGIN OPTIONS\nEND OPTIONS\nBEGIN DIMENSIONS\n  NMAWWELLS 2\nEND DIMENSIONS\n\
             BEGIN PACKAGEDATA\n  1 0.1 -30. -1. THIEM 1\n  2 0.1 -30. -1. THIEM 1\n\
             END PACKAGEDATA\nBEGIN CONNECTIONDATA\n  1 1 1 1 1 0. -10. 1. 0.1\n\
               2 1 1 1 2 0. -10. 1. 0.1\nEND CONNECTIONDATA\n\
             BEGIN PERIOD 1\n  1 rate -100.\n  2 connection_status 1 inactive\n\
               2 rate 5.\n  1 flowing_well -5. 2. 0.5\nEND PERIOD\n",
        );
        let g = grid(1, &[1, 1, 2]).unwrap();
        let mut file = open("GWF", "MAW", &f, Some(&g), None).unwrap();
        file.keystring = true;
        next_period(&mut file, 1).unwrap();
        let (_, items) = file.blocks.last().unwrap();
        let tags: Vec<_> = items.iter().map(|it| (it.tag, it.kind)).collect();
        assert_eq!(
            tags,
            [
                ("IFNO", COL_INT),
                ("SETTING", COL_STRING),
                ("RATE", COL_DOUBLE),
                ("ICON", COL_INT),
                ("CONNSTATUS", COL_STRING),
                ("FWELEV", COL_DOUBLE),
                ("FWCOND", COL_DOUBLE),
                ("FWRLEN", COL_DOUBLE)
            ]
        );
        assert_eq!(items[0].ints, [1, 2, 2, 1]);
        assert_eq!(
            items[1].strs,
            ["RATE", "CONNECTION_STATUS", "RATE", "FLOWING_WELL"]
        );
        assert_eq!(items[2].dbls, [-100., DNODATA, 5., DNODATA]);
        assert_eq!(items[3].ints, [0, 1, 0, 0]);
        assert_eq!(items[4].strs, ["", "INACTIVE", "", ""]);
        assert_eq!(items[5].dbls, [DNODATA, DNODATA, DNODATA, -5.]);
        assert_eq!(items[7].dbls, [DNODATA, DNODATA, DNODATA, 0.5]);
    }

    #[test]
    fn grid_aux_arrays_can_be_layered() {
        let dir = std::env::temp_dir().join("mf6_ffi_chdg");
        std::fs::create_dir_all(&dir).unwrap();
        let f = write(
            &dir,
            "a.chdg",
            "BEGIN OPTIONS\n  READARRAYGRID\n  AUXILIARY CONC TEMP\nEND OPTIONS\n\
             BEGIN PERIOD 1\n  HEAD\n    CONSTANT 1.\n  CONC LAYERED\n\
                 CONSTANT 3.\n    CONSTANT 4.\nEND PERIOD\n",
        );
        let g = grid(1, &[2, 1, 2]).unwrap();
        let mut file = open("GWF", "CHDG", &f, Some(&g), None).unwrap();
        next_period(&mut file, 1).unwrap();
        let (_, items) = file.blocks.last().unwrap();
        assert_eq!(items[1].tag, "AUX");
        assert_eq!(items[1].strs, ["CONC"]);
        assert_eq!(items[1].dbls, [3., 3., 4., 4.]);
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
