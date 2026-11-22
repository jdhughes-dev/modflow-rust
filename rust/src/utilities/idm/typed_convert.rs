//! Conversions from loaded values to the typed structs in `typed`.

use crate::utilities::idm::error::{Error, Result};
use crate::utilities::idm::input_definition::ParamDef;
use crate::utilities::idm::input_value::*;

fn bad(what: &str, got: &impl std::fmt::Debug) -> Error {
    let mut s = format!("{got:?}");
    s.truncate(80);
    Error::Convert(format!("expected {what}, found {s}"))
}

/// Error for a tag the typed struct does not have.
pub fn unknown(owner: &str, tag: &str) -> Error {
    Error::Convert(format!("{owner} has no field for {tag}"))
}

pub fn keyword(v: &Value) -> Result<bool> {
    match v {
        Value::Keyword => Ok(true),
        _ => Err(bad("keyword", v)),
    }
}

pub fn int(v: &Value) -> Result<i32> {
    match v {
        Value::Int(i) => Ok(*i),
        _ => Err(bad("integer", v)),
    }
}

pub fn index(v: &Value) -> Result<Option<u32>> {
    match v {
        Value::Index(i) => Ok(*i),
        _ => Err(bad("index", v)),
    }
}

pub fn signed(v: &Value) -> Result<SignedIndex> {
    match v {
        Value::SignedIndex(s) => Ok(*s),
        _ => Err(bad("signed index", v)),
    }
}

pub fn double(v: &Value) -> Result<f64> {
    match v {
        Value::Double(d) | Value::TsDouble(TsDouble::Value(d)) => Ok(*d),
        _ => Err(bad("double", v)),
    }
}

pub fn ts_double(v: &Value) -> Result<TsDouble> {
    match v {
        Value::Double(d) => Ok(TsDouble::Value(*d)),
        Value::TsDouble(t) => Ok(t.clone()),
        _ => Err(bad("double or time series", v)),
    }
}

pub fn string(v: &Value) -> Result<String> {
    match v {
        Value::Str(s) => Ok(s.clone()),
        _ => Err(bad("string", v)),
    }
}

pub fn strings(v: &Value) -> Result<Vec<String>> {
    match v {
        Value::Strings(s) => Ok(s.clone()),
        Value::Str(s) => Ok(vec![s.clone()]),
        _ => Err(bad("strings", v)),
    }
}

pub fn int_list(v: &Value) -> Result<Vec<i32>> {
    match v {
        Value::IntArray(a) => Ok(a.data.clone()),
        Value::Int(i) => Ok(vec![*i]),
        _ => Err(bad("integers", v)),
    }
}

pub fn double_list(v: &Value) -> Result<Vec<f64>> {
    match v {
        Value::DoubleArray(a) => Ok(a.data.clone()),
        Value::Double(d) => Ok(vec![*d]),
        _ => Err(bad("doubles", v)),
    }
}

pub fn int_array(v: &Value) -> Result<Array<i32>> {
    match v {
        Value::IntArray(a) => Ok(a.clone()),
        _ => Err(bad("integer array", v)),
    }
}

pub fn index_array(v: &Value) -> Result<Array<Option<u32>>> {
    match v {
        Value::IndexArray(a) => Ok(a.clone()),
        _ => Err(bad("index array", v)),
    }
}

pub fn double_array(v: &Value) -> Result<Array<f64>> {
    match v {
        Value::DoubleArray(a) => Ok(a.clone()),
        _ => Err(bad("double array", v)),
    }
}

pub fn int_input(v: &Value) -> Result<ArrayInput<i32>> {
    match v {
        Value::IntArray(a) => Ok(ArrayInput::Values(a.clone())),
        Value::Str(s) => Ok(ArrayInput::Series(s.clone())),
        Value::Netcdf => Ok(ArrayInput::Netcdf),
        _ => Err(bad("integer array or series", v)),
    }
}

pub fn index_input(v: &Value) -> Result<ArrayInput<Option<u32>>> {
    match v {
        Value::IndexArray(a) => Ok(ArrayInput::Values(a.clone())),
        Value::Str(s) => Ok(ArrayInput::Series(s.clone())),
        Value::Netcdf => Ok(ArrayInput::Netcdf),
        _ => Err(bad("index array or series", v)),
    }
}

pub fn double_input(v: &Value) -> Result<ArrayInput<f64>> {
    match v {
        Value::DoubleArray(a) => Ok(ArrayInput::Values(a.clone())),
        Value::Str(s) => Ok(ArrayInput::Series(s.clone())),
        Value::Netcdf => Ok(ArrayInput::Netcdf),
        _ => Err(bad("double array or series", v)),
    }
}

/// Aux array of an array-based period block: (aux name, values or series).
pub fn aux_input(v: &Value) -> Result<(String, ArrayInput<f64>)> {
    match v {
        Value::Record(r) if r.len() == 2 => Ok((string(&r[0].1)?, double_input(&r[1].1)?)),
        _ => Err(bad("aux array", v)),
    }
}

/// Members of a record value.
pub fn record(v: &Value) -> Result<&[(&'static ParamDef, Value)]> {
    match v {
        Value::Record(r) => Ok(r),
        _ => Err(bad("record", v)),
    }
}

/// Keystring entry inside a record: (member tag, its values).
pub fn setting(v: &Value) -> Result<(&'static str, &[(&'static ParamDef, Value)])> {
    match v {
        Value::Record(r) if r.len() == 1 => Ok((r[0].0.tag, record(&r[0].1)?)),
        _ => Err(bad("setting", v)),
    }
}

/// First value of a keystring entry.
pub fn first<'a>(values: &'a [(&'static ParamDef, Value)]) -> Result<&'a Value> {
    values
        .first()
        .map(|(_, v)| v)
        .ok_or_else(|| Error::Convert("setting has no value".into()))
}

pub fn table(v: &Value) -> Result<&Table> {
    match v {
        Value::Table(t) => Ok(t),
        _ => Err(bad("list", v)),
    }
}

// ---------- list columns ----------

pub fn col_int(c: &Column) -> Result<Vec<i32>> {
    match c {
        Column::Int(v) => Ok(v.clone()),
        _ => Err(bad("integer column", c)),
    }
}

pub fn col_bool(c: &Column) -> Result<Vec<bool>> {
    Ok(col_int(c)?.into_iter().map(|x| x != 0).collect())
}

pub fn col_index(c: &Column) -> Result<Vec<Option<u32>>> {
    match c {
        Column::Index(v) => Ok(v.clone()),
        _ => Err(bad("index column", c)),
    }
}

pub fn col_signed(c: &Column) -> Result<Vec<SignedIndex>> {
    match c {
        Column::SignedIndex(v) => Ok(v.clone()),
        _ => Err(bad("signed index column", c)),
    }
}

pub fn col_cellid(c: &Column) -> Result<Vec<Option<CellId>>> {
    match c {
        Column::CellId(v) => Ok(v.clone()),
        _ => Err(bad("cell id column", c)),
    }
}

pub fn col_double(c: &Column) -> Result<Vec<f64>> {
    match c {
        Column::Double(v) => Ok(v.clone()),
        _ => Err(bad("double column", c)),
    }
}

pub fn col_ts_double(c: &Column) -> Result<Vec<TsDouble>> {
    match c {
        Column::TsDouble(v) => Ok(v.clone()),
        Column::Double(v) => Ok(v.iter().map(|d| TsDouble::Value(*d)).collect()),
        _ => Err(bad("double column", c)),
    }
}

pub fn col_str(c: &Column) -> Result<Vec<String>> {
    match c {
        Column::Str(v) => Ok(v.clone()),
        _ => Err(bad("string column", c)),
    }
}

fn rows<T: Clone>(width: usize, data: &[T], nrow: usize) -> Vec<Vec<T>> {
    if width == 0 {
        return vec![Vec::new(); nrow];
    }
    data.chunks(width).map(<[T]>::to_vec).collect()
}

pub fn col_double_n(c: &Column, nrow: usize) -> Result<Vec<Vec<f64>>> {
    match c {
        Column::DoubleN { width, data } => Ok(rows(*width, data, nrow)),
        _ => Err(bad("double columns", c)),
    }
}

pub fn col_ts_double_n(c: &Column, nrow: usize) -> Result<Vec<Vec<TsDouble>>> {
    match c {
        Column::TsDoubleN { width, data } => Ok(rows(*width, data, nrow)),
        Column::DoubleN { width, data } => {
            let data: Vec<TsDouble> = data.iter().map(|d| TsDouble::Value(*d)).collect();
            Ok(rows(*width, &data, nrow))
        }
        _ => Err(bad("double columns", c)),
    }
}

pub fn col_int_ragged(c: &Column) -> Result<Vec<Vec<i32>>> {
    match c {
        Column::IntRagged(v) => Ok(v.clone()),
        _ => Err(bad("integer lists", c)),
    }
}

pub fn col_index_ragged(c: &Column) -> Result<Vec<Vec<Option<u32>>>> {
    match c {
        Column::IndexRagged(v) => Ok(v.clone()),
        _ => Err(bad("index lists", c)),
    }
}

pub fn col_signed_ragged(c: &Column) -> Result<Vec<Vec<SignedIndex>>> {
    match c {
        Column::SignedIndexRagged(v) => Ok(v.clone()),
        _ => Err(bad("signed index lists", c)),
    }
}

pub fn col_settings(c: &Column) -> Result<&[Setting]> {
    match c {
        Column::Setting(v) => Ok(v),
        _ => Err(bad("settings", c)),
    }
}
