//! Input values. Indices are 0-based.

use crate::utilities::idm::input_definition::{ComponentDef, ParamDef};

/// Cell identifier for the model grid type, 0-based.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CellId {
    Dis { layer: u32, row: u32, col: u32 },
    Disv { layer: u32, cell: u32 },
    Disu { node: u32 },
}

/// Index whose sign carries meaning, e.g. SFR reach connections.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SignedIndex {
    pub index: u32,
    pub negative: bool,
}

/// Double that may be given as a time-series name.
#[derive(Debug, Clone, PartialEq)]
pub enum TsDouble {
    Value(f64),
    Series(String),
}

/// Array stored with the first dimension varying fastest.
#[derive(Debug, Clone, PartialEq)]
pub struct Array<T> {
    pub shape: Vec<usize>,
    pub data: Vec<T>,
}

/// Array that may instead name a time-array series (period blocks) or be
/// read from the model NetCDF file.
#[derive(Debug, Clone, PartialEq)]
pub enum ArrayInput<T> {
    Values(Array<T>),
    Series(String),
    Netcdf,
}

/// Block that repeats with a header value, e.g. PERIOD 3.
#[derive(Debug, Clone, PartialEq)]
pub struct Numbered<T> {
    /// header number, 0-based
    pub index: Option<u32>,
    /// header text when it is not a number
    pub header: Option<String>,
    pub data: T,
}

/// Column of a list (recarray).
#[derive(Debug, Clone, PartialEq)]
pub enum Column {
    Int(Vec<i32>),
    Index(Vec<Option<u32>>),
    SignedIndex(Vec<SignedIndex>),
    Double(Vec<f64>),
    TsDouble(Vec<TsDouble>),
    Str(Vec<String>),
    /// None where the input is NONE (SFR reaches not connected to a cell)
    CellId(Vec<Option<CellId>>),
    /// fixed number of values per row, e.g. aux
    DoubleN {
        width: usize,
        data: Vec<f64>,
    },
    TsDoubleN {
        width: usize,
        data: Vec<TsDouble>,
    },
    /// variable number of values per row
    IntRagged(Vec<Vec<i32>>),
    IndexRagged(Vec<Vec<Option<u32>>>),
    SignedIndexRagged(Vec<Vec<SignedIndex>>),
    /// keystring setting per row
    Setting(Vec<Setting>),
}

/// One keystring entry, e.g. "STATUS ACTIVE" or "RATE 1.5".
#[derive(Debug, Clone, PartialEq)]
pub struct Setting {
    /// keystring member, e.g. STATUS or FLOWING_WELLRECORD
    pub tag: &'static str,
    /// values given, with their definitions
    pub values: Vec<(&'static ParamDef, Value)>,
}

/// List of rows.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Table {
    pub nrow: usize,
    pub columns: Vec<(&'static ParamDef, Column)>,
}

impl Table {
    pub fn column(&self, tag: &str) -> Option<&Column> {
        self.columns
            .iter()
            .find(|(p, _)| p.tag.eq_ignore_ascii_case(tag))
            .map(|(_, c)| c)
    }
}

/// Parameter value.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    /// keyword present
    Keyword,
    Int(i32),
    Index(Option<u32>),
    SignedIndex(SignedIndex),
    Double(f64),
    TsDouble(TsDouble),
    Str(String),
    Strings(Vec<String>),
    CellId(CellId),
    IntArray(Array<i32>),
    IndexArray(Array<Option<u32>>),
    DoubleArray(Array<f64>),
    /// array read from the model NetCDF file
    Netcdf,
    /// record members that were given, in order
    Record(Vec<(&'static ParamDef, Value)>),
    Table(Table),
}

/// Values read from one block.
#[derive(Debug, Clone, PartialEq)]
pub struct BlockData {
    pub name: &'static str,
    /// header value, e.g. the period number, 0-based
    pub index: Option<u32>,
    /// header text after the block name when it is not a number, e.g.
    /// "FILEOUT heads.csv" for an OBS CONTINUOUS block
    pub header: Option<String>,
    pub values: Vec<(&'static ParamDef, Value)>,
}

impl BlockData {
    pub fn get(&self, tag: &str) -> Option<&Value> {
        self.values
            .iter()
            .find(|(p, _)| p.tag.eq_ignore_ascii_case(tag) || p.mf6var.eq_ignore_ascii_case(tag))
            .map(|(_, v)| v)
    }
}

/// Input for one simulation, model, or package.
#[derive(Debug, Clone)]
pub struct ComponentInput {
    pub def: &'static ComponentDef,
    /// package name, e.g. CHD-1
    pub name: String,
    pub blocks: Vec<BlockData>,
    /// files this one names with FILEIN, e.g. time series and observations
    pub children: Vec<ComponentInput>,
}

impl ComponentInput {
    /// First block with the given name.
    pub fn block(&self, name: &str) -> Option<&BlockData> {
        self.blocks
            .iter()
            .find(|b| b.name.eq_ignore_ascii_case(name))
    }

    /// Value of a parameter in a block.
    pub fn get(&self, block: &str, tag: &str) -> Option<&Value> {
        self.block(block)?.get(tag)
    }

    /// Period blocks in file order.
    pub fn periods(&self) -> impl Iterator<Item = &BlockData> {
        self.blocks.iter().filter(|b| b.name == "PERIOD")
    }
}
