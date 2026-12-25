//! Load a MODFLOW 6 block file using its component definition.
//!
//! Integers marked as indices in the DFN are converted from 1-based input to
//! 0-based values here.

use std::fs;
use std::path::Path;

use crate::utilities::array_read::array_reader_base::read_array;
use crate::utilities::block_parser::{LineReader, Tokens, parse_double, parse_int};
use crate::utilities::constants::DNODATA;
use crate::utilities::idm::error::Result;
use crate::utilities::idm::input_definition::{
    BlockDef, ComponentDef, IndexKind, ParamDef, ParamType,
};
use crate::utilities::idm::input_value::*;

pub mod ffi;

/// Discretization type of a model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DisKind {
    Dis,
    Disv,
    Disu,
    Dis2d,
    Disv1d,
}

/// Model grid shape, needed to read cell ids and grid arrays.
#[derive(Debug, Clone, PartialEq)]
pub struct ModelGrid {
    pub kind: DisKind,
    /// dimensions, slowest first: DIS [nlay, nrow, ncol], DISV [nlay, ncpl]
    pub shape: Vec<usize>,
}

impl ModelGrid {
    pub fn ncelldim(&self) -> usize {
        self.shape.len()
    }

    pub fn nodes(&self) -> usize {
        self.shape.iter().product()
    }

    /// Cells per layer.
    pub fn ncpl(&self) -> usize {
        match self.kind {
            DisKind::Dis | DisKind::Disv => self.shape[1..].iter().product(),
            _ => self.nodes(),
        }
    }

    /// Number of layers and, for DIS, the row length of a layer.
    fn layers(&self) -> (usize, Option<usize>) {
        match self.kind {
            DisKind::Dis => (self.shape[0], Some(self.shape[2])),
            DisKind::Disv => (self.shape[0], None),
            _ => (1, None),
        }
    }

    fn dim(&self, name: &str) -> Option<usize> {
        match (self.kind, name) {
            (_, "NODES") => Some(self.nodes()),
            (_, "NCPL") => Some(self.ncpl()),
            (_, "NCELLDIM") => Some(self.ncelldim()),
            (DisKind::Dis | DisKind::Disv, "NLAY") => Some(self.shape[0]),
            (DisKind::Dis, "NROW") => Some(self.shape[1]),
            (DisKind::Dis, "NCOL") => Some(self.shape[2]),
            (DisKind::Dis2d, "NROW") => Some(self.shape[0]),
            (DisKind::Dis2d, "NCOL") => Some(self.shape[1]),
            _ => None,
        }
    }

    /// Convert 1-based cell id values.
    fn cellid(&self, v: &[i32]) -> Option<CellId> {
        let u = |x: i32| if x > 0 { Some(x as u32 - 1) } else { None };
        match self.kind {
            DisKind::Dis => Some(CellId::Dis {
                layer: u(v[0])?,
                row: u(v[1])?,
                col: u(v[2])?,
            }),
            DisKind::Disv => Some(CellId::Disv {
                layer: u(v[0])?,
                cell: u(v[1])?,
            }),
            DisKind::Dis2d => Some(CellId::Dis {
                layer: 0,
                row: u(v[0])?,
                col: u(v[1])?,
            }),
            DisKind::Disu | DisKind::Disv1d => Some(CellId::Disu { node: u(v[0])? }),
        }
    }
}

/// Context for loading one file.
#[derive(Default, Clone, Copy)]
pub struct LoadContext<'a> {
    /// grid of the model the package belongs to
    pub grid: Option<&'a ModelGrid>,
    /// grid of the second model of an exchange
    pub grid_b: Option<&'a ModelGrid>,
    /// number of stress periods; later period blocks are not read
    pub nper: Option<u32>,
}

impl<'a> LoadContext<'a> {
    /// Grid of a cell id column.
    pub fn grid_for(&self, tag: &str) -> Option<&'a ModelGrid> {
        // second model of an exchange: CELLIDM2, and CELLIDM of an exchange GNC
        let second = tag == "CELLIDM2" || (tag == "CELLIDM" && self.grid_b.is_some());
        if second { self.grid_b } else { self.grid }
    }
}

/// Convert a 1-based index; 0 means none.
fn to_index(v: i32) -> Option<u32> {
    if v > 0 { Some(v as u32 - 1) } else { None }
}

fn to_signed(v: i32) -> SignedIndex {
    SignedIndex {
        index: v.unsigned_abs().saturating_sub(1),
        negative: v < 0,
    }
}

struct Loader<'a> {
    def: &'static ComponentDef,
    ctx: LoadContext<'a>,
    /// read list blocks
    lists: bool,
    rd: LineReader,
    blocks: Vec<BlockData>,
    /// files named by FILEIN, as (file type, file name), e.g. ("TS6", "a.ts")
    refs: Vec<(String, String)>,
    /// where each value of each block was read
    marks: Vec<Vec<Mark>>,
    /// marks of the block being read
    cur_marks: Vec<Mark>,
    /// number of the last period block read
    last_period: Option<u32>,
}

/// Where a value of a block was read.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Mark {
    /// lines of the block read when the value was complete, comments excluded
    pub line: usize,
    /// array files the value opened
    pub nopened: usize,
}

/// Load a file for the given component definition.
pub fn load_file(
    def: &'static ComponentDef,
    path: &Path,
    base_dir: &Path,
    name: &str,
    ctx: LoadContext,
) -> Result<ComponentInput> {
    let FileBlocks {
        blocks, refs, rd, ..
    } = load_blocks(def, path, base_dir, ctx, true)?;
    let mut children = Vec::new();
    for (ftype, fname) in &refs {
        let Some(cdef) = child_definition(def, ftype, &rd.resolve(fname)) else {
            // not a block file, e.g. NETCDF
            continue;
        };
        let path = rd.resolve(fname);
        let child = load_file(cdef, &path, base_dir, fname, ctx)
            .map_err(|e| rd.error(format!("{ftype} {fname}: {e}")))?;
        children.push(child);
    }
    Ok(ComponentInput {
        def,
        name: name.to_string(),
        blocks,
        children,
    })
}

/// Blocks of one file, without the files it names.
pub struct FileBlocks {
    pub blocks: Vec<BlockData>,
    /// files named by FILEIN, as (file type, file name)
    pub refs: Vec<(String, String)>,
    /// reader, to resolve the names in `refs`
    pub rd: LineReader,
    /// per block, where each value was read; empty for blocks that are not
    /// read a tag at a time
    pub marks: Vec<Vec<Mark>>,
}

/// Load the blocks of one file without the files it names. Without `lists`,
/// list blocks are skipped and stored empty.
pub fn load_blocks(
    def: &'static ComponentDef,
    path: &Path,
    base_dir: &Path,
    ctx: LoadContext,
    lists: bool,
) -> Result<FileBlocks> {
    let rd = LineReader::open(path, base_dir)?;
    let mut ld = Loader {
        def,
        ctx,
        lists,
        rd,
        blocks: Vec::new(),
        refs: Vec::new(),
        marks: Vec::new(),
        cur_marks: Vec::new(),
        last_period: None,
    };
    ld.load()?;
    Ok(FileBlocks {
        blocks: ld.blocks,
        refs: ld.refs,
        rd: ld.rd,
        marks: ld.marks,
    })
}

/// A file read up to its first PERIOD block, whose period blocks are then
/// read one at a time.
pub struct PeriodReader {
    def: &'static ComponentDef,
    rd: Option<LineReader>,
    /// blocks before the period blocks, for dimensions and options
    blocks: Vec<BlockData>,
    last_period: Option<u32>,
    /// where each value of the last period block was read
    marks: Vec<Mark>,
}

impl PeriodReader {
    /// Continue from blocks read with `nper: Some(0)`.
    pub fn new(def: &'static ComponentDef, blocks: Vec<BlockData>, rd: LineReader) -> Self {
        PeriodReader {
            def,
            rd: Some(rd),
            blocks,
            last_period: None,
            marks: Vec::new(),
        }
    }

    /// Where each value of the last period block was read; empty for a list.
    pub fn marks(&self) -> &[Mark] {
        &self.marks
    }

    /// Read the next PERIOD block; None at the end of the period blocks.
    pub fn next(&mut self, ctx: LoadContext) -> Result<Option<BlockData>> {
        let Some(rd) = self.rd.take() else {
            return Ok(None);
        };
        let mut ld = Loader {
            def: self.def,
            ctx,
            lists: true,
            rd,
            blocks: std::mem::take(&mut self.blocks),
            refs: Vec::new(),
            marks: Vec::new(),
            cur_marks: Vec::new(),
            last_period: self.last_period,
        };
        let r = ld.next_period();
        self.rd = Some(ld.rd);
        self.blocks = ld.blocks;
        self.last_period = ld.last_period;
        self.marks = ld.marks.pop().unwrap_or_default();
        r
    }
}

/// Definition for a file named by FILEIN, e.g. TS6 -> UTL-TS.
fn child_definition(
    parent: &ComponentDef,
    ftype: &str,
    path: &Path,
) -> Option<&'static ComponentDef> {
    let sub = ftype.trim_end_matches('6').to_ascii_uppercase();
    let sub = match (sub.as_str(), parent.subcomponent) {
        ("TAB", "LAK") => "LAKTAB".to_string(),
        ("TAB", "SFR") => "SFRTAB".to_string(),
        ("SPC", _) => format!(
            "SPC{}",
            crate::utilities::idm::idm_load::array_variant(path)
        ),
        _ => sub,
    };
    [parent.component, "UTL", "GWF", "GWT", "GWE"]
        .iter()
        .find_map(|c| crate::utilities::idm::definition(c, &sub))
}

impl<'a> Loader<'a> {
    fn load(&mut self) -> Result<()> {
        let mut last: Option<usize> = None;
        while let Some(line) = self.rd.next_line() {
            let mut tok = Tokens::new(&line);
            match tok.next_upper().as_str() {
                "BEGIN" => {}
                "END" => return Err(self.rd.error("END found outside a block")),
                // text between blocks is ignored
                _ => continue,
            }
            let bname = tok.next_upper();
            let pos = self.def.blocks.iter().position(|b| b.name == bname);
            // after the period blocks, any other block ends the input
            if self.last_period.is_some() && bname != "PERIOD" {
                break;
            }
            let in_order = match (pos, last) {
                (None, _) => false,
                (Some(bi), Some(l)) => bi > l || (bi == l && self.def.blocks[bi].block_variable),
                (Some(_), None) => true,
            };
            if !in_order {
                // a block the Fortran does not search for: input readers that
                // are not IDM skip it; IDM stops if nothing required remains
                if !self.def.idm {
                    self.skip_block(&bname)?;
                    continue;
                }
                let from = last.map_or(0, |l| l + 1);
                if self.def.blocks[from..]
                    .iter()
                    .any(|b| b.required && b.name != "PERIOD")
                {
                    return Err(match pos {
                        None => self.rd.error(format!("unknown block '{bname}'")),
                        Some(_) => self
                            .rd
                            .error(format!("block {bname} out of order or repeated")),
                    });
                }
                break;
            }
            let bi = pos.expect("block is defined");
            let bdef = &self.def.blocks[bi];
            self.check_required(last.map_or(0, |l| l + 1), bi)?;
            last = Some(bi);
            let header = tok.rest().to_string();
            let numbered =
                parse_int(tok.clone().next().unwrap_or("")).is_some() || bdef.name == "PERIOD";
            let index = if bdef.block_variable && numbered {
                let s = tok.next().unwrap_or("");
                let n = parse_int(s)
                    .ok_or_else(|| self.rd.error(format!("invalid {bname} number '{s}'")))?;
                if bname == "PERIOD" {
                    let n = n.max(0) as u32;
                    if self.last_period.is_some_and(|p| n <= p) {
                        return Err(self.rd.error("period numbers not increasing"));
                    }
                    if self.ctx.nper.is_some_and(|np| n > np) {
                        // left for PeriodReader
                        self.rd.backspace();
                        break;
                    }
                    self.last_period = Some(n);
                }
                to_index(n)
            } else {
                None
            };
            let values = if !self.lists && bdef.aggregate {
                self.skip_block(bdef.name)?;
                Vec::new()
            } else {
                self.read_block(bdef)?
            };
            let header = if bdef.block_variable && !numbered {
                Some(header)
            } else {
                None
            };
            self.blocks.push(BlockData {
                name: bdef.name,
                index,
                header,
                values,
            });
            self.marks.push(std::mem::take(&mut self.cur_marks));
            // the Fortran stops reading after the last block it defines
            if bi + 1 == self.def.blocks.len() && !bdef.block_variable {
                break;
            }
        }
        self.check_required(last.map_or(0, |l| l + 1), self.def.blocks.len())
    }

    /// Read the next PERIOD block; None at the end of the file or at a
    /// block that is not a PERIOD block.
    fn next_period(&mut self) -> Result<Option<BlockData>> {
        let Some(bdef) = self.def.block("PERIOD") else {
            return Ok(None);
        };
        while let Some(line) = self.rd.next_line() {
            let mut tok = Tokens::new(&line);
            match tok.next_upper().as_str() {
                "BEGIN" => {}
                "END" => return Err(self.rd.error("END found outside a block")),
                _ => continue,
            }
            if tok.next_upper() != "PERIOD" {
                self.rd.backspace();
                return Ok(None);
            }
            let s = tok.next().unwrap_or("");
            let n = parse_int(s)
                .ok_or_else(|| self.rd.error(format!("invalid PERIOD number '{s}'")))?
                .max(0) as u32;
            if self.last_period.is_some_and(|p| n <= p) {
                return Err(self.rd.error("period numbers not increasing"));
            }
            self.last_period = Some(n);
            let values = self.read_block(bdef)?;
            self.marks = vec![std::mem::take(&mut self.cur_marks)];
            return Ok(Some(BlockData {
                name: bdef.name,
                index: to_index(n as i32),
                header: None,
                values,
            }));
        }
        Ok(None)
    }

    /// Files named in list rows, e.g. "1 TAB6 FILEIN lak1.tab".
    fn table_refs(&mut self, table: &Table) {
        let Some(i) = table.columns.iter().position(|(p, _)| p.tag == "FILEIN") else {
            return;
        };
        let Some((head, Column::Int(present))) = i.checked_sub(1).map(|h| &table.columns[h]) else {
            return;
        };
        let Some((_, Column::Str(names))) = table.columns.get(i + 1) else {
            return;
        };
        for (p, f) in present.iter().zip(names) {
            if *p == 1 {
                self.refs.push((head.tag.to_string(), f.clone()));
            }
        }
    }

    /// Skip lines to the END of a block.
    fn skip_block(&mut self, name: &str) -> Result<()> {
        while let Some(line) = self.rd.next_line() {
            let mut tok = Tokens::new(&line);
            if tok.next_upper() == "END" && tok.next_upper() == name {
                return Ok(());
            }
        }
        Err(self.rd.error(format!("END {name} not found")))
    }

    /// Error if a required block in [from, to) was skipped.
    fn check_required(&self, from: usize, to: usize) -> Result<()> {
        if from >= to || !self.def.idm {
            return Ok(());
        }
        for b in &self.def.blocks[from..to] {
            if b.required && b.name != "PERIOD" && !self.blocks.iter().any(|d| d.name == b.name) {
                return Err(self
                    .rd
                    .error(format!("required block {} not found", b.name)));
            }
        }
        Ok(())
    }

    fn read_block(&mut self, bdef: &'static BlockDef) -> Result<Vec<(&'static ParamDef, Value)>> {
        // the whole block body may come from an OPEN/CLOSE file
        if bdef.name != "GRIDDATA"
            && let Some(line) = self.rd.next_line()
        {
            let mut tok = Tokens::new(&line);
            let w = tok.next_upper();
            let rest = tok.rest().to_ascii_uppercase();
            if w == "OPEN/CLOSE" && !rest.contains("(BINARY)") && !rest.contains("SFAC") {
                let fname = tok.next().unwrap_or("").to_string();
                self.rd.push_file(&fname)?;
            } else if w == "OPEN/CLOSE" && bdef.aggregate {
                let fname = tok.next().unwrap_or("").to_string();
                let agg = self
                    .def
                    .aggregate(bdef.name)
                    .ok_or_else(|| self.rd.error("binary input needs a list block"))?;
                let table = self.read_binary_table(agg, &fname)?;
                self.expect_end(bdef)?;
                return Ok(vec![(agg, Value::Table(table))]);
            } else {
                self.rd.backspace();
            }
        }
        let agg = self
            .def
            .aggregate(bdef.name)
            .filter(|a| matches!(a.ptype, ParamType::Recarray(_)));
        if let Some(agg) = agg {
            let mut values = Vec::new();
            let table = self.read_table(bdef, agg, &mut values)?;
            self.table_refs(&table);
            values.insert(0, (agg, Value::Table(table)));
            self.cur_marks.insert(0, Mark::default());
            Ok(values)
        } else if let [p] = self
            .def
            .block_params(bdef.name)
            .filter(|p| p.tag != bdef.block_variable_tag)
            .collect::<Vec<_>>()[..]
            && !p.tagged
            && matches!(p.ptype, ParamType::DoubleArray(_))
        {
            let n = self.dim("NCPL")?;
            let data = read_array::<f64>(&mut self.rd, n, None)?;
            self.expect_end(bdef)?;
            Ok(vec![(
                p,
                Value::DoubleArray(Array {
                    shape: vec![n],
                    data,
                }),
            )])
        } else {
            self.read_params(bdef)
        }
    }

    fn expect_end(&mut self, bdef: &BlockDef) -> Result<()> {
        let line = self
            .rd
            .next_line()
            .ok_or_else(|| self.rd.error("unexpected end of file"))?;
        let mut tok = Tokens::new(&line);
        if tok.next_upper() == "END" && tok.next_upper() == bdef.name {
            Ok(())
        } else {
            Err(self.rd.error(format!("expected END {}", bdef.name)))
        }
    }

    /// Next line of a block, or None at its END.
    fn block_line(&mut self, bdef: &BlockDef) -> Result<Option<String>> {
        let line = self.rd.next_line().ok_or_else(|| {
            self.rd
                .error(format!("unexpected end of file in block {}", bdef.name))
        })?;
        let mut tok = Tokens::new(&line);
        match tok.next_upper().as_str() {
            "END" => {
                let n = tok.next_upper();
                if n != bdef.name {
                    return Err(self
                        .rd
                        .error(format!("expected END {}, found END {n}", bdef.name)));
                }
                Ok(None)
            }
            "BEGIN" => Err(self
                .rd
                .error(format!("BEGIN found inside block {}", bdef.name))),
            _ => Ok(Some(line)),
        }
    }

    // ---------- dimensions and options ----------

    /// Integer value of a scalar read so far in this file.
    fn scalar(&self, name: &str) -> Option<i32> {
        self.blocks
            .iter()
            .flat_map(|b| b.values.iter())
            .find_map(|(p, v)| {
                if p.tag.eq_ignore_ascii_case(name) || p.mf6var.eq_ignore_ascii_case(name) {
                    match v {
                        Value::Int(i) => Some(*i),
                        Value::Keyword => Some(1),
                        _ => None,
                    }
                } else {
                    None
                }
            })
    }

    /// Number of names in a string list read so far, including in records.
    fn strings_len(&self, name: &str) -> Option<usize> {
        fn find(values: &[(&'static ParamDef, Value)], name: &str) -> Option<usize> {
            values.iter().find_map(|(p, v)| match v {
                Value::Strings(s) if p.tag.eq_ignore_ascii_case(name) => Some(s.len()),
                Value::Record(r) => find(r, name),
                _ => None,
            })
        }
        self.blocks.iter().find_map(|b| find(&b.values, name))
    }

    fn aux_names(&self) -> Vec<String> {
        self.blocks
            .iter()
            .flat_map(|b| b.values.iter())
            .find_map(|(p, v)| match (p.tag, v) {
                ("AUXILIARY", Value::Strings(s)) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default()
    }

    fn naux(&self) -> usize {
        self.aux_names().len()
    }

    fn option(&self, name: &str) -> bool {
        self.scalar(name).is_some_and(|v| v > 0)
    }

    /// Whether time-series names may replace doubles.
    fn ts_active(&self) -> bool {
        self.blocks
            .iter()
            .flat_map(|b| b.values.iter())
            .any(|(p, _)| p.tag == "TS6_FILENAME")
    }

    /// Size of a named dimension.
    fn dim(&self, name: &str) -> Result<usize> {
        if name == "NAUX" {
            return Ok(self.naux());
        }
        if let Some(base) = name.strip_suffix("-1") {
            return Ok(self.dim(base)?.saturating_sub(1));
        }
        if let Some(v) = self.scalar(name) {
            return Ok(v.max(0) as usize);
        }
        if let Some(n) = self.strings_len(name) {
            return Ok(n);
        }
        if let Some(v) = self.ctx.grid.and_then(|g| g.dim(name)) {
            return Ok(v);
        }
        Err(self.rd.error(format!("dimension {name} is not known")))
    }

    // ---------- scalar, record, and array parameters ----------

    fn read_params(&mut self, bdef: &'static BlockDef) -> Result<Vec<(&'static ParamDef, Value)>> {
        let mut values: Vec<(&'static ParamDef, Value)> = Vec::new();
        let mut marks = Vec::new();
        let (line0, opened0) = (self.rd.nlines, self.rd.nopened);
        while let Some(line) = self.block_line(bdef)? {
            self.mark(&mut marks, values.len(), line0, opened0);
            let mut tok = Tokens::new(&line);
            let mut tag = tok.next_upper();
            // the time-series reader accepts NAME for NAMES
            if self.def.subcomponent == "TS" && tag == "NAME" {
                tag = "NAMES".to_string();
            }
            let Some(p) = self.def.param(bdef.name, &tag) else {
                // an aux variable name in an array-based period block
                if let Some(aux) = self.aux_array(bdef, &tag, &mut tok)? {
                    values.push(aux);
                    continue;
                }
                return Err(self
                    .rd
                    .error(format!("unknown tag '{tag}' in block {}", bdef.name)));
            };
            if p.in_record {
                self.read_record_line(bdef, p, &mut tok, &mut values)?;
                continue;
            }
            let v = match p.ptype {
                ParamType::Keyword => Value::Keyword,
                ParamType::Integer => self.int_value(p, &mut tok)?,
                ParamType::Double => Value::Double(self.double(&mut tok)?),
                ParamType::String => self.string_value(p, &mut tok),
                ParamType::IntegerArray(_) | ParamType::DoubleArray(_) => {
                    self.grid_array(p, &mut tok)?
                }
                _ => return Err(self.rd.error(format!("unexpected tag '{tag}'"))),
            };
            values.push((p, v));
            // values read so far are visible to later lookups in this block
            self.pending(&values);
        }
        self.mark(&mut marks, values.len(), line0, opened0);
        self.cur_marks = marks;
        self.clear_pending();
        Ok(values)
    }

    /// Mark the values added since the last call as read before the line
    /// just read; the files they opened are counted on the first of them.
    fn mark(&self, marks: &mut Vec<Mark>, nvalues: usize, line0: usize, opened0: usize) {
        let line = self.rd.nlines - 1 - line0;
        let mut nopened =
            self.rd.nopened - opened0 - marks.iter().map(|m| m.nopened).sum::<usize>();
        while marks.len() < nvalues {
            marks.push(Mark { line, nopened });
            nopened = 0;
        }
    }

    /// Keep values of the block being read visible to dimension lookups.
    fn pending(&mut self, values: &[(&'static ParamDef, Value)]) {
        self.clear_pending();
        self.blocks.push(BlockData {
            name: "__PENDING__",
            index: None,
            header: None,
            values: values.to_vec(),
        });
    }

    fn clear_pending(&mut self) {
        if self.blocks.last().is_some_and(|b| b.name == "__PENDING__") {
            self.blocks.pop();
        }
    }

    fn token<'t>(&self, tok: &mut Tokens<'t>) -> Result<&'t str> {
        tok.next().ok_or_else(|| self.rd.error("expected a value"))
    }

    fn int(&self, tok: &mut Tokens) -> Result<i32> {
        let s = self.token(tok)?;
        parse_int(s).ok_or_else(|| self.rd.error(format!("invalid integer '{s}'")))
    }

    fn double(&self, tok: &mut Tokens) -> Result<f64> {
        let s = self.token(tok)?;
        parse_double(s).ok_or_else(|| self.rd.error(format!("invalid number '{s}'")))
    }

    fn int_value(&self, p: &ParamDef, tok: &mut Tokens) -> Result<Value> {
        let v = self.int(tok)?;
        Ok(match p.index {
            IndexKind::Index => Value::Index(to_index(v)),
            IndexKind::SignedIndex => Value::SignedIndex(to_signed(v)),
            _ => Value::Int(v),
        })
    }

    fn ts_double(&self, p: &ParamDef, tok: &mut Tokens) -> Result<Value> {
        let s = self.token(tok)?;
        match parse_double(s) {
            Some(v) if p.timeseries && self.ts_active() => Ok(Value::TsDouble(TsDouble::Value(v))),
            Some(v) => Ok(Value::Double(v)),
            None if p.timeseries && self.ts_active() => {
                Ok(Value::TsDouble(TsDouble::Series(s.to_string())))
            }
            None => Err(self.rd.error(format!("invalid number '{s}'"))),
        }
    }

    fn case(p: &ParamDef, s: &str) -> String {
        if p.preserve_case {
            s.to_string()
        } else {
            s.to_ascii_uppercase()
        }
    }

    fn string_value(&self, p: &ParamDef, tok: &mut Tokens) -> Value {
        if p.shape == ["NAUX"] || (p.in_record && !p.shape.is_empty()) {
            let mut names = Vec::new();
            for t in tok.by_ref() {
                names.push(t.to_ascii_uppercase());
            }
            Value::Strings(names)
        } else {
            Value::Str(tok.next().map(|s| Self::case(p, s)).unwrap_or_default())
        }
    }

    /// Read a record that starts with an in-record tag, e.g. "TS6 FILEIN f".
    fn read_record_line(
        &mut self,
        bdef: &BlockDef,
        first: &'static ParamDef,
        tok: &mut Tokens,
        values: &mut Vec<(&'static ParamDef, Value)>,
    ) -> Result<()> {
        let tag2 = tok.clone().next_upper();
        let rec = self.find_record(bdef.name, first.tag, &tag2)?;
        let ParamType::Record(members) = rec.ptype else {
            unreachable!()
        };
        // file records keep only the file name
        if members.len() == 3 && (members[1] == "FILEIN" || members[1] == "FILEOUT") {
            tok.next();
            let fp = self.member(bdef.name, members[2])?;
            let fname = self.token(tok)?.to_string();
            if members[1] == "FILEIN" {
                self.refs.push((members[0].to_string(), fname.clone()));
                if let Some((_, Value::Strings(s))) =
                    values.iter_mut().find(|(p, _)| std::ptr::eq(*p, fp))
                {
                    s.push(fname);
                    return Ok(());
                }
                values.push((fp, Value::Strings(vec![fname])));
            } else {
                values.push((fp, Value::Str(fname)));
            }
            return Ok(());
        }
        let v = self.read_record(bdef.name, members, tok, true)?;
        values.push((rec, Value::Record(v)));
        Ok(())
    }

    /// Record definition whose first member is tag1, preferring one whose
    /// second member is the keyword tag2.
    fn find_record(&self, block: &str, tag1: &str, tag2: &str) -> Result<&'static ParamDef> {
        let records: Vec<&'static ParamDef> = self
            .def
            .block_params(block)
            .filter(|p| matches!(p.ptype, ParamType::Record(m) if m[0] == tag1))
            .collect();
        records
            .iter()
            .find(|p| matches!(p.ptype, ParamType::Record(m) if m.len() > 1 && m[1] == tag2))
            .or_else(|| {
                records.iter().find(|p| {
                    matches!(p.ptype, ParamType::Record(m) if m.len() == 1 ||
                        self.member(block, m[1]).is_ok_and(|q| q.ptype != ParamType::Keyword))
                })
            })
            .or_else(|| records.first())
            .copied()
            .ok_or_else(|| self.rd.error(format!("no record for '{tag1} {tag2}'")))
    }

    /// Definition of a record or recarray member.
    fn member(&self, block: &str, tag: &str) -> Result<&'static ParamDef> {
        self.def
            .param(block, tag)
            .or_else(|| {
                self.def
                    .aggregates
                    .iter()
                    .find(|p| p.block == block && p.tag == tag)
            })
            .ok_or_else(|| {
                self.rd
                    .error(format!("no definition for '{tag}' in block {block}"))
            })
    }

    /// Read record members in order; tagged members are preceded by their tag.
    fn read_record(
        &self,
        block: &str,
        members: &'static [&'static str],
        tok: &mut Tokens,
        first_read: bool,
    ) -> Result<Vec<(&'static ParamDef, Value)>> {
        let mut out = Vec::new();
        for (i, m) in members.iter().enumerate() {
            let p = self.member(block, m)?;
            if i == 0 && first_read && p.ptype == ParamType::Keyword {
                out.push((p, Value::Keyword));
                continue;
            }
            if tok.is_empty() {
                if p.required && p.ptype != ParamType::Keyword {
                    return Err(self.rd.error(format!("missing value for {m}")));
                }
                break;
            }
            match p.ptype {
                ParamType::Keyword => {
                    let t = tok.next_upper();
                    if t != p.tag {
                        return Err(self.rd.error(format!("expected {m}, found '{t}'")));
                    }
                    out.push((p, Value::Keyword));
                }
                ParamType::Record(sub) => {
                    let v = self.read_record(block, sub, tok, false)?;
                    out.push((p, Value::Record(v)));
                }
                ParamType::Keystring(alts) => out.push((p, self.read_setting(block, alts, tok)?)),
                _ => {
                    if p.tagged && !(i == 0 && first_read) {
                        let t = tok.next_upper();
                        if t != p.tag {
                            return Err(self.rd.error(format!("expected {m}, found '{t}'")));
                        }
                    }
                    out.push((p, self.read_scalar(p, tok)?));
                }
            }
        }
        Ok(out)
    }

    /// Read one keystring entry, e.g. "STATUS ACTIVE" or "FREQUENCY 2".
    fn read_setting(
        &self,
        block: &str,
        alts: &'static [&'static str],
        tok: &mut Tokens,
    ) -> Result<Value> {
        let key = tok.next_upper();
        for a in alts {
            let p = self.member(block, a)?;
            let head = match p.ptype {
                ParamType::Record(m) => m[0],
                _ => p.tag,
            };
            if head != key {
                continue;
            }
            let values = match p.ptype {
                ParamType::Keyword => vec![],
                ParamType::Record(m) => self.read_record(block, m, tok, true)?,
                _ => vec![(p, self.read_scalar(p, tok)?)],
            };
            return Ok(Value::Record(vec![(p, Value::Record(values))]));
        }
        Err(self.rd.error(format!("unknown setting '{key}'")))
    }

    /// Read a scalar or a trailing integer list.
    fn read_scalar(&self, p: &ParamDef, tok: &mut Tokens) -> Result<Value> {
        Ok(match p.ptype {
            ParamType::Integer => self.int_value(p, tok)?,
            ParamType::Double => self.ts_double(p, tok)?,
            ParamType::String => self.string_value(p, tok),
            ParamType::IntegerArray(_) => {
                let mut v = Vec::new();
                while let Some(x) = tok.clone().next().and_then(parse_int) {
                    tok.next();
                    v.push(x);
                }
                Value::IntArray(Array {
                    shape: vec![v.len()],
                    data: v,
                })
            }
            ParamType::DoubleArray(_) => {
                let mut v = Vec::new();
                while let Some(x) = tok.clone().next().and_then(parse_double) {
                    tok.next();
                    v.push(x);
                }
                Value::DoubleArray(Array {
                    shape: vec![v.len()],
                    data: v,
                })
            }
            _ => return Err(self.rd.error(format!("unexpected type for {}", p.tag))),
        })
    }

    /// Read a grid array: "TAG [LAYERED]" then control record(s).
    fn grid_array(&mut self, p: &ParamDef, tok: &mut Tokens) -> Result<Value> {
        self.shaped_array(p, p.shape, tok)
    }

    /// Read a grid array of the given shape.
    fn shaped_array(&mut self, p: &ParamDef, dims: &[&str], tok: &mut Tokens) -> Result<Value> {
        let opt = tok.next_upper();
        if opt == "NETCDF" {
            return Ok(Value::Netcdf);
        }
        if opt == "TIMEARRAYSERIES" {
            let name = self.token(tok)?.to_ascii_uppercase();
            return Ok(Value::Str(name));
        }
        let layered = opt == "LAYERED" && p.layered;
        let shape: Vec<usize> = dims.iter().map(|s| self.dim(s)).collect::<Result<_>>()?;
        let n: usize = shape.iter().product();
        let is_int = matches!(p.ptype, ParamType::IntegerArray(_));
        let (nlayer, rowlen) = if layered {
            self.ctx
                .grid
                .map_or_else(|| self.own_layers(), |g| g.layers())
        } else if shape.len() == 2 {
            (1, Some(shape[0]))
        } else {
            (1, None)
        };
        let per = n / nlayer.max(1);
        if is_int {
            let mut data = Vec::with_capacity(n);
            for _ in 0..nlayer {
                data.extend(read_array::<i32>(&mut self.rd, per, rowlen)?);
            }
            if p.index == IndexKind::Index {
                let data = data.into_iter().map(to_index).collect();
                return Ok(Value::IndexArray(Array { shape, data }));
            }
            Ok(Value::IntArray(Array { shape, data }))
        } else {
            let mut data = Vec::with_capacity(n);
            for _ in 0..nlayer {
                data.extend(read_array::<f64>(&mut self.rd, per, rowlen)?);
            }
            Ok(Value::DoubleArray(Array { shape, data }))
        }
    }

    /// Layers of a discretization package being read, before a grid exists.
    fn own_layers(&self) -> (usize, Option<usize>) {
        let d = |n: &str| self.scalar(n).unwrap_or(1).max(1) as usize;
        match self.def.subcomponent {
            "DIS" => (d("NLAY"), Some(d("NCOL"))),
            "DISV" => (d("NLAY"), None),
            _ => (1, None),
        }
    }

    /// Array for an aux variable named in an array-based period block.
    fn aux_array(
        &mut self,
        bdef: &BlockDef,
        name: &str,
        tok: &mut Tokens,
    ) -> Result<Option<(&'static ParamDef, Value)>> {
        if !self.aux_names().iter().any(|a| a == name) {
            return Ok(None);
        }
        let Some(p) = self
            .def
            .block_params(bdef.name)
            .find(|p| p.mf6var == "AUXVAR" || p.tag == "AUX")
        else {
            return Ok(None);
        };
        // one row of the aux array, shaped and layered as the other arrays
        let dims = p.shape.strip_prefix(&["NAUX"]).unwrap_or(p.shape);
        let v = self.shaped_array(p, dims, tok)?;
        Ok(Some((
            p,
            Value::Record(vec![(p, Value::Str(name.to_string())), (p, v)]),
        )))
    }

    // ---------- lists ----------

    /// Whether an optional list column is read (LoadContext in_scope).
    fn in_scope(&self, p: &ParamDef) -> bool {
        if p.required {
            return true;
        }
        if matches!(
            p.ptype,
            ParamType::Record(_) | ParamType::Recarray(_) | ParamType::Keystring(_)
        ) {
            return false;
        }
        if self.def.advanced {
            return true;
        }
        let sub = self.def.subcomponent;
        if p.mf6var == "AUXVAR" || p.tag == "AUX" {
            return self.naux() > 0;
        }
        if p.tag == "BOUNDNAME" {
            return self.option("BOUNDNAMES");
        }
        if p.mf6var == format!("I{}", &sub[..sub.len().min(3)]) {
            return false;
        }
        match sub {
            "EVT" if p.tag == "PXDP" || p.tag == "PETM" => {
                self.scalar("NSEG").is_some_and(|v| v > 1)
            }
            "EVT" if p.tag == "PETM0" => self.option("SURFRATESPEC"),
            "MVR" | "MVT" | "MVE" if p.tag.starts_with("MNAME") => self.option("MODELNAMES"),
            "NAM" | "SPC" | "SPCA" => true,
            "SSM" => p.tag == "MIXED",
            "SFRTAB" if p.tag == "MANFRACTION" => self.scalar("NCOL").is_some_and(|v| v > 2),
            "LAKTAB" if p.tag == "BAREA" => self.scalar("NCOL").is_some_and(|v| v > 3),
            _ => false,
        }
    }

    fn columns(&self, block: &str, agg: &ParamDef) -> Result<Vec<&'static ParamDef>> {
        let ParamType::Recarray(members) = agg.ptype else {
            return Err(self.rd.error(format!("{} is not a list", agg.tag)));
        };
        let mut cols = Vec::new();
        for m in members {
            let p = self.member(block, m)?;
            if self.in_scope(p) {
                cols.push(p);
                // a string read to the end of the line is the last column
                if p.ptype == ParamType::String && p.shape == ["LINELENGTH"] {
                    break;
                }
            }
        }
        Ok(cols)
    }

    fn grid_for(&self, p: &ParamDef) -> Result<&'a ModelGrid> {
        self.ctx
            .grid_for(p.tag)
            .ok_or_else(|| self.rd.error(format!("{} needs a model grid", p.tag)))
    }

    fn empty_column(&self, p: &ParamDef) -> Result<Column> {
        let ts = p.timeseries && self.ts_active();
        Ok(match (p.ptype, p.index) {
            (_, IndexKind::CellId) => Column::CellId(Vec::new()),
            (ParamType::Integer, IndexKind::Index) => Column::Index(Vec::new()),
            (ParamType::Integer, IndexKind::SignedIndex) => Column::SignedIndex(Vec::new()),
            (ParamType::Integer, _) => Column::Int(Vec::new()),
            (ParamType::IntegerArray(_), IndexKind::Index) => Column::IndexRagged(Vec::new()),
            (ParamType::IntegerArray(_), IndexKind::SignedIndex) => {
                Column::SignedIndexRagged(Vec::new())
            }
            (ParamType::IntegerArray(_), _) => Column::IntRagged(Vec::new()),
            (ParamType::Double, _) if ts => Column::TsDouble(Vec::new()),
            (ParamType::Double, _) => Column::Double(Vec::new()),
            (ParamType::DoubleArray(_), _) => {
                let width = self.dim(p.shape.first().copied().unwrap_or("NAUX"))?;
                if ts {
                    Column::TsDoubleN {
                        width,
                        data: Vec::new(),
                    }
                } else {
                    Column::DoubleN {
                        width,
                        data: Vec::new(),
                    }
                }
            }
            (ParamType::String, _) => Column::Str(Vec::new()),
            (ParamType::Keyword, _) => Column::Int(Vec::new()),
            (ParamType::Keystring(_), _) => Column::Setting(Vec::new()),
            _ => return Err(self.rd.error(format!("unsupported list column {}", p.tag))),
        })
    }

    fn read_table(
        &mut self,
        bdef: &'static BlockDef,
        agg: &'static ParamDef,
        extra: &mut Vec<(&'static ParamDef, Value)>,
    ) -> Result<Table> {
        let cols = self.columns(bdef.name, agg)?;
        let mut data: Vec<Column> = cols
            .iter()
            .map(|p| self.empty_column(p))
            .collect::<Result<_>>()?;
        let mut nrow = 0;
        // a scalar is marked with its line in the block body
        self.cur_marks.clear();
        let mut iline = 0;
        while let Some(line) = self.block_line(bdef)? {
            iline += 1;
            let mut tok = Tokens::new(&line);
            // scalar in a list block, e.g. MXITER in SOLUTIONGROUP
            let first = tok.clone().next_upper();
            if let Some(p) = self.def.param(bdef.name, &first)
                && !p.in_record
                && matches!(p.ptype, ParamType::Integer | ParamType::Double)
            {
                tok.next();
                let v = if p.ptype == ParamType::Integer {
                    self.int_value(p, &mut tok)?
                } else {
                    Value::Double(self.double(&mut tok)?)
                };
                extra.push((p, v));
                self.cur_marks.push(Mark {
                    line: iline - 1,
                    nopened: 0,
                });
                continue;
            }
            let ncols = cols.len();
            for ic in 0..ncols {
                let width = self.row_width(cols[ic], &cols, &data, nrow)?;
                self.read_cell(
                    bdef,
                    cols[ic],
                    &mut data[ic],
                    &mut tok,
                    ic + 1 == ncols,
                    width,
                )?;
            }
            nrow += 1;
        }
        Ok(Table {
            nrow,
            columns: cols.into_iter().zip(data).collect(),
        })
    }

    fn read_cell(
        &self,
        bdef: &BlockDef,
        p: &ParamDef,
        col: &mut Column,
        tok: &mut Tokens,
        last: bool,
        width: Option<usize>,
    ) -> Result<()> {
        let missing_ok = !p.required && (last || p.tag == "BOUNDNAME");
        match col {
            Column::CellId(v) => {
                let g = self.grid_for(p)?;
                // a row holds one cell id, or NUMALPHAJ of them (GNC CELLIDSJ)
                let count = match p.shape.first() {
                    Some(&"NUMALPHAJ") => self.dim("NUMALPHAJ")?,
                    _ => 1,
                };
                for _ in 0..count {
                    if tok.clone().next_upper() == "NONE" {
                        tok.next();
                        v.push(None);
                        continue;
                    }
                    let ids: Vec<i32> = (0..g.ncelldim())
                        .map(|_| self.int(tok))
                        .collect::<Result<_>>()?;
                    // a zero cell id means none, e.g. an SFR reach not
                    // connected to the aquifer or a contributing GNC cell
                    // left unused
                    if ids.iter().all(|&x| x == 0) {
                        v.push(None);
                        continue;
                    }
                    let id = g
                        .cellid(&ids)
                        .ok_or_else(|| self.rd.error(format!("invalid cell id {ids:?}")))?;
                    v.push(Some(id));
                }
            }
            Column::Int(v) => {
                if p.ptype == ParamType::Keyword {
                    let present = tok.clone().next_upper() == p.tag;
                    if present {
                        tok.next();
                    }
                    v.push(present as i32);
                } else {
                    v.push(self.int(tok)?);
                }
            }
            Column::Index(v) => v.push(to_index(self.int(tok)?)),
            Column::SignedIndex(v) => v.push(to_signed(self.int(tok)?)),
            Column::IntRagged(_) | Column::IndexRagged(_) | Column::SignedIndexRagged(_) => {
                let n = width;
                let mut vals = Vec::new();
                for _ in 0..n.unwrap_or(usize::MAX) {
                    match tok.clone().next().and_then(parse_int) {
                        Some(x) => {
                            tok.next();
                            vals.push(x);
                        }
                        None if n.is_none() => break,
                        None => {
                            return Err(self.rd.error(format!(
                                "expected {} values for {}",
                                n.unwrap(),
                                p.tag
                            )));
                        }
                    }
                }
                match col {
                    Column::IntRagged(v) => v.push(vals),
                    Column::IndexRagged(v) => v.push(vals.into_iter().map(to_index).collect()),
                    Column::SignedIndexRagged(v) => {
                        v.push(vals.into_iter().map(to_signed).collect())
                    }
                    _ => unreachable!(),
                }
            }
            Column::Double(v) => {
                if missing_ok && tok.is_empty() {
                    v.push(DNODATA);
                } else {
                    v.push(self.double(tok)?);
                }
            }
            Column::TsDouble(v) => {
                if missing_ok && tok.is_empty() {
                    v.push(TsDouble::Value(DNODATA));
                } else {
                    v.push(match self.ts_double(p, tok)? {
                        Value::TsDouble(t) => t,
                        Value::Double(d) => TsDouble::Value(d),
                        _ => unreachable!(),
                    });
                }
            }
            Column::DoubleN { width, data } => {
                for _ in 0..*width {
                    data.push(self.double(tok)?);
                }
            }
            Column::TsDoubleN { width, data } => {
                for _ in 0..*width {
                    data.push(match self.ts_double(p, tok)? {
                        Value::TsDouble(t) => t,
                        Value::Double(d) => TsDouble::Value(d),
                        _ => unreachable!(),
                    });
                }
            }
            Column::Str(v) => {
                if last && !p.shape.is_empty() {
                    v.push(tok.rest().to_string());
                    while tok.next().is_some() {}
                } else {
                    v.push(tok.next().map(|s| Self::case(p, s)).unwrap_or_default());
                }
            }
            Column::Setting(v) => {
                let ParamType::Keystring(alts) = p.ptype else {
                    unreachable!()
                };
                let Value::Record(mut r) = self.read_setting(bdef.name, alts, tok)? else {
                    unreachable!()
                };
                let (sp, Value::Record(values)) = r.remove(0) else {
                    unreachable!()
                };
                v.push(Setting {
                    tag: sp.tag,
                    values,
                });
            }
        }
        Ok(())
    }

    /// Read a list from a binary OPEN/CLOSE file: per row, 4-byte integers
    /// and 8-byte doubles in column order, to the end of the file.
    fn read_binary_table(&self, agg: &'static ParamDef, fname: &str) -> Result<Table> {
        let cols = self.columns(agg.block, agg)?;
        let mut data: Vec<Column> = cols
            .iter()
            .map(|p| self.empty_column(p))
            .collect::<Result<_>>()?;
        let path = self.rd.resolve(fname);
        let bytes =
            fs::read(&path).map_err(|e| crate::utilities::idm::error::Error::io(&path, e))?;
        let mut pos = 0;
        let i4 = |pos: &mut usize| -> Option<i32> {
            let b = bytes.get(*pos..*pos + 4)?;
            *pos += 4;
            Some(i32::from_le_bytes(b.try_into().unwrap()))
        };
        let f8 = |pos: &mut usize| -> Option<f64> {
            let b = bytes.get(*pos..*pos + 8)?;
            *pos += 8;
            Some(f64::from_le_bytes(b.try_into().unwrap()))
        };
        let mut nrow = 0;
        let short = || self.rd.error(format!("{fname}: incomplete binary row"));
        while pos < bytes.len() {
            for (p, col) in cols.iter().zip(data.iter_mut()) {
                match col {
                    Column::CellId(v) => {
                        let g = self.grid_for(p)?;
                        let ids: Vec<i32> = (0..g.ncelldim())
                            .map(|_| i4(&mut pos))
                            .collect::<Option<_>>()
                            .ok_or_else(short)?;
                        v.push(g.cellid(&ids));
                    }
                    Column::Int(v) => v.push(i4(&mut pos).ok_or_else(short)?),
                    Column::Index(v) => v.push(to_index(i4(&mut pos).ok_or_else(short)?)),
                    Column::Double(v) => v.push(f8(&mut pos).ok_or_else(short)?),
                    Column::TsDouble(v) => v.push(TsDouble::Value(f8(&mut pos).ok_or_else(short)?)),
                    Column::DoubleN { width, data } => {
                        for _ in 0..*width {
                            data.push(f8(&mut pos).ok_or_else(short)?);
                        }
                    }
                    _ => {
                        return Err(self
                            .rd
                            .error(format!("{}: column not allowed in binary list", p.tag)));
                    }
                }
            }
            nrow += 1;
        }
        Ok(Table {
            nrow,
            columns: cols.into_iter().zip(data).collect(),
        })
    }

    /// Number of values in a per-row integer column, or None to read to the
    /// end of the line.
    fn row_width(
        &self,
        p: &ParamDef,
        cols: &[&'static ParamDef],
        data: &[Column],
        row: usize,
    ) -> Result<Option<usize>> {
        if !matches!(p.ptype, ParamType::IntegerArray(_)) || p.index == IndexKind::CellId {
            return Ok(None);
        }
        let Some(name) = p.shape.first() else {
            return Ok(Some(1));
        };
        if *name == ":" {
            return Ok(None);
        }
        // a column read earlier in this row, e.g. NCVERT for ICVERT
        if let Some(j) = cols.iter().position(|c| c.tag == *name) {
            return match &data[j] {
                Column::Int(v) => Ok(Some(v.get(row).copied().unwrap_or(0).max(0) as usize)),
                _ => Err(self.rd.error(format!("{name} is not an integer column"))),
            };
        }
        Ok(Some(self.dim(name)?))
    }
}
