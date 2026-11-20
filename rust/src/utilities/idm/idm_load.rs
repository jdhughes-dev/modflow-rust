//! Load a simulation: mfsim.nam, TDIS, solutions, models, and exchanges.

use std::path::{Path, PathBuf};

use crate::utilities::idm::definition;
use crate::utilities::idm::error::{Error, Result};
use crate::utilities::idm::input_value::{Column, ComponentInput, Value};
use crate::utilities::idm::mf6blockfile::load_mf6_file::{
    DisKind, LoadContext, ModelGrid, load_file,
};

/// Input for one model.
#[derive(Debug)]
pub struct Model {
    /// model type, e.g. GWF
    pub mtype: String,
    pub name: String,
    pub nam: ComponentInput,
    pub grid: ModelGrid,
    /// packages in name-file order, discretization included
    pub packages: Vec<ComponentInput>,
}

/// Input for a simulation.
#[derive(Debug)]
pub struct Simulation {
    pub dir: PathBuf,
    pub nam: ComponentInput,
    pub tdis: ComponentInput,
    pub models: Vec<Model>,
    pub exchanges: Vec<ComponentInput>,
    pub solutions: Vec<ComponentInput>,
}

fn input_error(path: &Path, msg: impl Into<String>) -> Error {
    Error::Input {
        location: path.display().to_string(),
        msg: msg.into(),
    }
}

/// Strings of a list column.
fn strs<'a>(c: Option<&'a ComponentInput>, block: &str, tag: &str) -> Vec<&'a str> {
    let Some(Value::Table(t)) = c
        .and_then(|c| c.block(block))
        .and_then(|b| b.values.first().map(|(_, v)| v))
    else {
        return Vec::new();
    };
    match t.column(tag) {
        Some(Column::Str(v)) => v.iter().map(String::as_str).collect(),
        _ => Vec::new(),
    }
}

/// Split a file type such as "GWF6-GWF6" or "DIS6" into its name.
fn ftype_name(ftype: &str) -> String {
    ftype.to_ascii_uppercase().replace(['6', '-'], "")
}

/// Definition suffix for array-based input: A for READASARRAYS, G for
/// READARRAYGRID.
pub(crate) fn array_variant(path: &Path) -> &'static str {
    let Ok(text) = std::fs::read_to_string(path) else {
        return "";
    };
    let mut in_options = false;
    for line in text
        .lines()
        .filter(|l| !crate::utilities::block_parser::is_comment(l))
    {
        let mut tok = crate::utilities::block_parser::Tokens::new(line);
        let w = tok.next_upper();
        match w.as_str() {
            "BEGIN" if tok.next_upper() == "OPTIONS" => in_options = true,
            "END" if in_options => return "",
            "READASARRAYS" if in_options => return "A",
            "READARRAYGRID" if in_options => return "G",
            _ => {}
        }
    }
    ""
}

/// Load the simulation in a directory.
pub fn load_simulation(dir: &Path) -> Result<Simulation> {
    let dir = dir.to_path_buf();
    let simnam = dir.join("mfsim.nam");
    let def = definition("SIM", "NAM").expect("sim-nam definition");
    let nam = load_file(def, &simnam, &dir, "SIM", LoadContext::default())?;

    let tdis_file = match nam.get("TIMING", "TDIS6") {
        Some(Value::Str(s)) => s.clone(),
        _ => return Err(input_error(&simnam, "TDIS6 not given")),
    };
    let tdis_def = definition("SIM", "TDIS").expect("sim-tdis definition");
    let tdis = load_file(
        tdis_def,
        &dir.join(&tdis_file),
        &dir,
        "TDIS",
        LoadContext::default(),
    )?;
    let nper = match tdis.get("DIMENSIONS", "NPER") {
        Some(Value::Int(n)) => *n as u32,
        _ => 1,
    };

    let mut models = Vec::new();
    let mtypes = strs(Some(&nam), "MODELS", "MTYPE");
    let mfnames = strs(Some(&nam), "MODELS", "MFNAME");
    let mnames = strs(Some(&nam), "MODELS", "MNAME");
    for ((mt, mf), mn) in mtypes.iter().zip(&mfnames).zip(&mnames) {
        models.push(load_model(&dir, &ftype_name(mt), mf, mn, nper)?);
    }

    let mut exchanges = Vec::new();
    let etypes = strs(Some(&nam), "EXCHANGES", "EXGTYPE");
    let efiles = strs(Some(&nam), "EXCHANGES", "EXGFILE");
    let ema = strs(Some(&nam), "EXCHANGES", "EXGMNAMEA");
    let emb = strs(Some(&nam), "EXCHANGES", "EXGMNAMEB");
    for (i, et) in etypes.iter().enumerate() {
        let sub = ftype_name(et);
        let def = definition("EXG", &sub)
            .ok_or_else(|| input_error(&simnam, format!("unknown exchange {et}")))?;
        let grid = |m: &str| {
            models
                .iter()
                .find(|x| x.name.eq_ignore_ascii_case(m))
                .map(|x| &x.grid)
        };
        let ctx = LoadContext {
            grid: grid(ema[i]),
            grid_b: grid(emb[i]),
            nper: Some(nper),
        };
        exchanges.push(load_file(
            def,
            &dir.join(efiles[i]),
            &dir,
            &format!("{sub}_{}", i + 1),
            ctx,
        )?);
    }

    let mut solutions = Vec::new();
    for b in nam.blocks.iter().filter(|b| b.name == "SOLUTIONGROUP") {
        let Some((_, Value::Table(t))) = b.values.first() else {
            continue;
        };
        let (Some(Column::Str(st)), Some(Column::Str(sf))) =
            (t.column("SLNTYPE"), t.column("SLNFNAME"))
        else {
            continue;
        };
        for (ty, f) in st.iter().zip(sf) {
            let sub = ftype_name(ty);
            let def = definition("SLN", &sub)
                .ok_or_else(|| input_error(&simnam, format!("unknown solution {ty}")))?;
            let ctx = LoadContext {
                nper: Some(nper),
                ..Default::default()
            };
            solutions.push(load_file(def, &dir.join(f), &dir, &sub, ctx)?);
        }
    }

    Ok(Simulation {
        dir,
        nam,
        tdis,
        models,
        exchanges,
        solutions,
    })
}

fn int(c: &ComponentInput, block: &str, tag: &str) -> usize {
    match c.get(block, tag) {
        Some(Value::Int(n)) => (*n).max(0) as usize,
        _ => 0,
    }
}

/// Grid shape from a discretization package.
fn grid_from(dis: &ComponentInput) -> Option<ModelGrid> {
    let d = |t: &str| int(dis, "DIMENSIONS", t);
    let (kind, shape) = match dis.def.subcomponent {
        "DIS" => (DisKind::Dis, vec![d("NLAY"), d("NROW"), d("NCOL")]),
        "DISV" => (DisKind::Disv, vec![d("NLAY"), d("NCPL")]),
        "DISU" => (DisKind::Disu, vec![d("NODES")]),
        "DIS2D" => (DisKind::Dis2d, vec![d("NROW"), d("NCOL")]),
        "DISV1D" => (DisKind::Disv1d, vec![d("NODES")]),
        "DISV2D" => (DisKind::Disv1d, vec![d("NODES")]),
        _ => return None,
    };
    Some(ModelGrid { kind, shape })
}

fn load_model(dir: &Path, mtype: &str, mfname: &str, mname: &str, nper: u32) -> Result<Model> {
    let path = dir.join(mfname);
    let def = definition(mtype, "NAM")
        .ok_or_else(|| input_error(&path, format!("unknown model type {mtype}")))?;
    let nam = load_file(def, &path, dir, mname, LoadContext::default())?;
    let ftypes = strs(Some(&nam), "PACKAGES", "FTYPE");
    let fnames = strs(Some(&nam), "PACKAGES", "FNAME");
    let pnames = strs(Some(&nam), "PACKAGES", "PNAME");

    // discretization first, for the grid shape
    let idis = ftypes
        .iter()
        .position(|f| ftype_name(f).starts_with("DIS"))
        .ok_or_else(|| input_error(&path, "no discretization package"))?;
    let dis_sub = ftype_name(ftypes[idis]);
    let dis_def = definition(mtype, &dis_sub)
        .ok_or_else(|| input_error(&path, format!("unknown package {dis_sub}")))?;
    let dis = load_file(
        dis_def,
        &dir.join(fnames[idis]),
        dir,
        &dis_sub,
        LoadContext::default(),
    )?;
    let grid = grid_from(&dis).ok_or_else(|| input_error(&path, "unsupported discretization"))?;

    let mut packages = Vec::new();
    let mut counts: Vec<(String, usize)> = Vec::new();
    for (i, (ft, f)) in ftypes.iter().zip(&fnames).enumerate() {
        let sub = ftype_name(ft) + array_variant(&dir.join(f));
        if i == idis {
            packages.push(dis.clone());
            continue;
        }
        let def = definition(mtype, &sub)
            .or_else(|| definition("UTL", &sub))
            .ok_or_else(|| input_error(&path, format!("unknown package {ft}")))?;
        let k = match counts.iter_mut().find(|(s, _)| *s == sub) {
            Some((_, n)) => {
                *n += 1;
                *n
            }
            None => {
                counts.push((sub.clone(), 1));
                1
            }
        };
        let pname = match pnames.get(i).filter(|s| !s.is_empty()) {
            Some(p) => p.to_string(),
            None if def.multi_package => format!("{sub}-{k}"),
            None => sub.clone(),
        };
        let ctx = LoadContext {
            grid: Some(&grid),
            grid_b: None,
            nper: Some(nper),
        };
        let pkg = load_file(def, &dir.join(f), dir, &pname, ctx)
            .map_err(|e| input_error(&dir.join(f), format!("{pname}: {e}")))?;
        packages.push(pkg);
    }
    Ok(Model {
        mtype: mtype.to_string(),
        name: mname.to_string(),
        nam,
        grid,
        packages,
    })
}
