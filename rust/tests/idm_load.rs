//! Loading small input files with the generated definitions.

use std::fs;
use std::path::PathBuf;

use mf6core_rs::utilities::idm::definition;
use mf6core_rs::utilities::idm::input_value::*;
use mf6core_rs::utilities::idm::mf6blockfile::load_mf6_file::{
    DisKind, LoadContext, ModelGrid, load_file,
};

fn write(name: &str, files: &[(&str, &str)]) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("mf6-idm-{name}-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    for (f, text) in files {
        fs::write(dir.join(f), text).unwrap();
    }
    dir
}

fn array(v: Option<&Value>) -> (Vec<usize>, Vec<f64>) {
    match v {
        Some(Value::DoubleArray(a)) => (a.shape.clone(), a.data.clone()),
        other => panic!("not a double array: {other:?}"),
    }
}

#[test]
fn dis_arrays() {
    let dis = "\
# comment
BEGIN options
  LENGTH_UNITS meters
END options
BEGIN dimensions
  NLAY 2
  NROW 2
  NCOL 3
END dimensions
BEGIN griddata
  delr
    CONSTANT 10.0
  delc
    INTERNAL FACTOR 2.0
    1.0 1.5d0
  top
    INTERNAL
    3*5.0 extra values are ignored
    1 2 3
  botm LAYERED
    CONSTANT -1.0
    OPEN/CLOSE botm2.txt FACTOR 0.5
  idomain
    INTERNAL
    1 1 1 1 1 1
    0 1 1 1 1 /
END griddata
";
    let dir = write(
        "dis",
        &[("model.dis", dis), ("botm2.txt", "-4 -4 -4\n-6 -6 -6\n")],
    );
    let def = definition("GWF", "DIS").unwrap();
    let c = load_file(
        def,
        &dir.join("model.dis"),
        &dir,
        "DIS",
        LoadContext::default(),
    )
    .unwrap();
    assert_eq!(
        c.get("OPTIONS", "LENGTH_UNITS"),
        Some(&Value::Str("METERS".into()))
    );
    assert_eq!(array(c.get("GRIDDATA", "DELR")), (vec![3], vec![10.0; 3]));
    assert_eq!(array(c.get("GRIDDATA", "DELC")), (vec![2], vec![2.0, 3.0]));
    // one row per line for a 2D array
    assert_eq!(
        array(c.get("GRIDDATA", "TOP")),
        (vec![3, 2], vec![5.0, 5.0, 5.0, 1.0, 2.0, 3.0])
    );
    let (shape, botm) = array(c.get("GRIDDATA", "BOTM"));
    assert_eq!(shape, vec![3, 2, 2]);
    assert_eq!(
        botm,
        vec![
            -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -2.0, -2.0, -2.0, -3.0, -3.0, -3.0
        ]
    );
    // a slash ends the record and leaves the rest unchanged
    match c.get("GRIDDATA", "IDOMAIN") {
        Some(Value::IntArray(a)) => assert_eq!(a.data, vec![1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0]),
        other => panic!("{other:?}"),
    }
}

#[test]
fn chd_list_is_zero_based() {
    let chd = "\
BEGIN options
  AUXILIARY conc temp
  BOUNDNAMES
  TS6 FILEIN heads.ts
END options
BEGIN dimensions
  MAXBOUND 2
END dimensions
BEGIN period 2
  1 1 1  10.0  0.5 1.0  west
  2 3 4  rising  0.0 2.0
END period
";
    let ts = "BEGIN attributes\n  NAMES rising\n  METHODS linear\nEND attributes\nBEGIN timeseries\n  0.0 1.0\nEND timeseries\n";
    let dir = write("chd", &[("model.chd", chd), ("heads.ts", ts)]);
    let def = definition("GWF", "CHD").unwrap();
    let grid = ModelGrid {
        kind: DisKind::Dis,
        shape: vec![2, 3, 4],
    };
    let ctx = LoadContext {
        grid: Some(&grid),
        grid_b: None,
        nper: Some(3),
    };
    let c = load_file(def, &dir.join("model.chd"), &dir, "CHD-1", ctx).unwrap();
    assert_eq!(
        c.get("OPTIONS", "TS6_FILENAME"),
        Some(&Value::Strings(vec!["heads.ts".into()]))
    );
    let p = c.periods().next().unwrap();
    assert_eq!(p.index, Some(1));
    let Some(Value::Table(t)) = p.get("STRESS_PERIOD_DATA") else {
        panic!()
    };
    assert_eq!(t.nrow, 2);
    assert_eq!(
        t.column("CELLID"),
        Some(&Column::CellId(vec![
            Some(CellId::Dis {
                layer: 0,
                row: 0,
                col: 0
            }),
            Some(CellId::Dis {
                layer: 1,
                row: 2,
                col: 3
            }),
        ]))
    );
    assert_eq!(
        t.column("HEAD"),
        Some(&Column::TsDouble(vec![
            TsDouble::Value(10.0),
            TsDouble::Series("RISING".into())
        ]))
    );
    assert_eq!(
        t.column("BOUNDNAME"),
        Some(&Column::Str(vec!["WEST".into(), String::new()]))
    );
}

#[test]
fn maw_settings_and_indices() {
    let maw = "\
BEGIN dimensions
  NMAWWELLS 1
END dimensions
BEGIN packagedata
  1 0.1 -10.0 5.0 THIEM 1
END packagedata
BEGIN connectiondata
  1 1 1 1 1 0.0 -10.0 1.0 0.1
END connectiondata
BEGIN period 1
  1 STATUS INACTIVE
  1 RATE -1.5
  1 FLOWING_WELL 1.0 2.0 0.1
END period
";
    let dir = write("maw", &[("model.maw", maw)]);
    let def = definition("GWF", "MAW").unwrap();
    let grid = ModelGrid {
        kind: DisKind::Dis,
        shape: vec![1, 1, 1],
    };
    let ctx = LoadContext {
        grid: Some(&grid),
        grid_b: None,
        nper: Some(1),
    };
    let c = load_file(def, &dir.join("model.maw"), &dir, "MAW-1", ctx).unwrap();
    let Some(Value::Table(t)) = c.get("PACKAGEDATA", "PACKAGEDATA") else {
        panic!()
    };
    assert_eq!(t.column("IFNO"), Some(&Column::Index(vec![Some(0)])));
    let Some(Value::Table(t)) = c.get("CONNECTIONDATA", "CONNECTIONDATA") else {
        panic!()
    };
    assert_eq!(t.column("ICON"), Some(&Column::Index(vec![Some(0)])));
    let Some(Value::Table(t)) = c.periods().next().unwrap().get("PERIODDATA") else {
        panic!()
    };
    let Some(Column::Setting(s)) = t.column("MAWSETTING") else {
        panic!()
    };
    assert_eq!(s.len(), 3);
    assert_eq!(s[0].tag, "STATUS");
    assert_eq!(s[0].values[0].1, Value::Str("INACTIVE".into()));
    assert_eq!(s[1].values[0].1, Value::Double(-1.5));
    assert_eq!(s[2].tag, "FLOWING_WELLRECORD");
}

#[test]
fn errors_name_the_line() {
    let dir = write(
        "err",
        &[(
            "bad.chd",
            "BEGIN dimensions\n  MAXBOUND x\nEND dimensions\n",
        )],
    );
    let def = definition("GWF", "CHD").unwrap();
    let e = load_file(
        def,
        &dir.join("bad.chd"),
        &dir,
        "CHD-1",
        LoadContext::default(),
    )
    .unwrap_err();
    assert!(e.to_string().contains("bad.chd:2"), "{e}");
}

#[test]
fn referenced_files_are_children() {
    let wel = "\
BEGIN options
  TS6 FILEIN rates.ts
  OBS6 FILEIN wel.obs
END options
BEGIN dimensions
  MAXBOUND 1
END dimensions
BEGIN period 1
  1 1 1 pumping
END period
";
    // the time-series reader accepts NAME for NAMES
    let ts = "\
BEGIN attributes
  NAME pumping
  METHOD linear
END attributes
BEGIN timeseries
  0.0 -1.0
  10.0 -2.5
END timeseries
";
    let obs = "\
BEGIN continuous FILEOUT wel.csv
  q1 wel 1
END continuous
";
    let dir = write(
        "children",
        &[("m.wel", wel), ("rates.ts", ts), ("wel.obs", obs)],
    );
    let def = definition("GWF", "WEL").unwrap();
    let grid = ModelGrid {
        kind: DisKind::Dis,
        shape: vec![1, 1, 1],
    };
    let ctx = LoadContext {
        grid: Some(&grid),
        grid_b: None,
        nper: Some(1),
    };
    let c = load_file(def, &dir.join("m.wel"), &dir, "WEL-1", ctx).unwrap();
    assert_eq!(c.children.len(), 2);
    let ts = &c.children[0];
    assert_eq!(ts.def.subcomponent, "TS");
    let Some(Value::Table(t)) = ts.get("TIMESERIES", "TIMESERIES") else {
        panic!()
    };
    assert_eq!(t.column("TS_TIME"), Some(&Column::Double(vec![0.0, 10.0])));
    assert_eq!(
        t.column("TS_ARRAY"),
        Some(&Column::DoubleN {
            width: 1,
            data: vec![-1.0, -2.5]
        })
    );
    let obs = &c.children[1];
    assert_eq!(obs.def.subcomponent, "OBS");
    assert_eq!(obs.blocks[0].header.as_deref(), Some("FILEOUT wel.csv"));
}

#[test]
fn input_after_the_last_block_is_ignored() {
    // the Fortran stops after the last block it defines
    let tdis = "\
BEGIN dimensions
  NPER 1
END dimensions
BEGIN perioddata
  1.0 1 1.0
END perioddata
  1.0 1 1.0 extra rows
END perioddata
";
    let dir = write("trailing", &[("sim.tdis", tdis)]);
    let def = definition("SIM", "TDIS").unwrap();
    let c = load_file(
        def,
        &dir.join("sim.tdis"),
        &dir,
        "TDIS",
        LoadContext::default(),
    )
    .unwrap();
    let Some(Value::Table(t)) = c.get("PERIODDATA", "PERIODDATA") else {
        panic!()
    };
    assert_eq!(t.nrow, 1);
}

#[test]
fn tas_time_blocks_hold_one_array() {
    let tas = "\
BEGIN attributes
  NAME rcharray
  METHOD linear
END attributes
BEGIN time 0.0
  CONSTANT 0.001
END time
BEGIN time 10.0
  INTERNAL
  1.0 2.0 3.0 4.0
END time
";
    let dir = write("tas", &[("r.tas", tas)]);
    let def = definition("UTL", "TAS").unwrap();
    let grid = ModelGrid {
        kind: DisKind::Dis,
        shape: vec![3, 2, 2],
    };
    let ctx = LoadContext {
        grid: Some(&grid),
        grid_b: None,
        nper: Some(1),
    };
    let c = load_file(def, &dir.join("r.tas"), &dir, "TAS", ctx).unwrap();
    let times: Vec<&BlockData> = c.blocks.iter().filter(|b| b.name == "TIME").collect();
    assert_eq!(times.len(), 2);
    assert_eq!(times[1].header.as_deref(), Some("10.0"));
    let Some(Value::DoubleArray(a)) = times[1].values.first().map(|(_, v)| v) else {
        panic!()
    };
    assert_eq!(a.data, vec![1.0, 2.0, 3.0, 4.0]);
}
