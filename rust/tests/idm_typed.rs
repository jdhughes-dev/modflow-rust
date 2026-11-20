//! Converting loaded input to the generated typed structs.

use std::fs;
use std::path::PathBuf;

use mf6core_rs::idm::typed::gwf_chd::GwfChd;
use mf6core_rs::idm::typed::gwf_maw::{GwfMaw, GwfMawMawsetting};
use mf6core_rs::idm::typed::gwf_oc::{GwfOc, GwfOcOcsetting};
use mf6core_rs::utilities::idm::definition;
use mf6core_rs::utilities::idm::input_value::*;
use mf6core_rs::utilities::idm::mf6blockfile::load_mf6_file::{
    DisKind, LoadContext, ModelGrid, load_file,
};

fn write(name: &str, files: &[(&str, &str)]) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("mf6-typed-{name}-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    for (f, text) in files {
        fs::write(dir.join(f), text).unwrap();
    }
    dir
}

#[test]
fn chd() {
    let chd = "\
BEGIN options
  AUXILIARY conc
  BOUNDNAMES
  SAVE_FLOWS
END options
BEGIN dimensions
  MAXBOUND 1
END dimensions
BEGIN period 3
  1 2 3 10.5 0.1 east
END period
";
    let dir = write("chd", &[("m.chd", chd)]);
    let grid = ModelGrid {
        kind: DisKind::Dis,
        shape: vec![1, 2, 3],
    };
    let ctx = LoadContext {
        grid: Some(&grid),
        grid_b: None,
        nper: Some(3),
    };
    let c = load_file(
        definition("GWF", "CHD").unwrap(),
        &dir.join("m.chd"),
        &dir,
        "CHD-1",
        ctx,
    )
    .unwrap();
    let t = GwfChd::from_input(&c).unwrap();
    assert_eq!(t.options.auxiliary, vec!["CONC".to_string()]);
    assert!(t.options.boundnames && t.options.save_flows && !t.options.print_input);
    assert_eq!(t.dimensions.maxbound, Some(1));
    assert_eq!(t.period.len(), 1);
    assert_eq!(t.period[0].index, Some(2));
    let spd = &t.period[0].data.stress_period_data;
    assert_eq!(
        spd.cellid,
        vec![Some(CellId::Dis {
            layer: 0,
            row: 1,
            col: 2
        })]
    );
    assert_eq!(spd.head, vec![TsDouble::Value(10.5)]);
    assert_eq!(spd.aux, vec![vec![TsDouble::Value(0.1)]]);
    assert_eq!(spd.boundname, vec!["EAST".to_string()]);
}

#[test]
fn maw_settings_are_enums() {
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
    let dir = write("maw", &[("m.maw", maw)]);
    let grid = ModelGrid {
        kind: DisKind::Dis,
        shape: vec![1, 1, 1],
    };
    let ctx = LoadContext {
        grid: Some(&grid),
        grid_b: None,
        nper: Some(1),
    };
    let c = load_file(
        definition("GWF", "MAW").unwrap(),
        &dir.join("m.maw"),
        &dir,
        "MAW-1",
        ctx,
    )
    .unwrap();
    let t = GwfMaw::from_input(&c).unwrap();
    assert_eq!(t.packagedata.packagedata.ifno, vec![Some(0)]);
    let pd = &t.period[0].data.perioddata;
    assert_eq!(pd.ifno, vec![Some(0); 3]);
    assert_eq!(
        pd.mawsetting[0],
        GwfMawMawsetting::Status("INACTIVE".into())
    );
    assert_eq!(
        pd.mawsetting[1],
        GwfMawMawsetting::Rate(TsDouble::Value(-1.5))
    );
    let GwfMawMawsetting::FlowingWellrecord(r) = &pd.mawsetting[2] else {
        panic!()
    };
    assert!(r.flowing_well);
    assert_eq!(
        (r.fwelev, r.fwcond, r.fwrlen),
        (Some(1.0), Some(2.0), Some(0.1))
    );
}

#[test]
fn oc_records_repeat_per_period() {
    let oc = "\
BEGIN options
  HEAD FILEOUT m.hds
END options
BEGIN period 1
  SAVE HEAD ALL
  PRINT BUDGET STEPS 1 3
END period
";
    let dir = write("oc", &[("m.oc", oc)]);
    let c = load_file(
        definition("GWF", "OC").unwrap(),
        &dir.join("m.oc"),
        &dir,
        "OC",
        LoadContext::default(),
    )
    .unwrap();
    let t = GwfOc::from_input(&c).unwrap();
    assert_eq!(t.options.headfile, Some("m.hds".to_string()));
    let p = &t.period[0].data;
    assert_eq!(p.saverecord.len(), 1);
    assert_eq!(p.saverecord[0].rtype, Some("HEAD".to_string()));
    assert_eq!(p.saverecord[0].ocsetting, Some(GwfOcOcsetting::All));
    assert_eq!(
        p.printrecord[0].ocsetting,
        Some(GwfOcOcsetting::Steps(vec![1, 3]))
    );
}
