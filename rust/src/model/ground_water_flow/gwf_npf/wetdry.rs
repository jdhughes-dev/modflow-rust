//! Wetting and drying of convertible cells (sgwf_npf_wetdry, rewet_check).
//!
//! The cells that are wetted and dried are returned, in order, for the
//! Fortran to report.

use crate::utilities::constants::{C3D_VERTICAL, DZERO};

/// Cell status of a cell wetted in this iteration, until drying is done.
pub const IBOUND_REWET: i32 = 30000;

/// What happened to a cell: dried (1) or wetted (2), as the codes of
/// sgwf_npf_wdmsg.
pub const WD_DRY: i32 = 1;
pub const WD_WET: i32 = 2;

/// A problem that ends the simulation: a cell bottom above its top, or a
/// constant-head cell that went dry.
pub const WD_NEGATIVE_THICKNESS: i32 = 1;
pub const WD_CHD_DRY: i32 = 2;

/// Wetting options and the cells and connections of the model. Index
/// arrays are 1-based.
pub struct WetDry<'a> {
    pub irewet: i32,
    pub iwetit: i32,
    pub ihdwet: i32,
    pub wetfct: f64,
    pub hdry: f64,
    /// wetting threshold and direction of each cell, empty without wetting
    pub wetdry: &'a [f64],
    pub icelltype: &'a [i32],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub jas: &'a [i32],
    pub ihc: &'a [i32],
}

/// The problem that stopped the drying, with the cell (1-based) and its
/// top, bottom, and wetted thickness.
#[repr(C)]
#[derive(Debug, Default, PartialEq)]
pub struct WetDryError {
    pub code: i32,
    pub node: i32,
    pub ttop: f64,
    pub bbot: f64,
    pub thick: f64,
}

impl WetDry<'_> {
    /// Head of dry cell `node` (0-based) rewetted by a neighbor with head
    /// hm and status ibdm across a connection of type ihc, or none
    /// (rewet_check).
    pub fn rewet(
        &self,
        kiter: i32,
        node: usize,
        ibd: i32,
        hm: f64,
        ibdm: i32,
        ihc: i32,
    ) -> Option<f64> {
        if self.irewet <= 0 || kiter % self.iwetit != 0 {
            return None;
        }
        let wd = self.wetdry[node];
        if ibd != 0 || wd == DZERO {
            return None;
        }
        let bbot = self.bot[node];
        let awd = wd.abs();
        let turnon = bbot + awd;
        // the cell below always, horizontal neighbors when wd is positive
        let wets = (ihc == C3D_VERTICAL || wd > DZERO) && ibdm > 0 && hm >= turnon;
        if !wets {
            return None;
        }
        if self.ihdwet == 0 {
            Some(bbot + self.wetfct * (hm - bbot))
        } else {
            Some(bbot + self.wetfct * awd)
        }
    }

    /// Wet dry cells next to cells with heads above their wetting
    /// threshold, then dry convertible cells with heads below their bottom
    /// (sgwf_npf_wetdry). Each change is written to `events` as its code
    /// and cell (1-based); the number of events is returned, with the
    /// problem that stopped the drying, if any.
    pub fn wetdry(
        &self,
        kiter: i32,
        ibound: &mut [i32],
        hnew: &mut [f64],
        events: &mut [[i32; 2]],
    ) -> (usize, Option<WetDryError>) {
        let nodes = ibound.len();
        let mut nev = 0;
        for n in 0..nodes {
            for ii in self.ia[n] as usize..(self.ia[n + 1] - 1) as usize {
                let m = self.ja[ii] as usize - 1;
                let ihc = self.ihc[self.jas[ii] as usize - 1];
                if let Some(h) = self.rewet(kiter, n, ibound[n], hnew[m], ibound[m], ihc) {
                    hnew[n] = h;
                    ibound[n] = IBOUND_REWET;
                    events[nev] = [WD_WET, n as i32 + 1];
                    nev += 1;
                }
            }
        }
        for n in 0..nodes {
            if ibound[n] == 0 || self.icelltype[n] == 0 {
                continue;
            }
            let bbot = self.bot[n];
            let mut ttop = self.top[n];
            if bbot > ttop {
                let e = WetDryError {
                    code: WD_NEGATIVE_THICKNESS,
                    node: n as i32 + 1,
                    ttop,
                    bbot,
                    thick: DZERO,
                };
                return (nev, Some(e));
            }
            if hnew[n] < ttop {
                ttop = hnew[n];
            }
            let thick = ttop - bbot;
            if thick <= DZERO {
                events[nev] = [WD_DRY, n as i32 + 1];
                nev += 1;
                hnew[n] = self.hdry;
                if ibound[n] < 0 {
                    let e = WetDryError {
                        code: WD_CHD_DRY,
                        node: n as i32 + 1,
                        ttop,
                        bbot,
                        thick,
                    };
                    return (nev, Some(e));
                }
                ibound[n] = 0;
            }
        }
        for ib in ibound.iter_mut() {
            if *ib == IBOUND_REWET {
                *ib = 1;
            }
        }
        (nev, None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dry_cells_wet_from_below_and_wet_cells_dry() {
        // two cells stacked: the upper one is dry and wets from the lower
        // one; a third, unconnected cell goes dry
        let w = WetDry {
            irewet: 1,
            iwetit: 1,
            ihdwet: 0,
            wetfct: 0.5,
            hdry: -1.0e30,
            wetdry: &[-1.0, 0.0, 0.0],
            icelltype: &[1, 1, 1],
            top: &[20.0, 10.0, 10.0],
            bot: &[10.0, 0.0, 0.0],
            ia: &[1, 3, 5, 6],
            ja: &[1, 2, 2, 1, 3],
            jas: &[1, 2, 1, 2, 3],
            ihc: &[0, 0, 0],
        };
        let mut ibound = [0, 1, 1];
        let mut hnew = [-1.0e30, 14.0, -1.0];
        let mut events = [[0; 2]; 6];
        let (nev, err) = w.wetdry(1, &mut ibound, &mut hnew, &mut events);
        assert_eq!(err, None);
        assert_eq!(&events[..nev], &[[WD_WET, 1], [WD_DRY, 3]]);
        assert_eq!(ibound, [1, 1, 0]);
        assert_eq!(hnew, [10.0 + 0.5 * 4.0, 14.0, -1.0e30]);
    }
}
