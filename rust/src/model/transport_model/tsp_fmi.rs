//! Flow model terms of the transport model (tsp-fmi.f90).

pub mod ffi;

use crate::utilities::constants::{DHDRY, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// The flow model results; `ia` and `ja` are 1-based.
pub struct Fmi<'a> {
    pub nodes: usize,
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub gwfflowja: &'a [f64],
    pub gwfhead: &'a [f64],
    pub gwfsat: &'a [f64],
    pub eqnsclfac: f64,
}

impl Fmi<'_> {
    /// Diagonal correction for the flow model residual (fmi_fc); returns
    /// the number of additions.
    pub fn fc(&self, ipos: &mut [i32], value: &mut [f64]) -> usize {
        for n in 0..self.nodes {
            let idiag = self.ia[n];
            ipos[n] = idiag;
            value[n] = -self.gwfflowja[idiag as usize - 1] * self.eqnsclfac;
        }
        self.nodes
    }

    /// Flow correction rate of each cell, added to the diagonal of
    /// `flowja` (fmi_cq).
    pub fn cq(&self, ibound: &[i32], cnew: &[f64], flowcorrect: &mut [f64], flowja: &mut [f64]) {
        for n in 0..self.nodes {
            let idiag = self.ia[n] as usize - 1;
            let mut rate = DZERO;
            if ibound[n] > 0 {
                rate = -self.gwfflowja[idiag] * cnew[n] * self.eqnsclfac;
            }
            flowcorrect[n] = rate;
            flowja[idiag] += rate;
        }
    }

    /// Deactivate cells that went dry and reactivate cells that rewet
    /// with the flow-weighted concentration of their inflows
    /// (set_active_status). The dried cells are listed in `dry` and the
    /// rewet cells in `rewet` (1-based); returns the two counts.
    pub fn set_active_status(
        &self,
        ibound: &mut [i32],
        ibdgwfsat0: &mut [i32],
        cnew: &mut [f64],
        dry: &mut [i32],
        rewet: &mut [i32],
    ) -> (usize, usize) {
        let mut ndry = 0;
        for n in 0..self.nodes {
            ibdgwfsat0[n] = if self.gwfsat[n] > DZERO { 1 } else { 0 };
            if ibound[n] > 0 && self.gwfhead[n] == DHDRY {
                ibound[n] = 0;
                cnew[n] = DHDRY;
                dry[ndry] = n as i32 + 1;
                ndry += 1;
            }
        }
        let mut nrewet = 0;
        for n in 0..self.nodes {
            if cnew[n] == DHDRY && self.gwfhead[n] != DHDRY {
                let mut crewet = DZERO;
                let mut tflow = DZERO;
                let ia0 = self.ia[n] as usize;
                let ia1 = self.ia[n + 1] as usize - 1;
                for ipos in ia0..ia1 {
                    let m = self.ja[ipos] as usize - 1;
                    let flownm = self.gwfflowja[ipos];
                    // inflows from cells that are not inactive
                    if flownm > DZERO && ibound[m] != 0 {
                        crewet += cnew[m] * flownm;
                        tflow += flownm;
                    }
                }
                let ok = tflow > DZERO;
                if ok {
                    crewet = guarded_div(crewet, tflow, ok);
                } else {
                    crewet = DZERO;
                }
                ibound[n] = 1;
                cnew[n] = crewet;
                rewet[nrewet] = n as i32 + 1;
                nrewet += 1;
            }
        }
        (ndry, nrewet)
    }
}
