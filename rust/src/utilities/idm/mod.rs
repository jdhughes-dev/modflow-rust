//! MODFLOW 6 input data model (modflow6/src/Utilities/Idm).
//!
//! Definitions are generated from the DFN files into `crate::idm`. Input files are 1-based;
//! indices are stored 0-based once read.

pub mod error;
pub mod idm_load;
pub mod input_definition;
pub mod input_value;
pub mod json;
pub mod mf6blockfile;
pub mod typed_convert;

use input_definition::ComponentDef;

/// Find a component definition, e.g. ("GWF", "CHD").
pub fn definition(component: &str, subcomponent: &str) -> Option<&'static ComponentDef> {
    crate::idm::ALL.iter().copied().find(|d| {
        d.component.eq_ignore_ascii_case(component)
            && d.subcomponent.eq_ignore_ascii_case(subcomponent)
    })
}
