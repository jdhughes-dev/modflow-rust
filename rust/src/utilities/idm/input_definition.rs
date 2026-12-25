//! Input definition types, populated from the DFN files.

/// Parameter value type.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ParamType {
    Keyword,
    Integer,
    Double,
    String,
    /// integer array with the given number of dimensions
    IntegerArray(u8),
    /// double array with the given number of dimensions
    DoubleArray(u8),
    /// fixed sequence of member tags
    Record(&'static [&'static str]),
    /// list of rows with the given member columns
    Recarray(&'static [&'static str]),
    /// one of the given member tags, chosen by keyword
    Keystring(&'static [&'static str]),
}

/// How an integer value is converted from 1-based input.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum IndexKind {
    /// not an index; stored as read
    None,
    /// 1-based index; 0 in the file means none
    Index,
    /// 1-based index whose sign carries meaning
    SignedIndex,
    /// cell identifier, ncelldim values wide
    CellId,
}

/// Parameter definition.
#[derive(Debug)]
pub struct ParamDef {
    pub block: &'static str,
    pub tag: &'static str,
    /// variable name in the MODFLOW 6 memory manager
    pub mf6var: &'static str,
    pub ptype: ParamType,
    /// dimension names, fastest varying first
    pub shape: &'static [&'static str],
    pub index: IndexKind,
    pub required: bool,
    pub in_record: bool,
    /// value is preceded by its tag
    pub tagged: bool,
    pub preserve_case: bool,
    pub layered: bool,
    pub timeseries: bool,
    pub developmode: bool,
    /// mf6var appears in more than one block
    pub block_qualified: bool,
    pub netcdf: bool,
    pub default: Option<&'static str>,
}

/// Block definition.
#[derive(Debug)]
pub struct BlockDef {
    pub name: &'static str,
    pub required: bool,
    /// holds a single recarray or keystring
    pub aggregate: bool,
    /// header carries a value, e.g. BEGIN PERIOD 1
    pub block_variable: bool,
    /// the param a repeated block's header holds, e.g. OUTPUT in BEGIN
    /// CONTINUOUS FILEOUT name; empty for a numbered or single block
    pub block_variable_tag: &'static str,
}

/// Component (simulation, model, or package) definition.
#[derive(Debug)]
pub struct ComponentDef {
    pub component: &'static str,
    pub subcomponent: &'static str,
    pub multi_package: bool,
    pub advanced: bool,
    /// read by the Fortran input data model, so block requirements apply
    pub idm: bool,
    pub subpackages: &'static [&'static str],
    pub blocks: &'static [BlockDef],
    pub params: &'static [ParamDef],
    pub aggregates: &'static [ParamDef],
}

impl ComponentDef {
    /// Find a non-aggregate parameter by block and tag.
    pub fn param(&self, block: &str, tag: &str) -> Option<&'static ParamDef> {
        self.params
            .iter()
            .find(|p| p.block.eq_ignore_ascii_case(block) && p.tag.eq_ignore_ascii_case(tag))
    }

    /// Find the aggregate parameter of a block.
    pub fn aggregate(&self, block: &str) -> Option<&'static ParamDef> {
        self.aggregates
            .iter()
            .find(|p| p.block.eq_ignore_ascii_case(block))
    }

    /// Find a block by name.
    pub fn block(&self, name: &str) -> Option<&'static BlockDef> {
        self.blocks
            .iter()
            .find(|b| b.name.eq_ignore_ascii_case(name))
    }

    /// Parameters of a block, in definition order.
    pub fn block_params<'a>(
        &'a self,
        block: &'a str,
    ) -> impl Iterator<Item = &'static ParamDef> + 'a {
        self.params
            .iter()
            .filter(move |p| p.block.eq_ignore_ascii_case(block))
    }
}

/// Definitions are static, so two are equal when they are the same one.
impl PartialEq for ParamDef {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self, other)
    }
}
