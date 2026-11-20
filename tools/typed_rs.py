"""
Generate typed Rust structs for one parsed DFN file.

Each block becomes a struct, each list (recarray) a struct of columns, each
record a struct, and each keystring an enum. The generated `from_input`
converts a loaded ComponentInput, failing on any value without a field.
"""

RUST_KEYWORDS = {"continue", "type", "in", "ref", "mod", "move", "match", "loop"}


def camel(s: str) -> str:
    return "".join(w.capitalize() for w in s.replace("-", "_").lower().split("_") if w)


def field(tag: str) -> str:
    f = tag.lower().replace("-", "_")
    return f + "_" if f in RUST_KEYWORDS else f


def kind_of(p) -> tuple[str, int]:
    """(base type, array dimensions) of a parsed parameter."""
    head = p.type.replace("\n", " ").split()[0].upper()
    for base in ("INTEGER", "DOUBLE"):
        if head.startswith(base) and head != base:
            return base, int(head[len(base)])
    return head, 0


def members(p) -> list[str]:
    return [w.upper() for w in p.type.replace("\n", " ").split()[1:]]


def is_file_record(p) -> bool:
    m = members(p)
    return len(m) == 3 and m[1] in ("FILEIN", "FILEOUT")


class Gen:
    def __init__(self, dfn, attrs):
        self.dfn = dfn
        self.attrs = attrs
        self.prefix = camel(dfn.component) + camel(dfn.subcomponent)
        self.items = []  # generated type definitions
        self.names = set()
        self.done = {}  # (kind, block, tag) -> type name
        self.lookup = {(p.block, p.tag): p for p in dfn.params}

    def index(self, p) -> str:
        if (p.component, p.tag) in {
            ("GWF", "CELLIDN"),
            ("GWF", "CELLIDM"),
            ("GWF", "CELLIDSJ"),
            ("EXG", "CELLIDM1"),
            ("EXG", "CELLIDM2"),
        }:
            return "CellId"
        return self.attrs.get((p.block, p.tag), ("None",))[0]

    def ts(self, p) -> bool:
        return bool(p.timeseries)

    def name(self, base: str) -> str:
        n = base
        while n in self.names:
            n += "_"
        self.names.add(n)
        return n

    # ---------- scalars inside records and keystrings ----------

    def scalar(self, p) -> tuple[str, str]:
        """(type, conversion of `v`) for a record member or keystring value."""
        base, ndim = kind_of(p)
        idx = self.index(p)
        if base == "INTEGER" and ndim == 0:
            if idx == "Index":
                return "Option<u32>", "convert::index(v)?"
            if idx == "SignedIndex":
                return "SignedIndex", "convert::signed(v)?"
            return "i32", "convert::int(v)?"
        if base == "INTEGER":
            return "Vec<i32>", "convert::int_list(v)?"
        if base == "DOUBLE" and ndim == 0:
            if self.ts(p):
                return "TsDouble", "convert::ts_double(v)?"
            return "f64", "convert::double(v)?"
        if base == "DOUBLE":
            return "Vec<f64>", "convert::double_list(v)?"
        if base == "STRING":
            if p.shape:
                return "Vec<String>", "convert::strings(v)?"
            return "String", "convert::string(v)?"
        raise ValueError(f"no scalar type for {p.tag} {p.type}")

    def record(self, p) -> str:
        key = ("record", p.block, p.tag)
        if key in self.done:
            return self.done[key]
        tname = self.name(self.prefix + camel(p.tag))
        self.done[key] = tname
        fields, arms = [], []
        for m in members(p):
            q = self.lookup[(p.block, m)]
            base, _ = kind_of(q)
            f = field(m)
            if base == "KEYWORD":
                fields.append(f"    pub {f}: bool,")
                arms.append(f'                "{m}" => s.{f} = convert::keyword(v)?,')
            elif base == "RECORD":
                t = self.record(q)
                fields.append(f"    pub {f}: Option<{t}>,")
                arms.append(
                    f'                "{m}" => s.{f} = '
                    f"Some({t}::from_values(convert::record(v)?)?),"
                )
            elif base == "KEYSTRING":
                t = self.keystring(q)
                fields.append(f"    pub {f}: Option<{t}>,")
                arms.append(
                    f'                "{m}" => {{ '
                    "let (tag, vals) = convert::setting(v)?; "
                    f"s.{f} = Some({t}::from_setting(tag, vals)?) }}"
                )
            else:
                t, conv = self.scalar(q)
                fields.append(f"    pub {f}: Option<{t}>,")
                arms.append(f'                "{m}" => s.{f} = Some({conv}),')
        self.items.append(
            f"/// Record {p.tag}.\n"
            "#[derive(Debug, Clone, PartialEq, Default)]\n"
            f"pub struct {tname} {{\n" + "\n".join(fields) + "\n}\n\n"
            f"impl {tname} {{\n"
            "    pub fn from_values(\n"
            "        values: &[(&'static ParamDef, Value)],\n"
            "    ) -> Result<Self> {\n"
            "        let mut s = Self::default();\n"
            "        for (p, v) in values {\n"
            "            match p.tag {\n" + "\n".join(arms) + "\n"
            f'                t => return Err(convert::unknown("{tname}", t)),\n'
            "            }\n"
            "        }\n"
            "        Ok(s)\n"
            "    }\n"
            "}\n"
        )
        return tname

    def keystring(self, p) -> str:
        key = ("keystring", p.block, p.tag)
        if key in self.done:
            return self.done[key]
        tname = self.name(self.prefix + camel(p.tag))
        self.done[key] = tname
        variants, arms = [], []
        for m in members(p):
            q = self.lookup[(p.block, m)]
            base, _ = kind_of(q)
            vname = camel(m)
            if base == "KEYWORD":
                variants.append(f"    {vname},")
                arms.append(f'            "{m}" => Self::{vname},')
            elif base == "RECORD":
                t = self.record(q)
                variants.append(f"    {vname}({t}),")
                arms.append(
                    f'            "{m}" => Self::{vname}({t}::from_values(values)?),'
                )
            else:
                t, conv = self.scalar(q)
                variants.append(f"    {vname}({t}),")
                arms.append(
                    f'            "{m}" => {{ let v = convert::first(values)?; '
                    f"Self::{vname}({conv}) }}"
                )
        self.items.append(
            f"/// Keystring {p.tag}.\n"
            "#[derive(Debug, Clone, PartialEq)]\n"
            f"pub enum {tname} {{\n" + "\n".join(variants) + "\n}\n\n"
            f"impl {tname} {{\n"
            "    pub fn from_setting(\n"
            "        tag: &str,\n"
            "        values: &[(&'static ParamDef, Value)],\n"
            "    ) -> Result<Self> {\n"
            "        Ok(match tag {\n" + "\n".join(arms) + "\n"
            f'            t => return Err(convert::unknown("{tname}", t)),\n'
            "        })\n"
            "    }\n"
            "}\n"
        )
        return tname

    # ---------- lists ----------

    def rows(self, p) -> str:
        tname = self.name(self.prefix + camel(p.tag) + "Rows")
        fields, arms = ["    pub nrow: usize,"], []
        for m in members(p):
            q = self.lookup[(p.block, m)]
            base, ndim = kind_of(q)
            idx = self.index(q)
            f = field(m)
            if idx == "CellId":
                t, conv = "Vec<Option<CellId>>", "convert::col_cellid(c)?"
            elif base == "INTEGER" and ndim == 0:
                t, conv = {
                    "Index": ("Vec<Option<u32>>", "convert::col_index(c)?"),
                    "SignedIndex": ("Vec<SignedIndex>", "convert::col_signed(c)?"),
                }.get(idx, ("Vec<i32>", "convert::col_int(c)?"))
            elif base == "INTEGER":
                t, conv = {
                    "Index": ("Vec<Vec<Option<u32>>>", "convert::col_index_ragged(c)?"),
                    "SignedIndex": (
                        "Vec<Vec<SignedIndex>>",
                        "convert::col_signed_ragged(c)?",
                    ),
                }.get(idx, ("Vec<Vec<i32>>", "convert::col_int_ragged(c)?"))
            elif base == "DOUBLE" and ndim == 0:
                if self.ts(q):
                    t, conv = "Vec<TsDouble>", "convert::col_ts_double(c)?"
                else:
                    t, conv = "Vec<f64>", "convert::col_double(c)?"
            elif base == "DOUBLE":
                if self.ts(q):
                    t, conv = (
                        "Vec<Vec<TsDouble>>",
                        "convert::col_ts_double_n(c, t.nrow)?",
                    )
                else:
                    t, conv = "Vec<Vec<f64>>", "convert::col_double_n(c, t.nrow)?"
            elif base == "STRING":
                t, conv = "Vec<String>", "convert::col_str(c)?"
            elif base == "KEYWORD":
                t, conv = "Vec<bool>", "convert::col_bool(c)?"
            elif base == "KEYSTRING":
                e = self.keystring(q)
                t = f"Vec<{e}>"
                conv = (
                    "convert::col_settings(c)?.iter()"
                    f".map(|s| {e}::from_setting(s.tag, &s.values))"
                    ".collect::<Result<_>>()?"
                )
            else:
                raise ValueError(f"no column type for {q.tag} {q.type}")
            fields.append(f"    pub {f}: {t},")
            arms.append(f'                "{m}" => s.{f} = {conv},')
        self.items.append(
            f"/// List {p.tag}; columns not read are empty.\n"
            "#[derive(Debug, Clone, PartialEq, Default)]\n"
            f"pub struct {tname} {{\n" + "\n".join(fields) + "\n}\n\n"
            f"impl {tname} {{\n"
            "    pub fn from_table(t: &Table) -> Result<Self> {\n"
            "        let mut s = Self { nrow: t.nrow, ..Self::default() };\n"
            "        for (p, c) in &t.columns {\n"
            "            match p.tag {\n" + "\n".join(arms) + "\n"
            f'                tag => return Err(convert::unknown("{tname}", tag)),\n'
            "            }\n"
            "        }\n"
            "        Ok(s)\n"
            "    }\n"
            "}\n"
        )
        return tname

    # ---------- blocks ----------

    def block(self, b) -> str:
        tname = self.name(self.prefix + camel(b.name))
        repeated = b.block_var
        fields, arms = [], []
        params = [p for p in self.dfn.params if p.block == b.name and not p.in_record]
        for p in params:
            base, ndim = kind_of(p)
            idx = self.index(p)
            f = field(p.tag)
            if base == "RECARRAY":
                t = self.rows(p)
                fields.append(f"    pub {f}: {t},")
                arms.append(
                    f'                "{p.tag}" => s.{f} = '
                    f"{t}::from_table(convert::table(v)?)?,"
                )
            elif base == "RECORD" and is_file_record(p):
                fp = self.lookup[(p.block, members(p)[2])]
                f = field(fp.tag)
                if members(p)[1] == "FILEIN":
                    fields.append(f"    pub {f}: Vec<String>,")
                    arms.append(
                        f'                "{fp.tag}" => s.{f} = convert::strings(v)?,'
                    )
                else:
                    fields.append(f"    pub {f}: Option<String>,")
                    arms.append(
                        f'                "{fp.tag}" => '
                        f"s.{f} = Some(convert::string(v)?),"
                    )
            elif base == "RECORD":
                t = self.record(p)
                conv = f"{t}::from_values(convert::record(v)?)?"
                if repeated:
                    fields.append(f"    pub {f}: Vec<{t}>,")
                    arms.append(f'                "{p.tag}" => s.{f}.push({conv}),')
                else:
                    fields.append(f"    pub {f}: Option<{t}>,")
                    arms.append(f'                "{p.tag}" => s.{f} = Some({conv}),')
            elif base == "KEYWORD":
                fields.append(f"    pub {f}: bool,")
                arms.append(
                    f'                "{p.tag}" => s.{f} = convert::keyword(v)?,'
                )
            elif base == "INTEGER" and ndim == 0:
                if idx == "Index":
                    t, conv = "Option<u32>", "convert::index(v)?"
                elif idx == "SignedIndex":
                    t, conv = "Option<SignedIndex>", "Some(convert::signed(v)?)"
                else:
                    t, conv = "Option<i32>", "Some(convert::int(v)?)"
                fields.append(f"    pub {f}: {t},")
                arms.append(f'                "{p.tag}" => s.{f} = {conv},')
            elif base == "DOUBLE" and ndim == 0:
                fields.append(f"    pub {f}: Option<f64>,")
                arms.append(
                    f'                "{p.tag}" => s.{f} = Some(convert::double(v)?),'
                )
            elif base == "STRING":
                if p.shape and (p.shape == "NAUX" or p.in_record):
                    fields.append(f"    pub {f}: Vec<String>,")
                    arms.append(
                        f'                "{p.tag}" => s.{f} = convert::strings(v)?,'
                    )
                else:
                    fields.append(f"    pub {f}: Option<String>,")
                    arms.append(
                        f'                "{p.tag}" => '
                        f"s.{f} = Some(convert::string(v)?),"
                    )
            elif (
                base == "DOUBLE"
                and repeated
                and (p.fortran_var == "AUXVAR" or p.tag == "AUX")
            ):
                t = "Vec<(String, ArrayInput<f64>)>"
                fields.append(f"    pub {f}: {t},")
                arms.append(
                    f'                "{p.tag}" => s.{f}.push(convert::aux_input(v)?),'
                )
            elif base in ("INTEGER", "DOUBLE"):
                rs = "i32" if base == "INTEGER" else "f64"
                if repeated and idx == "Index":
                    t, conv = "ArrayInput<Option<u32>>", "convert::index_input(v)?"
                elif repeated:
                    conv = (
                        "convert::int_input(v)?"
                        if rs == "i32"
                        else "convert::double_input(v)?"
                    )
                    t = f"ArrayInput<{rs}>"
                elif idx == "Index":
                    t, conv = "Array<Option<u32>>", "convert::index_array(v)?"
                else:
                    t = f"Array<{rs}>"
                    conv = (
                        "convert::int_array(v)?"
                        if rs == "i32"
                        else "convert::double_array(v)?"
                    )
                fields.append(f"    pub {f}: Option<{t}>,")
                arms.append(f'                "{p.tag}" => s.{f} = Some({conv}),')
            else:
                raise ValueError(f"no field type for {p.tag} {p.type}")
        self.items.append(
            f"/// Block {b.name}.\n"
            "#[derive(Debug, Clone, PartialEq, Default)]\n"
            f"pub struct {tname} {{\n" + "\n".join(fields) + "\n}\n\n"
            f"impl {tname} {{\n"
            "    pub fn from_block(b: &BlockData) -> Result<Self> {\n"
            "        #[allow(unused_mut)]\n"
            "        let mut s = Self::default();\n"
            "        for (p, v) in &b.values {\n"
            "            #[allow(unreachable_code, clippy::match_single_binding)]\n"
            "            match p.tag {\n" + "\n".join(arms) + "\n"
            "                t => {\n"
            "                    let _ = v;\n"
            f'                    return Err(convert::unknown("{tname}", t));\n'
            "                }\n"
            "            }\n"
            "        }\n"
            "        Ok(s)\n"
            "    }\n"
            "}\n"
        )
        return tname

    def component(self) -> str:
        tname = self.name(self.prefix)
        fields, setters = [], []
        for b in self.dfn.blocks:
            t = self.block(b)
            f = field(b.name)
            if b.block_var:
                fields.append(f"    pub {f}: Vec<Numbered<{t}>>,")
                setters.append(
                    f'                "{b.name}" => s.{f}.push(Numbered {{ '
                    "index: b.index, "
                    f"header: b.header.clone(), data: {t}::from_block(b)? }}),"
                )
            else:
                fields.append(f"    pub {f}: {t},")
                setters.append(
                    f'                "{b.name}" => s.{f} = {t}::from_block(b)?,'
                )
        self.items.append(
            f"/// {self.dfn.component}-{self.dfn.subcomponent} input.\n"
            "#[derive(Debug, Clone, PartialEq, Default)]\n"
            f"pub struct {tname} {{\n"
            "    pub name: String,\n" + "\n".join(fields) + "\n}\n\n"
            f"impl {tname} {{\n"
            "    pub fn from_input(c: &ComponentInput) -> Result<Self> {\n"
            "        let mut s = Self { name: c.name.clone(), ..Self::default() };\n"
            "        for b in &c.blocks {\n"
            "            match b.name {\n" + "\n".join(setters) + "\n"
            f'                n => return Err(convert::unknown("{tname}", n)),\n'
            "            }\n"
            "        }\n"
            "        Ok(s)\n"
            "    }\n"
            "}\n"
        )
        return tname


def make_typed(dfn, attrs, header: str) -> tuple[str, str]:
    """Return the type name and module source for one DFN."""
    g = Gen(dfn, attrs)
    tname = g.component()
    src = (
        header
        + "\n#![allow(unused_mut, clippy::all)]\n\n"
        + "use crate::utilities::idm::typed_convert as convert;\n"
        + "#[allow(unused_imports)]\n"
        + "use crate::utilities::idm::input_definition::ParamDef;\n"
        + "use crate::utilities::idm::error::Result;\n"
        + "#[allow(unused_imports)]\n"
        + "use crate::utilities::idm::input_value::*;\n\n"
        + "\n".join(g.items)
    )
    return tname, src
