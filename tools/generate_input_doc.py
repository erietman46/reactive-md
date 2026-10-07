#!/usr/bin/env python3
"""Generate INPUT.md, the input-file reference, from input.schema.json.

The schema itself is generated from the Rust input structs
(src/input/, `mc --schema`), so this is the second generation step of a
chain that starts at the code:

    src/input/*.rs  --(cargo run -- --schema)-->  input.schema.json
                   --(this script)-------------->  INPUT.md

Every field table, type, default and description below is derived from
input.schema.json; only the prose sections are hand-written here.

Usage:  python3 tools/generate_input_doc.py   (writes INPUT.md in place)
"""

import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCHEMA_PATH = os.path.join(ROOT, "input.schema.json")
OUT_PATH = os.path.join(ROOT, "INPUT.md")

with open(SCHEMA_PATH, encoding="utf-8") as f:
    SCHEMA = json.load(f)
DEFS = SCHEMA["$defs"]

# How a $ref to a definition renders in the type column.
REF_TYPE = {
    "SimulationType": "`\"MonteCarlo\"`",
    "EnsembleKind": '`"NVT"` / `"NPT"` / `"MuVT"`* / `"Gibbs"`',
    "SystemType": '`"Box"`',
    "OutputFormat": '`"CSV"` / `"HDF5"` / `"Both"`',
    "MaxWalkLevel": '`"Auto"` / `"List"` / `"Grid"` / `"FullScan"`',
    "FileFormat": '`"XYZ"` / `"PDB"`',
    "PotentialParams": "object",
    "KickMorseParams": "object",
    "KickWfParams": "object",
}

# Reading order of the fields (serde order, nicer than the schema's
# alphabetical one).
FIELD_ORDER = {
    "SimulationInput": [
        "SimulationType", "Description", "Ensemble", "NumberOfCycles",
        "NumberOfInitializationCycles", "AdjustMoveSizes", "SampleFrequency",
        "TrajectoryFrequency", "RandomSeed", "OutputFormat", "MaxWalkLevel",
        "WriteRadial", "WriteRadialLong", "InitializeFromScratch",
        "RestartFile", "RestartFormat", "TrajectoryFile", "TrajectoryFormat",
        "FinalCoordinateFile", "FinalCoordinateFormat", "Systems",
        "Components",
    ],
    "SystemInput": [
        "Type", "BoxLengths", "ExternalTemperature", "ExternalPressure",
        "VolumeChangeProbability", "MaximumVolumeChange",
    ],
    "ComponentInput": [
        "Name", "CreateNumberOfMolecules", "Mass", "TranslationProbability",
        "SwapProbability", "MaximumDisplacement", "ForceField", "Fugacity",
    ],
    "PotentialParams": ["Epsilon", "Sigma", "Cutoff"],
    "KickMorseParams": [
        "BondDistance", "BondDepth", "BondBeta", "BarrierSigma",
        "BarrierHeight", "BarrierCurvature", "Epsilon", "Sigma", "Cutoff",
        "CoordinationStrength", "SwitchCutoff", "SwitchWidth", "PenaltyWidth",
    ],
    "KickWfParams": [
        "BondDistance", "BondDepth", "BondCutoffRatio", "BarrierSigma",
        "BarrierHeight", "BarrierCurvature", "Epsilon", "Sigma", "Cutoff",
        "CoordinationStrength", "SwitchCutoff", "SwitchWidth", "PenaltyWidth",
    ],
}

# The physical units of the numeric fields, appended to the type column.
UNITS = {
    "BoxLengths": "3 numbers (A)",
    "ExternalTemperature": "number (K)",
    "ExternalPressure": "number (Pa)",
    "MaximumVolumeChange": "number (A^3)",
    "Mass": "number (amu)",
    "MaximumDisplacement": "number (A)",
    "Fugacity": "number (Pa)",
    "Epsilon": "number (K)",
    "Sigma": "number (A)",
    "Cutoff": "number (A)",
    "BondDistance": "number (A)",
    "BondDepth": "number (K)",
    "BondBeta": "number (1/A)",
    "BondCutoffRatio": "number (ratio)",
    "BarrierSigma": "number (A)",
    "BarrierHeight": "number (K)",
    "BarrierCurvature": "number (K/A^2)",
    "CoordinationStrength": "number (K)",
    "SwitchCutoff": "number (A)",
    "SwitchWidth": "number (A)",
    "PenaltyWidth": "number (coordination numbers)",
}


def clean(text):
    """Schema descriptions are rustdoc strings: join the lines."""
    return " ".join(line.strip() for line in text.splitlines()).strip()


# Fields whose default the schema cannot express: `#[serde(default)]`
# on an enum or struct type (schemars emits no `default` for those).
# The value is the Rust `Default` of the type.
DEFAULT_OVERRIDE = {
    "OutputFormat": "`\"Both\"`",
    "MaxWalkLevel": "`\"Auto\"`",
    "RestartFormat": "absent - the extension decides",
    "TrajectoryFormat": "absent - the extension decides",
    "FinalCoordinateFormat": "absent - the extension decides",
    "ForceField": "the pure Lennard-Jones fluid (Epsilon 1 K, Sigma 1 A, Cutoff 2.5 A)",
}


def render_default(prop, required, name):
    if name in DEFAULT_OVERRIDE:
        return DEFAULT_OVERRIDE[name]
    if required:
        return "**required**"
    if "default" not in prop:
        return "optional"
    d = prop["default"]
    if d is None:
        return "absent"
    if isinstance(d, bool):
        return str(d).lower()
    if isinstance(d, str):
        return f'`"{d}"`'
    return f"`{d}`"


def ptype(prop):
    if "$ref" in prop:
        name = prop["$ref"].split("/")[-1]
        if name in REF_TYPE:
            return REF_TYPE[name]
        return f"`{name}`"
    if "anyOf" in prop:
        variants = []
        null = False
        for v in prop["anyOf"]:
            if v.get("type") == "null":
                null = True
            else:
                variants.append(ptype(v))
        base = " or ".join(variants)
        return f"{base}, or `null`" if null else base
    t = prop.get("type")
    if isinstance(t, list):  # nullable scalar, e.g. ["integer", "null"]
        return f"{t[0]}, or `null`"
    if t == "array":
        return f"array of {ptype(prop['items'])}"
    if t == "integer":
        return "integer" + (" >= 0" if prop.get("minimum") == 0 else "")
    if t == "string":
        return "string"
    if t == "number":
        return "number"
    if t == "boolean":
        return "boolean"
    return str(t)


def field_row(name, prop, units, required):
    t = ptype(prop)
    if name in units:
        t = units[name]
    return f"| `{name}` | {t} | {render_default(prop, required, name)} |"


def definition(def_name):
    """A definition by name; the top level lives at the root, not in $defs."""
    return SCHEMA if def_name == "SimulationInput" else DEFS[def_name]


def struct_table(def_name):
    """The summary table of one object definition, in reading order."""
    d = definition(def_name)
    props = d["properties"]
    required = set(d.get("required", []))
    order = [f for f in FIELD_ORDER[def_name] if f in props]
    order += [f for f in props if f not in order]  # nothing is missed
    rows = ["| Field | Type / unit | Required / default |",
            "|-------|-------------|---------|"]
    rows += [field_row(f, props[f], UNITS, f in required) for f in order]
    return "\n".join(rows)


def field_bullets(def_name):
    """Every field with its full schema description."""
    d = definition(def_name)
    props = d["properties"]
    order = [f for f in FIELD_ORDER[def_name] if f in props]
    order += [f for f in props if f not in order]
    out = []
    for f in order:
        out.append(f"- **`{f}`** - {clean(props[f]['description'])}")
    return "\n".join(out)


def enum_values(def_name, key_name=None):
    """The values of an enum (oneOf-const or plain), with descriptions."""
    d = DEFS[def_name]
    out = []
    if "enum" in d:  # plain enum: one value, no per-variant description
        for v in d["enum"]:
            out.append(f'- `"{v}"` - {clean(d["description"])}')
    else:
        for v in d["oneOf"]:
            desc = clean(v.get("description", ""))
            out.append(f'- `"{v["const"]}"` - {desc}')
    return "\n".join(out)


def tagged_enum_variants(def_name):
    """ForceFieldInput: the Potential tag with its Parameters type."""
    d = DEFS[def_name]
    out = []
    for v in d["oneOf"]:
        tag = v["properties"]["Potential"]["const"]
        params = v["properties"]["Parameters"]["$ref"].split("/")[-1]
        desc = clean(v.get("description", ""))
        out.append((tag, params, desc))
    return out


# ----------------------------------------------------------------------
# Hand-written prose (kept short; the reference itself is generated).
# ----------------------------------------------------------------------

INTRO = """\
# Input reference: `input.json` and `input.schema.json`

This page documents the JSON input of `mc`. It is **generated**:
the field tables, types, defaults and descriptions below come straight
from `input.schema.json`, which is itself generated from the input
structs in `src/input/` (with `schemars`). Nothing here is hand-copied,
so the page, the schema and the code cannot drift apart. Regenerate this
page with `python3 tools/generate_input_doc.py`, the schema with
`cargo run --features muvt -- --schema > input.schema.json` (a test
fails while that file is stale).

* [The file at a glance](#the-file-at-a-glance)
* [Top-level fields](#top-level-fields)
* [`Systems`: the simulation boxes](#systems-the-simulation-boxes)
* [`Components`: the particle species](#components-the-particle-species)
* [`ForceField`: the pair potentials](#forcefield-the-pair-potentials)
* [Coordinate files and formats](#coordinate-files-and-formats)
* [The checks the schema cannot make](#the-checks-the-schema-cannot-make)
* [Complete examples](#complete-examples)
* [Using `input.schema.json`](#using-inputschemajson)
"""

GLANCE = """\
## The file at a glance

The input is one JSON object in the RASPA3 style: `PascalCase` keys, a
`Systems` array with the simulation boxes and a `Components` array with
the particle species. It replaces the fixed-format FORTRAN `Input` file
(the mapping is documented in `src/input/mod.rs`). Its shape:

```jsonc
{
  // required
  "SimulationType": "MonteCarlo",
  "Ensemble": "NVT",                     // NVT | NPT | MuVT* | Gibbs
  "NumberOfCycles": 1000,                // production cycles, >= 100
  "NumberOfInitializationCycles": 100,   // equilibration first
  "Systems": [ /* one box; exactly two for Gibbs */ ],
  "Components": [ /* one per species, at least one */ ],

  // optional - a default exists for everything below
  "Description": "free text, never interpreted (Title/Titel too)",
  "AdjustMoveSizes": true,               // 50%-acceptance step tuning
  "SampleFrequency": 1,
  "TrajectoryFrequency": 1,
  "RandomSeed": null,                    // null = wall clock
  "OutputFormat": "Both",                // CSV | HDF5 | Both
  "MaxWalkLevel": "Auto",               // Auto | List | Grid | FullScan
  "WriteRadial": false,
  "WriteRadialLong": false,             // fixed-box ensembles only
  "InitializeFromScratch": true,
  "RestartFile": "coordold.xyz",
  "RestartFormat": null,
  "TrajectoryFile": "traject.xyz",       // null = no movie file
  "TrajectoryFormat": null,
  "FinalCoordinateFile": "coordnew.xyz",
  "FinalCoordinateFormat": null
}
```

The rules of the format:

- **Unknown keys are an error at every level** (top level, each system,
  each component, each parameter block): a typo can never silently
  disable a setting. The error message lists every accepted key.
- Values are in the RASPA3 unit system: lengths in Angstrom,
  temperature in Kelvin, pressure and fugacity in Pascal, mass in amu,
  and all energies (well depths, barriers) in Kelvin.
- Exactly the keys of the ensemble: one `Systems` entry for NVT, NPT and
  MuVT, exactly two for Gibbs; the two Gibbs boxes must agree on their
  volume-move settings.
- `*` MuVT needs the cargo feature: `cargo run --features muvt`.
"""

SCHEMA_WHY = """\
## Using `input.schema.json`

### What the schema is

`input.schema.json` (repository root) is a [JSON Schema](https://json-schema.org/)
(draft 2020-12) of the whole input, generated from the same Rust structs
that read the file - `SimulationInput`, `SystemInput`, `ComponentInput`
and the force-field parameter structs in `src/input/`, via
[`schemars`](https://graham.cool/schemars/). Because both the reader
and the schema come from one definition, they agree by construction:
every key the schema accepts exists, every type matches, every default
listed is the default applied, and the `deny_unknown_fields` rule of the
reader is the schema's `additionalProperties: false`.

It knows, per field:

- the **type** (number, integer, string, boolean, array) and, for the
  enumerated ones, the **accepted spellings** (`"NVT"`, `"CSV"`, ...);
- which keys are **required** and what the **default** of the rest is;
- the **description** of every field, written for humans (the same text
  as the rustdoc of the structs).

### Printing and regenerating it

```sh
cargo run --features muvt -- --schema > input.schema.json
```

Run it from the repository root after changing an input struct. The
`--features muvt` matters: only a build with the feature can list the
MuVT ensemble, so the committed schema always includes it. The test
`committed_schema_is_current` (it runs under `cargo test --features
muvt`) fails while the committed file is stale, with exactly that
command in its message - the schema cannot drift either.

`mc --schema` also prints it to stdout at any time without writing
anything:

```sh
./target/release/mc --schema        # the schema of the input, then exit
```

### Editor support (live validation and completion)

The repository wires the schema into VS Code (`.vscode/settings.json`),
so `input.json` and `examples/*.json` validate while you type:

- a misspelled or unknown key is underlined immediately
  (`additionalProperties: false`), the hover lists the accepted keys;
- missing required keys are flagged with a quick fix;
- `Ctrl+Space` completes the keys and the enum values, and the hover
  shows the full description and default of every field.

The same mapping works for any file pattern you want; add it to the
workspace or user settings:

```jsonc
{
  "json.schemas": [
    { "fileMatch": ["my-experiment.json"], "url": "./input.schema.json" }
  ]
}
```

Any other editor with JSON Schema (draft 2020-12) support can use the
same file: JetBrains IDEs (Settings > Languages & Frameworks > Schemas
and DTDs > JSON Schema Mappings), Neovim's `jsonls` (a `schemas` entry
in the LSP settings), Emacs' `lsp-mode`, or an online validator.

**Do not put `"$schema": "./input.schema.json"` inside the input file
itself.** Editors love that key, but `mc` rejects it as an unknown key
(like every key the input structs do not know) - associate the schema
through the editor settings instead, or remove the line before running.

### Validating from the command line

The same check without an editor, e.g. in a script that prepares runs:

```sh
pip install check-jsonschema
check-jsonschema --schemafile input.schema.json my_input.json
```

or with Python directly:

```python
import json
from jsonschema import Draft202012Validator

schema = json.load(open("input.schema.json"))
Draft202012Validator(schema).validate(json.load(open("my_input.json")))
```

Both report every violated rule with the JSON path of the offending
value - all of them at once, not just the first.

### What the schema checks - and what it leaves to the run

The schema is structural: keys, types, enum spellings, required fields.
The physics - cross-field rules that need more than one value - is
checked by the program itself, at startup, before the first cycle
(`SimulationInput::validate`; the messages are the FORTRAN `mc.f` ones,
`Error ... !!!`). See
[the checks the schema cannot make](#the-checks-the-schema-cannot-make).
A file that passes the schema can still be rejected by the run - the
reverse cannot happen: everything the schema rejects is also a run
error.

### From Rust

The crate exposes the same machinery, so tools can validate or complete
inputs without shelling out to the binary:

```rust
use mc::input::SimulationInput;

// The schema of input.json, as a pretty-printed JSON string.
let schema = SimulationInput::schema();

// Read and check one input: into_settings() validates first.
let input: SimulationInput = serde_json::from_str(&text)?;
let settings = input.into_settings()?;   // Err("Error ... !!! ...") on bad input
```
"""

COORD_FILES = """\
## Coordinate files and formats

The three coordinate files of a run - restart input, movie trajectory,
final state - each take their format from their extension: `.xyz` is
extended XYZ (via `molio`, full precision plus the box as a `Lattice`
entry), `.pdb` is PDB (the box as the `CRYST1` record). The explicit
`RestartFormat` / `TrajectoryFormat` / `FinalCoordinateFormat` keys are
only needed when the file has no recognizable extension - the format
then also completes the file name with the matching extension. The two
must agree: `RestartFile: "start.xyz"` with `RestartFormat: "PDB"` is
rejected, with a message that says which of the two to change. A file
with an unknown extension and no explicit format is rejected as well.

| Phase | Key | Default | Notes |
|-------|-----|---------|-------|
| initial coordinates | `RestartFile` (+ `RestartFormat`) | `coordold.xyz` | read when `InitializeFromScratch` is false; the atom names are matched to the component `Name`s |
| movie trajectory | `TrajectoryFile` (+ `TrajectoryFormat`) | `traject.xyz` | `null` writes no movie file; the frames still go to the `trajectory` group of `output.h5` |
| final state | `FinalCoordinateFile` (+ `FinalCoordinateFormat`) | `coordnew.xyz` | always written, one file per box in the Gibbs ensemble |

A frame is written every `TrajectoryFrequency` cycles.
"""

VALIDATION = """\
## The checks the schema cannot make

`SimulationInput::validate()` runs at startup (before the first cycle)
and enforces the cross-field rules; its messages are the `mc.f` ones.
The list, top to bottom:

| Check | Error message |
|-------|---------------|
| system count matches the ensemble (1, or exactly 2 for Gibbs) | `Error Ensemble !!! The {ensemble} ensemble needs {n} system(s), got {m}` |
| at least one component | `Error Components !!! At least one component is needed` |
| Kick potentials only with a single component | `Error ForceField !!! The KickMorse and KickWF potentials are only supported for a single component` |
| unique component names | `Error Name !!! Duplicate component Name '{name}'` |
| identical `TranslationProbability`, `SwapProbability`, `MaximumDisplacement` in all components | `Error Moves !!! ...` |
| one potential type per mixture | `Error ForceField !!! Mixing components with different potentials is not supported` |
| one `ExternalTemperature` everywhere | `Error Temperature !!! All systems must have the same ExternalTemperature` |
| cubic boxes only | `Error Box !!! Only cubic boxes are supported (BoxLengths must be equal)` |
| Gibbs boxes agree on the volume-move settings | `Error Volume !!! ...` |
| `ExternalTemperature` > 0 | `Error Temperature !!!` |
| `MaximumVolumeChange` >= 0 | `Error Deltav !!` |
| `NumberOfCycles` >= 100 | `Minimal 100 Cycles !!!` |
| `SampleFrequency`, `TrajectoryFrequency` >= 1 | `Error SampleFrequency !!!` / `Error TrajectoryFrequency !!!` |
| `WriteRadialLong` only in a fixed-box ensemble (NVT, MuVT) | `Error RadialLong !!! ...` |
| MuVT fugacity: `ExternalPressure` (single component) or each `Fugacity` > 0 | `Fugacity Too Low In Muvt Ensemble !!!` |
| `MaximumDisplacement` >= 0 | `Error Deltax !!` |
| non-empty component `Name` | `Error Name !!! ...` |
| `CreateNumberOfMolecules` >= 0 | `Error Npart !!!` |
| `MaximumDisplacement` at or below a quarter of the smallest box edge | (the Verlet-list skin; checked at run setup) |
| every force-field parameter finite and positive | `Error Epsilon/Sigma/Cutoff !!! ...` |
| Wang-Frenkel: `Cutoff` > `Sigma` | `Error Cutoff !!! The Wang-Frenkel Cutoff must be larger than Sigma` |
| Kick: `BondBeta` > 0, `BondCutoffRatio` > 1, `SwitchWidth` and `PenaltyWidth` > 0 | `Error Kick !!! ...` |
| Kick: `BondDistance` < `BarrierSigma` < the dispersion minimum | `Error Kick !!! Need BondDistance < BarrierSigma < ...` |
| Kick: the barrier above both wells (`> -BondDepth`, `> -Epsilon`) | `Error Kick !!! The BarrierHeight must lie above both wells ...` |
| Kick: `SwitchCutoff` within `Cutoff` | `Error Kick !!! The SwitchCutoff ... lies beyond the Cutoff ...` |
| Kick: a bond counts fully (`SwitchCutoff - SwitchWidth` outside `BondDistance`) | `Error Kick !!! ... a bond must count fully ...` |
| the coordinate files' formats resolvable and consistent | `Error Format !!! ...` |
"""

EXAMPLES = """\
## Complete examples

The `examples/` directory holds one runnable input per use case - every
one of them passes the schema and the run validation:

| File | What it shows |
|------|---------------|
| `examples/nvt.json` | argon (Lennard-Jones) in the NVT ensemble, 256 particles in a 23.4 A box at 87.3 K |
| `examples/npt.json` | the NPT ensemble: `ExternalPressure` and the volume moves |
| `examples/gibbs.json` | the Gibbs ensemble: two `Systems` entries, shared volume |
| `examples/mixture.json` | an Ar/Xe mixture: two `Components`, Lorentz-Berthelot combining |
| `examples/muvt.json` | the grand-canonical ensemble (needs `--features muvt`): `CreateNumberOfMolecules: 0`, the particles come from the insertions |
| `examples/kick-morse.json` | the reactive KickMorse potential with all 13 parameters |
| `examples/kick-wf.json` | KickWF: the same with a Wang-Frenkel bond well (`BondCutoffRatio` instead of `BondBeta`) |

```sh
./target/release/mc examples/nvt.json     # run one of them
```

The smallest input that runs is `examples/nvt.json` minus the defaults -
six required keys, everything else defaulted:

```json
{
  "SimulationType": "MonteCarlo",
  "Ensemble": "NVT",
  "NumberOfCycles": 100,
  "NumberOfInitializationCycles": 10,
  "Systems": [
    { "Type": "Box", "BoxLengths": [23.4, 23.4, 23.4], "ExternalTemperature": 87.3 }
  ],
  "Components": [
    { "Name": "Ar", "CreateNumberOfMolecules": 256, "MaximumDisplacement": 2.0 }
  ]
}
```
"""

FORCEFIELD_PROSE = """\
## `ForceField`: the pair potentials

Every component carries a `ForceField` object: the potential named by
`Potential`, its parameters under `Parameters`. Each potential accepts
exactly its own parameter names - an unknown name is an error, so a
misspelled parameter never silently falls back to a default:

```json
"ForceField": {
  "Potential": "LennardJones",
  "Parameters": { "Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5 }
}
```

Omit the whole `ForceField` and the component is the pure Lennard-Jones
fluid (epsilon 1 K, sigma 1 A, cut-off 2.5 A). A mixture combines the
pair potentials with the Lorentz-Berthelot rules, but all components
must use the same potential type; the Kick potentials are single
component only. See `src/input/forcefield.rs` for the physics.
"""

# ----------------------------------------------------------------------
# Assembly
# ----------------------------------------------------------------------

def main():
    parts = [INTRO, GLANCE]

    # --- top level -----------------------------------------------------
    parts.append("## Top-level fields\n")
    parts.append("> " + clean(SCHEMA["description"]))
    parts.append("")
    parts.append(struct_table("SimulationInput"))
    parts.append("")
    parts.append(field_bullets("SimulationInput"))
    parts.append("")
    parts.append("The enumerated top-level keys, with the description of "
                 "every value:\n")
    parts.append("**`SimulationType`**\n")
    parts.append(enum_values("SimulationType"))
    parts.append("")
    parts.append("**`Ensemble`**\n")
    parts.append(enum_values("EnsembleKind"))
    parts.append("")
    parts.append("**`OutputFormat`**\n")
    parts.append(enum_values("OutputFormat"))
    parts.append("")
    parts.append("**`MaxWalkLevel`**\n")
    parts.append(enum_values("MaxWalkLevel"))
    parts.append("")

    # --- systems ---------------------------------------------------------
    parts.append("## `Systems`: the simulation boxes\n")
    parts.append("> " + clean(DEFS["SystemInput"]["description"]))
    parts.append("")
    parts.append(struct_table("SystemInput"))
    parts.append("")
    parts.append(field_bullets("SystemInput"))
    parts.append("")
    parts.append("**`Type`**\n")
    parts.append(enum_values("SystemType"))
    parts.append("")

    # --- components --------------------------------------------------------
    parts.append("## `Components`: the particle species\n")
    parts.append("> " + clean(DEFS["ComponentInput"]["description"]))
    parts.append("")
    parts.append(struct_table("ComponentInput"))
    parts.append("")
    parts.append(field_bullets("ComponentInput"))
    parts.append("")

    # --- force field -------------------------------------------------------
    parts.append(FORCEFIELD_PROSE)
    parts.append("")
    for tag, params, desc in tagged_enum_variants("ForceFieldInput"):
        parts.append(f"### `{tag}`\n")
        parts.append(f"> {desc}")
        parts.append("")
        parts.append(struct_table(params))
        parts.append("")
        parts.append(field_bullets(params))
        parts.append("")

    # --- the rest ----------------------------------------------------------
    parts.append(COORD_FILES)
    parts.append(VALIDATION)
    parts.append(EXAMPLES)
    parts.append(SCHEMA_WHY)

    text = "\n".join(parts)
    if not text.endswith("\n"):
        text += "\n"
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write(text)
    print(f"wrote {OUT_PATH} ({len(text.splitlines())} lines)")


if __name__ == "__main__":
    main()
