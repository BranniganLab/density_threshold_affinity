# Documentation style guide

This guide applies to documentation contributed by people and AI agents in
this repository. It covers Python docstrings, the top-level README, user
guides, configuration references, notebooks, and explanatory comments.

The goal is documentation that is accurate, useful at the point of need, and
easy to maintain. Documentation should explain the behavior a user or
maintainer needs to understand; it should not merely restate the implementation.

The agent workflow for applying this guide lives in
[the documentation skill](.codex/skills/documentation-workflow/SKILL.md).

Contents:

- [Choosing content](#choosing-content)
- [Writing clearly](#writing-clearly)
- [Python docstrings](#python-docstrings)
- [User guides and README files](#user-guides-and-readme-files)

## Choosing content

### Include

Include information that changes what the reader does, expects, or concludes.
The following are topics to consider, not a checklist for every object.
Select those relevant to the reader’s task, and put recommendations before
supporting details.

- the purpose and scope of a module, class, function, command, or workflow;
- required inputs, accepted types or formats, units, and meaningful defaults;
- the important relationship between arguments, especially when lists must
  have matching lengths or when one option changes the meaning of another;
- return values, generated files, mutations, plots, and other side effects;
- errors and validation rules a user can reasonably encounter, including how
  to correct them;
- assumptions, limitations, supported cases, and behavior that is intentionally
  not supported;
- non-obvious rationale, scientific assumptions, and invariants that explain
  why an approach was chosen or what must remain true when modifying it;
- for scientific quantities that affect interpretation, where the quantity
  comes from, how it is calculated, and what sampling, normalization, or
  weighting it uses. Trace these details across stages such as Tcl output and
  Python analysis;
- short examples in workflow documentation to demonstrate the procedure,
  command syntax, configuration, or API calls needed for the task;
- references to the source of a scientific method, external format, or
  domain-specific definition when that reference is necessary to interpret the
  result.

### Do not include

- claims that have not been checked against the implementation or an executable
  example;
- line-by-line descriptions of obvious code, private implementation details,
  or internal names that provide no help to a user or maintainer;
- internal storage types, object construction, or assignment details that do
  not affect how callers use the API or interpret its results;
- broader ownership, delegation, or interaction patterns in public docstrings
  unless callers need them to use the API correctly; these belong in
  architecture documentation, such as `ARCHITECTURE.md`;
- duplicated documentation that will drift from a canonical explanation;
- usage examples outside workflow documentation, including `Examples` sections
  or worked invocations in docstrings;
- obsolete behavior, commented-out alternatives, speculative future plans, or
  changelog entries in a reference section;
- unexplained acronyms, jargon, magic numbers, or units;
- promises about performance, compatibility, reproducibility, or scientific
  interpretation unless they are established and relevant;
- output that exposes secrets, local absolute paths, personal data, or
  machine-specific setup;
- instructions that depend on an unmentioned framework, package, or tool;
- filler such as “This function does what its name says” or “See above.”

## Writing clearly

### Writing principles

- **Be accurate.** Describe behavior that is present in the code or supported
  by a runnable example. Do not guess about defaults, units, supported inputs,
  or failure modes.
- **Be specific.** Name the relevant file, parameter, object, output, unit, or
  condition. Replace vague phrases such as “works as expected” with an
  observable result.
- **Lead with what the reader needs to do or know.** When recommending an
  approach, state what to use and when, then give the rationale or caveat
  needed to apply it. Include enough context to choose inputs, interpret
  results, and avoid likely mistakes. Keep useful examples and explanations;
  remove repetition and implementation details that do not help the reader.
- **Prefer user outcomes.** Explain what a setting changes, when to use it,
  and what the reader should expect—not just how the implementation is
  arranged.
- **Order necessary responsibility explanations around usage.** Give
  recommended usage first, then describe this component's role before the
  collaborator's role.
- **Keep API advice local.** In docstrings, explain how to use the documented
  object or callable. Put complete workflows and sequences involving several
  APIs in workflow guides, linking to them when useful.

### Names and references

- **Use the project’s vocabulary.** Match existing names such as `Rmax`,
  `atomsels`, `leaflet_sorting_algorithm`, Site, and SymmetricSite. Do not
  silently rename code concepts in prose.
- **Name the owner of each action.** In module summaries and workflows that
  involve multiple objects, consistently qualify method and attribute
  references with their owning class: `SelectorDragState.start_drag`,
  `SelectorDragState.last_theta`, and `SelectorDragState.reset`. Do not qualify
  only the first action and leave later ownership implicit. Keep parameter
  and attribute-list labels plain, and use actual instance names in code
  examples.
- **Identify collaborators clearly.** When callers need to understand another
  object's role, name its class and, where needed to identify it, its defining
  module. Avoid ambiguous labels such as “the selector.” Do not add module
  paths merely to describe internal storage or conversion.

Use double backticks for code identifiers in docstrings and single backticks
in Markdown prose. Use the exact type and unit terminology used by the code.

## Python docstrings

### Coverage

Give public modules, classes, functions, methods, and properties a docstring.
For private code, document the purpose, assumptions, or edge cases a maintainer
needs to understand. A short docstring can be enough for a helper with a narrow
purpose.

### Structure and required sections

Start with a one-sentence imperative or descriptive summary. Add enough context
for the reader to use the API and interpret its results. Include the required
NumPy-style sections below and use the optional sections where they help.

For a trivial method, keep the summary and required sections brief; do not add
empty optional sections.

After the summary and any introductory context, use the following section
order: `Parameters`, `Attributes`, `Options`, `Returns`, `Raises`, `Side Effects`,
`Notes`.
Omit sections that do not apply, except those explicitly required below. Do not
add an `Examples` section; usage examples belong only in workflow documentation.

Use these sections as specified:

- `Parameters`: when this section is present, every parameter other than
  implicit `self` or `cls`, with its type and applicable units, default, and
  constraints. For classes, use it for constructor inputs that need a distinct
  explanation; see [Classes and properties](#classes-and-properties) for simple
  state containers;
- `Attributes`: public stored state and properties, identifying read-only
  access where relevant. Omit private backing fields and avoid repeating the
  same descriptions in `Parameters`;
- `Options`: enum members and their behavioral meanings, without type
  annotations. Use this section instead of `Attributes` for enum members;
- `Returns`: required for function, method, and property docstrings, including
  functions that return `None`. State the returned value and type, with shape
  or structure and units where relevant. Keep the entry brief. Module and class
  docstrings do not need this section;
- `Raises`: required when callers can encounter relevant exceptions. Keep each
  entry brief: name the exception and the input or condition that triggers it.
  Include exceptions propagated from helpers when relevant to callers; do not
  repeat implementation details or catalogue every incidental exception;
- `Side Effects`: required for function, method, and property docstrings.
  Briefly state mutations, file I/O, plots, logging, callbacks, or changes to
  external objects, including changes that are the method's main purpose.
  State `None` when there are no side effects. Put overwriting, initialization,
  and clearing of state here, in the method that performs the change. Module
  and class docstrings do not need this section;
- `Notes`: optional usage and interpretation advice not covered by another
  section. Lead with the recommended action when there is one, followed only
  by the rationale needed to follow it or interpret the result. Scientific
  assumptions and normalization can belong here when needed for interpretation.
  Omit field-by-field constructor mechanics and lists of absent behavior.
  Describe state changes in the responsible method's `Side Effects`, not in
  class-level `Notes`.

For example, a class-level `Notes` section can recommend using
`SelectorDragState.start_drag` to initialize position and operation together.
The fact that this replaces existing drag state belongs in that method's
`Side Effects` section.

### Modules

**Describe a module's purpose and intended use.** Explain the task its contents
support and, when useful, the object or workflow that uses them. Avoid making
the summary an inventory of stored fields; document those in the class or
attribute descriptions. Identifying the intended consumer provides orientation;
explain broader coordination between objects in architecture documentation
unless callers need it to use the API.

### Classes and properties

**Document public state once.** Include public properties alongside stored
attributes in `Attributes`, identifying read-only properties where relevant.
Describe the public property rather than listing its private backing field.
For simple state containers, describe field types, defaults, and access in
`Attributes` and explain construction briefly in the class description. Avoid
a separate `Parameters` section that repeats the same fields. Use separate
sections when constructor inputs and public state require distinct explanations.
This does not remove the need to document supported constructor inputs; private
backing fields are excluded from the public state inventory, not automatically
from constructor documentation.

**Give each fact a primary home.** Distribute information across the class and
its members as follows:

- initial attribute defaults and read-only access: the class's `Attributes`;
- the value returned by a property: the property's `Returns`;
- state changes, including overwriting and restoring defaults: the responsible
  method's `Side Effects`;
- recommended initialization: the class description or its `Notes`.

Allow brief repetition when a required section needs it to make sense on its
own. A property's `Returns` should identify the returned value, but need not
repeat its initialization and reset history. Keep a property's own docstring
brief when the class's `Attributes` already explains its public behavior.

### Parameters

**Explain what each parameter specifies or controls.** Describe accepted inputs
and their meaning. Mention conversion or storage only when it affects how
callers supply inputs or use the result. Omit internal repackaging and assignment
details. For example: “Specifies the drag start location, in
``(r_coord, theta_coord)`` order.” Omit lists of operations the function does not
perform. Include a caveat only when it helps the caller choose an input or avoid
a likely mistake.

Document accepted input types and public return or attribute types in their
respective sections.

Do not document an argument as optional unless the signature or implementation
actually accepts its omission. Accepting `None` is a separate property: state
whether `None` is accepted and what it means. A required argument can accept
`None`, and an argument with a default need not accept `None`.

### Docstring illustrations

The following docstrings illustrate two levels of detail for authors applying
this guide. They do not contain usage examples. The function bodies are omitted.

```python
def _isolate_number_from_header_string(string: str) -> float:
    """Read the number after the colon in a Tcl header field.

    Ignore a unit suffix such as ``/A^2`` or `` beads``.

    Returns
    -------
    float
        Numeric value after the colon.

    Raises
    ------
    IndexError
        If the field lacks a colon or value.
    ValueError
        If the value is not numeric.

    Side Effects
    ------------
    None.
    """
```

The public function below needs more context because the choice of input files
and the normalization affect how readers interpret the result.

```python
def aggregate_density_enrichment_scores(
    file_paths: list[str | Path],
) -> tuple[np.ndarray, PolarBinGrid]:
    """Average bead density enrichment across replicas on a shared polar grid.

    Parameters
    ----------
    file_paths : list of str or Path
        Nonempty list of average-count files from ``polarDensityBin``. Use
        the same lipid selection and leaflet across replicas. Each file must
        contain one frame of counts, and all files must use the same grid.

    Returns
    -------
    enrichment : numpy.ndarray
        Dimensionless array indexed by radial bin and then angular bin.
        A value above 1 indicates enrichment relative to the replica-specific
        reference densities.
        NaNs are ignored when averaging each bin. Bins with only NaNs remain NaN.
    grid : PolarBinGrid
        Shared grid geometry from the first file.

    Raises
    ------
    FileNotFoundError
        If an input path does not identify an existing file.
    ValueError
        If the list is empty, a file contains multiple frames, or the grids differ.

    Side Effects
    ------------
    Reads the supplied count files.

    Notes
    -----
    Each replica's average counts are divided by the bin areas and then by the
    expected bead density in that replica's file header. Tcl calculates the
    expected density by dividing the leaflet bead count at the analysis end
    frame by the product of the mean x and y box lengths over the loaded
    trajectory. The mean weights each non-NaN replica value equally regardless
    of trajectory length.
    """
```

### Enums

**Document enum meanings, not their literal values.** Explain how each
option affects behavior in an `Options` section. List member names without
type annotations, followed by brief descriptions using direct verbs and
concrete objects. For example, describe `ADD` as “Add dragged bins to the
existing selection.” Omit underlying strings or numbers already visible in
the declarations, unless callers need those values for a documented task
such as serialization.

## User guides and README files

Organize task-oriented documentation around what the reader is trying to do:

1. State the purpose and prerequisites.
2. Give the shortest complete procedure, with commands and paths in code
   formatting.
3. Explain the settings or choices that require judgment.
4. Show the expected result and the most likely failure or validation check.
5. Link to deeper reference material rather than repeating it.

Use headings that describe the subject or task. Use numbered steps for a
sequence and bullets for independent options. Keep examples copyable: use
explicit placeholders such as `/absolute/path/to/config.tcl`, and say what the
reader must replace. Prefer repository-relative paths in general guidance and
avoid embedding a contributor’s local path.

Configuration references should follow the existing pattern in `README.md`:
describe each setting in terms of its effect, valid values or units, default
behavior, and interactions with related settings. When a rule applies only to
one algorithm or mode, say so directly beside that rule.

When documenting analysis and plotting workflows, distinguish the step that
computes data from the step that visualizes it.
