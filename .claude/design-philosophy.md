# design-philosophy.md — the "why" behind RNAlysis

The principles that should guide every change. When a decision is unclear, resolve it in favor
of these. Companion to [`../CLAUDE.md`](../CLAUDE.md), [`context.md`](context.md), and
[`workflows.md`](workflows.md).

---

## Who we build for

**The target user is a biologist with zero programming experience**, often not a
bioinformatician either. That single fact drives most of what follows: the GUI exists so these
users never touch code; defaults exist so they get correct results without understanding every
knob; transparency exists so they can *report* exactly what their analysis did.

---

## Foundational principles

### 1. Correctness and reliability are paramount
This software is used to make **biological discoveries**. Wrong output is worse than no output.

- **Don't ship a feature you're not sure works.** Confidence comes from tests (TDD) and from
  understanding the method, not from "it ran without error."
- **Results must not change arbitrarily between versions.** A given analysis with given
  parameters should reproduce across releases. Any intentional change to numerical output must
  be justified and documented in `HISTORY.rst`.

### 2. Reproducibility is a promise, not a feature
Pipelines, saved sessions, exported parameters, and the interactive analysis report all exist so
that an analysis can be re-run, audited, and reported exactly.

- **Backward-compatible loading is a hard invariant:** old Pipeline YAMLs, sessions, and
  exported parameter files must keep loading in new versions.
- The auto-generated report captures the full analysis path for transparency and publication.
- **What "same result" means for floats.** Since the Polars 2 upgrade (4.3.1), RNAlysis's lazy
  query plans run on Polars' streaming engine, whose parallel float reductions (sum/mean/std) are
  not bit-reproducible run to run, and whose division is correctly rounded (the old in-memory
  engine multiplied by the reciprocal). Measured drift is a few ULPs (≤ ~6e-16 relative). This was
  an explicit maintainer decision: results must be identical in schema, row order, nulls and every
  non-float value, and floats must agree to a relative tolerance of `1e-12` — test with
  `polars.testing.assert_frame_equal(..., rel_tol=1e-12, abs_tol=0)`, not `.equals()`. Anything
  larger than that is a real behavior change and must be justified in `HISTORY.rst`.

### 3. Reasonable defaults for everything
Every function parameter should have a default that yields a sensible, correct analysis for a
non-expert. Advanced users can override; beginners shouldn't have to. This is the intended
standard for all past and future functions.

### 4. Universality / cross-system compatibility
RNAlysis should "just work" on the machines scientists actually use.

- Supported everywhere: **Windows, macOS, and Linux** (the last often headless **clusters**).
- Two run modes that must both work: **from source** (PyPI) and **frozen** (PyInstaller
  standalone). The frozen environment is why multiprocessing and packaging are handled carefully
  (`FROZEN_ENV`, restricted `PARALLEL_BACKENDS`).
- A user should ideally never have to ask "is this feature supported on my OS?"

### 5. Graphical *and* programmatic parity
The **majority of features must work both in the GUI and in Python scripts.** The API is the
source of truth and the GUI is generated from it — so parity is largely structural, but keep it
that way: don't build GUI-only capabilities that scripts can't reach, and don't add API behavior
that the reflection layer can't express.

### 6. Customization *with* clarity → transparency
Give users a high degree of control over parameters — and document every one — for two reasons:
advanced users can tune analyses, and, more importantly, **fully specified + documented
parameters make analyses transparent and accurately reportable**. A user should be able to say
exactly how GO annotations were fetched, filtered, and tested, which statistic was used, and
what the defaults were.

---

## How the principles show up in the code (so you don't fight them)

- **Type-annotations-as-UI.** Precise `param_typing` annotations are how the GUI is designed and
  how parameter transparency is enforced. Loose annotations = a worse GUI and murkier reporting.
- **Docstrings-as-help.** `:param:` docstrings surface directly to users; they're part of the
  product, not just developer notes.
- **`@readable_name`** turns API methods into human-facing GUI labels — the same operation has
  one name for scripts and a friendly name for the GUI.
- **Deliberate parallelism/packaging choices** exist to satisfy universality across frozen and
  source environments; improve them without regressing either.

### Polars idioms (lazy-first, Polars 2.x)

- **Prefer one lazy plan per operation:** `df.lazy() ... .collect()`, `pl.scan_csv(...)` over
  `read_csv` for files you then transform, `sink_*` for write-only pipelines. Collect once, at a
  real materialization boundary (a filter's row count, `.df`, display, save) — see issue #139.
- **Order is not free under streaming.** Streaming joins, `group_by` and `unpivot` do not keep row
  order. Use `join(..., maintain_order='left')`, `group_by(..., maintain_order=True)`, or an
  explicit `.sort(...)` whenever order reaches the user. Row-wise ops (`filter`, `select`,
  `with_columns`, horizontal reducers) keep order.
- **Never build a frame by `with_columns` onto an empty `pl.DataFrame()`** — it has height 0 in
  Polars 2 and raises `ShapeError`. Collect the columns in a list and `pl.concat(..., how='horizontal')`.
  Likewise, a zero-width `select(...)` has height 0; use `drop(...)` to keep the height.
- **Select columns by dtype with selectors or `DataType` methods** (`cs.numeric()`,
  `dtype.is_numeric()`), never the removed `pl.NUMERIC_DTYPES`/`pl.FLOAT_DTYPES` constants.
- **Membership against a Series is explicit:** `is_in(series.implode())` (plain Python
  collections are fine). Use horizontal reducers (`sum_horizontal`, `max_horizontal`,
  `mean_horizontal`, `concat_list(...).list.*`) instead of row-wise Python; avoid
  `map_elements` and pandas round-trips except where a library requires pandas.
- **Removed in Polars 2 — don't reintroduce:** `GroupBy.count()` (→ `.len(name=...)`), `Expr.apply`,
  `with_row_count`, `melt`, `str.concat`, `join(how='outer')` (→ `'full'`), `join_nulls=`,
  `read_csv(dtypes=)`/`comment_char=`, `collect(streaming=...)` (→ `engine=`),
  `concat(how='horizontal')` with unequal heights (→ `'horizontal_extend'`), `replace(return_dtype=)`
  (→ `replace_strict`). Headerless reads now auto-name columns `column_0, column_1, ...`.

---

## Decision heuristics

- Torn between a clever refactor and a boring, obviously-correct one near analysis output? Pick
  correctness and reproducibility.
- Tempted to change a default? Only if the new default is *more* reasonable for a non-expert and
  doesn't silently change existing users' results.
- Considering an OS- or environment-specific shortcut? Don't — unless it's guarded and the other
  environments still work.
- Adding a parameter? Give it a sensible default, a precise type annotation, and a docstring
  line. All three.
