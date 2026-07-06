# Maintaining the `aleph` fork when the accession scheme changes

This fork adds a `--db-type aleph` mode so MacSyFinder (and DefenseFinder, and
anything else that shells out to `macsyfinder`) runs directly on the lab in-house
**aleph** accession scheme. This document is the contract for keeping the fork
correct when that scheme evolves.

**TL;DR:** almost every scheme change is a one- or two-line edit inside
`macsypy/aleph.py`. Nothing else in `macsypy/` parses an aleph accession — every
other module calls the `aleph.*` helpers. If you keep the `aleph.py` *public API*
stable, the rest of the fork does not move.

---

## 1. Where aleph lives (the whole surface)

### The one file you edit: `macsypy/aleph.py`

Single source of truth (mirrors build_aleph's `core/accession.py`). It owns:

| Symbol | What it is | Edit it when… |
|---|---|---|
| `SEP_HIERARCHY` (`~`) | separator between hierarchy levels | the level separator changes |
| `SEP_REGION` (`@`) | separator before the optional `start-end` region | the region separator changes |
| `ACC_RE` | full v2.4 accession regex (schema check) | **any** field, width, charset, order, or separator changes |
| `N_FEATURE_LEVELS` (`1`) | how many trailing `~`-levels are *per-protein* (excluded from the replicon) | a per-feature trailing level is added/removed |
| `GOLDEN_ACCESSION` | one canonical valid accession, used by tests/docs | the scheme changes (keep it valid) |
| `is_aleph_id(s)` | `bool(ACC_RE.match(s))` | never (derived from `ACC_RE`) |
| `replicon_name(s)` | contig id = all but the last `N_FEATURE_LEVELS` levels | only if the *rule* for "which levels are the replicon" changes beyond a level count |
| `seq_name(s)` | the trailing feature level(s) string | as above |
| `feature_idx(s)` | integer on-contig ordinal (the `\d{5}` after the last `_`) | the feature index moves or changes format |
| `looks_like_aleph(path)` | header sniffer for autodetect (uses `is_aleph_id`) | never (derived) |

### The files you do **not** normally touch (they only *dispatch* on `db_type`)

These call into `aleph.*`; they contain no accession parsing. Leave them alone
unless you are changing the *behaviour* of aleph mode (not the scheme):

- `macsypy/config.py` — `'aleph'` in the `DBType` literal + `_set_db_type` allow-list.
- `macsypy/database.py` — `RepliconDB._fill_aleph_min_max` (uses `aleph.replicon_name`,
  `aleph.feature_idx`, `aleph.seq_name`).
- `macsypy/report.py` — `AlephHMMReport` (uses `aleph.replicon_name`, `aleph.feature_idx`).
- `macsypy/search_genes.py`, `macsypy/profile.py` — report factory `db_type == 'aleph'` branch.
- `macsypy/utils.py` — `get_replicon_names` aleph branch (`aleph.replicon_name`).
- `macsypy/scripts/macsyfinder.py` — `--db-type` choices, the three
  `('gembase', 'ordered_replicon', 'aleph')` dispatch tuples, and the **autodetect**
  block (`aleph.looks_like_aleph` → `config._set_db_type('aleph')`).
- `macsypy/scripts/macsyprofile.py` — standalone tool, aleph branch (`aleph.*`).
- `macsypy/scripts/macsyconfig.py` — `'aleph'` in the interactive `db_type` list.

Grep to confirm the full dispatch surface at any time:

```bash
grep -rn "aleph" macsypy/ | grep -v "macsypy/aleph.py"
```

---

## 2. The `aleph.py` public API contract

Other modules rely on exactly these names and signatures. **Do not rename or
change the signatures** without updating the call sites listed above:

```python
SEP_HIERARCHY: str
SEP_REGION: str
ACC_RE: re.Pattern
N_FEATURE_LEVELS: int
GOLDEN_ACCESSION: str
is_aleph_id(seq_id: str) -> bool
replicon_name(seq_id: str) -> str        # contig identity (grouping key)
seq_name(seq_id: str) -> str             # per-protein tail (stored in genes list)
feature_idx(seq_id: str) -> int          # on-contig ordinal (hit position)
looks_like_aleph(fasta_path, sample=50, threshold=0.8) -> bool
```

Two invariants the rest of the fork assumes:

1. **`replicon_name` is the grouping key** — two proteins on the same contig must
   return byte-identical strings. Clustering (`macsypy/cluster.py`) partitions
   hits by this string.
2. **`feature_idx` is a per-contig ordinal** — used as `hit.position`; distances
   between hits on one contig are `feature_idx` differences. It must be an
   integer and monotonic along the contig. It need **not** be globally unique
   (two contigs may both start at 1) — clustering is always within one replicon.

---

## 3. Change → what to edit (decision table)

| Scheme change | Edit in `aleph.py` | Other files? | Notes |
|---|---|---|---|
| Level separator `~` → something else | `SEP_HIERARCHY` **and** the `~` literals in `ACC_RE` | none | keep them in sync |
| Region separator `@` → something else | `SEP_REGION` **and** the `@` literal in `ACC_RE` | none | |
| Field width / charset (e.g. `species_idx` 3→4 digits, new `genome_type` letter) | `ACC_RE` only | none | structural helpers don't care about widths |
| New field **inside** an existing level (e.g. add a sub-field to the feature level) | `ACC_RE`; check `feature_idx` still finds the index after the last `_` | none | if the index is no longer "last `_`", update `feature_idx` |
| **Add / remove a whole `~`-level that is per-protein** (feature-side) | bump/lower `N_FEATURE_LEVELS`; update `ACC_RE` | none | `replicon_name`/`seq_name` follow the constant |
| **Add / remove a `~`-level that is part of the replicon** (contig-side) | update `ACC_RE`; **no** `N_FEATURE_LEVELS` change (replicon = all-but-last-N) | none | replicon just gets longer/shorter automatically |
| `feature_idx` moves to a different level, or stops being the last `_`-field | `feature_idx` (and `ACC_RE`) | none | this is the one helper with position logic |
| Region format `@start-end` → something else | `ACC_RE`; `replicon_name`/`seq_name`/`feature_idx` all strip on `SEP_REGION` first | none | if region no longer separated by a single char, adjust the `split(SEP_REGION, 1)` in those three |
| Whole scheme replaced / renamed (v3) | rewrite `aleph.py`; keep the public API (§2) | none | dispatch sites unchanged |

The design goal: **the dispatch sites never encode the scheme**, only the
db_type. So the blast radius of a scheme change is `aleph.py` + fixtures.

---

## 4. Keep `ACC_RE` in sync with build_aleph

`ACC_RE` here is a **verbatim copy** of the regex in the lab's
`build_aleph/core/accession.py` (`docs/01_accession_scheme.md`). build_aleph is
upstream truth; this fork is downstream. When the scheme moves:

1. Change it in build_aleph first (its `core/accession.py` + docs).
2. Copy the new `ACC_RE` and separator constants **verbatim** into
   `macsypy/aleph.py`.
3. Re-derive `N_FEATURE_LEVELS` from the new level layout.
4. Update `GOLDEN_ACCESSION` to a currently-valid example.

Do **not** let the two regexes drift — a mismatch means autodetect and gembase
rejection silently misbehave.

---

## 5. Update the tests + fixtures

After any scheme edit:

1. **`tests/test_aleph.py`** — the module-level example accessions
   (`ACC_ESCO`, `ACC_HAL`, …) and the expected `replicon_name` / `feature_idx`
   values. Also the gembase-negative cases in `TestAlephParsing.test_is_aleph_id`
   / `TestGembaseNotDetectedAsAleph` (make sure real gembase ids still fail
   `is_aleph_id`, so autodetect never hijacks a genuine gembase run).
2. Run the aleph tests and the untouched upstream tests:

   ```bash
   python -m pytest tests/test_aleph.py tests/test_RepliconDB.py \
                    tests/test_Report.py tests/test_macsyprofile.py -q
   python -m pytest tests/ -q          # full suite must stay green
   ```

3. **End-to-end smoke** (proves grouping + clustering + serialization, and that
   DefenseFinder still consumes the output). Re-header any protein fasta into the
   new scheme and run:

   ```bash
   macsyfinder --db-type aleph --models-dir tests/data/models --models TFF-SF all \
       --sequence-db <aleph.faa> --out-dir /tmp/aleph_e2e --index-dir /tmp/aleph_idx -w 8
   # check: best_solution_summary.tsv replicon column == first N-… ~-levels,
   #        all_systems.tsv hit_pos == feature_idx.
   ```

4. **Autodetect check** — run the same file with `--db-type gembase`; the log must
   show `overriding db_type 'gembase' -> 'aleph'` and produce identical systems.

5. **Reinstall** the editable package if the version string changed:
   `pip install -e .` (bump `macsypy/__init__.py __version__`, e.g.
   `2.1.4+aleph.2`; the `+aleph.N` local segment still satisfies DefenseFinder's
   `macsyfinder==2.1.4` pin).

---

## 6. Common footguns

- **Editing a dispatch site instead of `aleph.py`.** If you find yourself adding
  a `split('~')` outside `aleph.py`, stop — add/adjust a helper in `aleph.py`
  and call it. That is the whole reason the fork is cheap to maintain.
- **Changing `SEP_*` but not `ACC_RE`** (or vice-versa). They must agree.
- **Making `ACC_RE` too loose.** Autodetect and the "don't hijack gembase" test
  both depend on `ACC_RE` being *specific*. A loose regex will misclassify
  genuine gembase datasets as aleph. Keep the anchored `^…$` and the fixed-width
  fields.
- **Assuming `feature_idx` is globally unique.** It is per-contig. Never use it
  as a cross-replicon key.
- **Forgetting DefenseFinder’s nucleotide path.** DefenseFinder only passes
  `--db-type` through for *protein* input; for *nucleotide* input it runs prodigal
  and forces `gembase`. That path is unaffected by the aleph scheme and needs no
  changes here.
