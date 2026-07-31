# Maintaining the `aleph` fork when the accession scheme changes

This fork adds a `--db-type aleph` mode so MacSyFinder (and DefenseFinder, and
anything else that shells out to `macsyfinder`) runs directly on the lab in-house
**aleph** accession scheme. This document is the contract for keeping the fork
correct when that scheme evolves.

**Current target: aleph v2.5** — `{db}~{domain}~{assembly_acc}~{replicon_idx}~{feature_idx}[.{isoform}][@start-end]`,
e.g. `GTDB~B~GCF_043575855~001~00050`. See §7 for what the v2.4 → v2.5 move
changed here.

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
| `SEP_FIELD` (`.`) | separator before the optional `isoform` suffix | that separator changes |
| `SEP_REGION` (`@`) | separator before the optional `start-end` region | the region separator changes |
| `SCHEME_VERSION` (`v2.5`) | the grammar this module implements; mirrors build_aleph's constant of the same name | every scheme bump |
| `ACC_RE` | full v2.5 accession regex (schema check) | **any** field, width, charset, order, or separator changes |
| `LEGACY_ACC_RE` | the **previous** (retired) grammar, used only to recognise a stale sequence-db and refuse it | every scheme bump: it becomes the grammar you just retired |
| `LEGACY_SCHEME_VERSION` (`v2.4`) | name of the grammar in `LEGACY_ACC_RE` | with `LEGACY_ACC_RE` |
| `N_FEATURE_LEVELS` (`1`) | how many trailing `~`-levels are *per-protein* (excluded from the replicon) | a per-feature trailing level is added/removed |
| `GOLDEN_ACCESSION` | one canonical valid accession, used by tests/docs | the scheme changes (keep it valid) |
| `GOLDEN_ACCESSION_ISOFORM` | canonical accession *with* the optional `.isoform` suffix | as above |
| `is_aleph_id(s)` | `bool(ACC_RE.match(s))` | never (derived from `ACC_RE`) |
| `is_legacy_aleph_id(s)` | `bool(LEGACY_ACC_RE.match(s))` | never (derived) |
| `replicon_name(s)` | contig id = all but the last `N_FEATURE_LEVELS` levels | only if the *rule* for "which levels are the replicon" changes beyond a level count |
| `seq_name(s)` | the trailing feature level(s) string, isoform suffix included | as above |
| `feature_idx(s)` | integer on-contig ordinal — the leading digits of the last level, before an optional `.isoform` | the feature index moves or changes format |
| `iter_seq_ids(path, limit)` | the one fasta-header reader (gzip-transparent) | never (format-agnostic) |
| `looks_like_aleph(path)` | header sniffer for autodetect (uses `is_aleph_id`) | never (derived) |
| `looks_like_legacy_aleph(path)` | header sniffer for the *retired* grammar (uses `is_legacy_aleph_id`) | never (derived) |

### The files you do **not** normally touch (they only *dispatch* on `db_type`)

These call into `aleph.*`; they contain no accession parsing. Leave them alone
unless you are changing the *behaviour* of aleph mode (not the scheme):

- `macsypy/config.py` — `'aleph'` in the `DBType` literal + `_set_db_type` allow-list.
- `macsypy/database.py` — `RepliconDB._fill_aleph_min_max` (uses `aleph.replicon_name`,
  `aleph.feature_idx`, `aleph.seq_name`).
- `macsypy/report.py` — `AlephHMMReport` (uses `aleph.replicon_name`, `aleph.feature_idx`).
- `macsypy/search_genes.py`, `macsypy/profile.py` — report factory `db_type == 'aleph'` branch.
- `macsypy/utils.py` — `get_replicon_names` aleph branch (`aleph.replicon_name`,
  `aleph.iter_seq_ids`).
- `macsypy/scripts/macsyfinder.py` — `--db-type` choices + help, the three
  `('gembase', 'ordered_replicon', 'aleph')` dispatch tuples, the module constants
  `AUTODETECT_ALEPH_FROM` / `REFUSE_LEGACY_ALEPH_FOR`, and the
  **autodetect / stale-scheme** block
  (`aleph.looks_like_aleph` → `config._set_db_type('aleph')`;
  `aleph.looks_like_legacy_aleph` → abort).
- `macsypy/scripts/macsyprofile.py` — standalone tool, aleph branch (`aleph.*`).
- `macsypy/scripts/macsyconfig.py` — `'aleph'` in the interactive `db_type` list.
- `macsypy/scripts/macsy_gembase_split.py` (`macsysplit`) — `REPLICON_NAME`
  (per-db_type replicon rule, aleph entry = `aleph.replicon_name`),
  `detect_db_type` (`aleph.looks_like_aleph` / `looks_like_legacy_aleph`).
- `parallel_macsyfinder.nf` — `'aleph'` in the `--db-type` allow-list and in the
  two "this file must be split per replicon" branches.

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
SEP_FIELD: str
SEP_REGION: str
SCHEME_VERSION: str
ACC_RE: re.Pattern
LEGACY_ACC_RE: re.Pattern
LEGACY_SCHEME_VERSION: str
N_FEATURE_LEVELS: int
GOLDEN_ACCESSION: str
GOLDEN_ACCESSION_ISOFORM: str
is_aleph_id(seq_id: str) -> bool
is_legacy_aleph_id(seq_id: str) -> bool
replicon_name(seq_id: str) -> str        # contig identity (grouping key)
seq_name(seq_id: str) -> str             # per-protein tail (stored in genes list)
feature_idx(seq_id: str) -> int          # on-contig ordinal (hit position)
iter_seq_ids(fasta_path, limit=None) -> Iterator[str]
looks_like_aleph(fasta_path, sample=50, threshold=0.8) -> bool
looks_like_legacy_aleph(fasta_path, sample=50, threshold=0.8) -> bool
```

`tests/test_aleph.py::TestAlephParsing::test_public_api_contract` asserts this
list, so a removal fails the suite.

Three invariants the rest of the fork assumes:

1. **`replicon_name` is the grouping key** — two proteins on the same contig must
   return byte-identical strings. Clustering (`macsypy/cluster.py`) partitions
   hits by this string.
2. **`feature_idx` is a per-contig ordinal** — used as `hit.position`; distances
   between hits on one contig are `feature_idx` differences. It must be an
   integer and monotonic along the contig. It need **not** be globally unique
   (two contigs may both start at 1) — clustering is always within one replicon.
   It is also **not** unique within a contig: v2.5 alternative isoforms of one
   locus share it (`…~00042` and `…~00042.012`), and
   `cluster.build_clusters` keeps the best-scoring hit per position, i.e. one hit
   per locus. That is the intended locus-level semantics.
3. **`feature_idx` fails loudly on a foreign id** — it raises `ValueError` rather
   than returning a plausible-but-wrong ordinal (this is what makes a stale v2.4
   dataset crash instead of silently producing bad clusters).

---

## 3. Change → what to edit (decision table)

| Scheme change | Edit in `aleph.py` | Other files? | Notes |
|---|---|---|---|
| Level separator `~` → something else | `SEP_HIERARCHY` **and** the `~` literals in `ACC_RE` | none | keep them in sync |
| Region separator `@` → something else | `SEP_REGION` **and** the `@` literal in `ACC_RE` | none | |
| Isoform separator `.` → something else | `SEP_FIELD` **and** the `\.` literal in `ACC_RE` | none | `feature_idx` splits on `SEP_FIELD` |
| Field width / charset (e.g. a new `domain` letter, wider `isoform`) | `ACC_RE` only | none | structural helpers don't care about widths |
| New field **inside** an existing level | `ACC_RE`; check `feature_idx` still finds the index at the head of the last level | none | if the index is no longer the leading digits, update `feature_idx` |
| **Add / remove a whole `~`-level that is per-protein** (feature-side) | bump/lower `N_FEATURE_LEVELS`; update `ACC_RE` | none | `replicon_name`/`seq_name` follow the constant |
| **Add / remove a `~`-level that is part of the replicon** (contig-side) | update `ACC_RE`; **no** `N_FEATURE_LEVELS` change (replicon = all-but-last-N) | none | replicon just gets longer/shorter automatically |
| `feature_idx` moves to a different level, or stops being the leading digits of the last one | `feature_idx` (and `ACC_RE`) | none | this is the one helper with position logic |
| Region format `@start-end` → something else | `ACC_RE`; `replicon_name`/`seq_name`/`feature_idx` all strip on `SEP_REGION` first | none | if region no longer separated by a single char, adjust the `split(SEP_REGION, 1)` in those three |
| **Any bump (always)** | `SCHEME_VERSION`, `GOLDEN_ACCESSION`, `GOLDEN_ACCESSION_ISOFORM`, and move the outgoing grammar into `LEGACY_ACC_RE` / `LEGACY_SCHEME_VERSION` | none | the legacy pair is what refuses a stale sequence-db instead of mis-parsing it |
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
   `macsypy/aleph.py`, and mirror `SCHEME_VERSION`.
3. Re-derive `N_FEATURE_LEVELS` from the new level layout.
4. Update `GOLDEN_ACCESSION` / `GOLDEN_ACCESSION_ISOFORM` to currently-valid
   examples, and demote the previous grammar to `LEGACY_ACC_RE`.

Do **not** let the two regexes drift — a mismatch means autodetect and gembase
rejection silently misbehave. `tests/test_aleph.py::TestAlephSchemeNotDrifted`
enforces this automatically: when a `build_aleph/` checkout sits next to this one
(or `$BUILD_ALEPH_DIR` points at it) it parses build_aleph's `accession.py` and
compares `ACC_RE.pattern`, `SCHEME_VERSION` and the separators. It *skips* when
build_aleph is absent, so run the suite on a machine that has both.

---

## 5. Update the tests + fixtures

After any scheme edit:

1. **`tests/test_aleph.py`** — the module-level example accessions
   (`ACC_GTDB`, `ACC_GTDA`, `ACC_EUKP`, `ACC_EUKP_ISO`, `ACC_EUKP_WIDE_ISO`,
   `ACC_MOTU`, `ACC_MOTA`, `ACC_INPH` — real ids from the lab smoke build, one
   per built sub-DB, covering the 3/5/6-digit `replicon_idx` widths and the
   optional isoform) and the expected `replicon_name` / `feature_idx` /
   `seq_name` values. Move the outgoing ids into `ALL_V24` (the legacy fixtures).
   Also keep the gembase-negative cases (`GEMBASE_IDS`,
   `TestGembaseNotDetectedAsAleph`) failing `is_aleph_id`, so autodetect never
   hijacks a genuine gembase run.
2. Run the aleph tests and the untouched upstream tests:

   ```bash
   python -m pytest tests/test_aleph.py tests/test_RepliconDB.py \
                    tests/test_Report.py tests/test_macsyprofile.py -q
   python -m pytest tests/ -q          # full suite must stay green
   ```

3. **End-to-end** — `tests/test_aleph.py::TestAlephFunctional` already runs
   `macsyfinder.main()` with real `hmmsearch` on a re-headered
   `tests/data/base/test_3.fasta` (`feature_idx` == fasta rank), and asserts the
   aleph run reproduces an `ordered_replicon` run row-for-row, that the replicon
   column is the contig accession, that gzipped input works, that no system spans
   two contigs, and that a v2.4 sequence-db is refused. Those tests re-derive
   their fixtures from the accession helpers, so they follow a scheme change for
   free — but re-read the assertions once.
4. **Autodetect check** — covered by
   `test_functional_autodetect_from_gembase` / `..._from_ordered_replicon`
   (log must show `overriding db_type '…' -> 'aleph'`, results identical to an
   explicit `--db-type aleph` run) and by `test_functional_unordered_is_honoured`
   (an explicit `unordered` must *not* be upgraded).
5. **Mutation-check the suite** if you touched the parsing helpers: flip a
   character in `ACC_RE`, revert `feature_idx` to the old grammar, drop the gzip
   branch — each must turn the suite red. (Done for the v2.5 migration: nine
   mutations, all caught.)
6. **Reinstall** the editable package if the version string changed:
   `pip install -e .` (bump `macsypy/__init__.py __version__`, e.g.
   `2.1.4+aleph.3`; the `+aleph.N` local segment still satisfies DefenseFinder's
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
- **Forgetting `LEGACY_ACC_RE` on a bump.** Then a stale sequence-db stops being
  recognised, falls through to gembase, and is *mis-split* instead of refused —
  the exact silent-wrong-result failure this fork exists to prevent.
- **Assuming `feature_idx` is globally unique.** It is per-contig, and within a
  contig it is per-*locus*, not per-record (isoforms share it).
- **Assuming a v2.5 id has no `_`.** It usually has several, inside
  `assembly_acc` (mOTUs ids such as `JGIG23_1_GA0055041_GENO_10000001` carry
  five). Never split an aleph id on `_`.
- **Widening autodetect.** It deliberately covers only `gembase` and
  `ordered_replicon` (`AUTODETECT_ALEPH_FROM`) — the db_types that would
  *mis-parse* an aleph id. `unordered` derives no replicon and no position from
  an id, so overriding it would silently replace the analysis the user asked for.
- **Don't re-add a `_` split to `macsysplit`.** `macsy_gembase_split.py` picks its
  replicon rule from `REPLICON_NAME[db_type]` (`--db-type auto|gembase|aleph`,
  autodetected by default). The gembase rule on aleph ids yields one file per
  *assembly-accession prefix* (`GTDB~B~GCF.fasta`) instead of one per contig.
- **Forgetting DefenseFinder's nucleotide path.** DefenseFinder only passes
  `--db-type` through for *protein* input; for *nucleotide* input it runs prodigal
  and forces `gembase`. That path is unaffected by the aleph scheme and needs no
  changes here.

---

## 7. What the v2.4 → v2.5 migration changed in this fork

For reference, the shape of a typical scheme bump (`2.1.4+aleph.1` →
`2.1.4+aleph.2`):

| Item | v2.4 | v2.5 |
|---|---|---|
| accession | `GTDB~B.act.KUBU001~GCF_043575855.C~001.c~p.001.i_00050` | `GTDB~B~GCF_043575855~001~00050` |
| `ACC_RE` | taxonomy/genome_type/replicon_type/biotype/completeness spelled out; domain charset `[BAEVU]` | domain-only taxonomy, `[BAEVUP]` (phages), optional `.{isoform}` suffix |
| feature level | `p.001.i_00050` (index after the last `_`) | `00050` / `01000.1000` (index before the optional `.`) |
| `feature_idx()` | `rsplit('_', 1)[-1]` — happened to work on a bare index, crashed on an isoform suffix | `split(SEP_FIELD, 1)[0]`, explicit |
| `N_FEATURE_LEVELS` | 1 | 1 (unchanged — still 5 levels) |
| stale-data handling | none: a v2.4 id under `--db-type gembase` was mis-split into replicon `GTDB~B~GCF` | `LEGACY_ACC_RE` + `looks_like_legacy_aleph` → explicit abort |
| autodetect scope | any db_type except `aleph` (including `unordered`) | `AUTODETECT_ALEPH_FROM = ('gembase', 'ordered_replicon')` |
| gzip sequence-db | header sniffing/replicon listing read the file as plain text (returned nothing, or raised `UnicodeDecodeError`) | `aleph.iter_seq_ids` is gzip-transparent |
| `macsysplit` / `parallel_macsyfinder.nf` | gembase-only: an aleph file was split per assembly prefix (`GTDB~B~GCF.fasta`), and `--db-type aleph` was rejected by the pipeline | `--db-type auto\|gembase\|aleph` (autodetected), per-replicon byte ranges so an unsorted file splits correctly, `aleph` accepted by the pipeline |

### Isoform semantics, verified end-to-end

v2.5 is the first grammar where two records can share a `feature_idx`
(`…~00042` and `…~00042.012`). `tests/test_aleph.py` pins the behaviour with three
functional runs, and each was mutation-checked (making `feature_idx` return the
isoform rank turns them red):

| Test | Trick | Required outcome |
|---|---|---|
| `test_functional_isoform_suffix_does_not_move_positions` | every protein carries `.002` | identical analysis to the suffix-less run; `hit_pos == feature_idx` |
| `test_functional_isoforms_of_one_locus_are_one_position` | two genes of one model collapsed onto one locus as two isoforms | no system may use both — one locus is one gene (`cluster.build_clusters` keeps the best hit per position) |
| `test_functional_isoform_rank_is_not_a_position` | a gene moved to `~09000.003`, its isoform digits equal to its former position `3` | position is 9000; it never clusters with the neighbours of position 3 |

The same matrix was run for real with DefenseFinder v3.1.0 models on the MazEF
locus of `GTDB~B~GCA_001799275~00099` (real v2.5 data): found / found / **not**
found / **not** found / found, i.e. no system is invented from an isoform rank.
