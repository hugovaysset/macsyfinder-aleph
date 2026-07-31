#########################################################################
# MacSyFinder - Detection of macromolecular systems in protein dataset  #
#               using systems modelling and similarity search.          #
#                                                                       #
# Aleph accession-scheme support (lab fork).                            #
#                                                                       #
# This file is part of MacSyFinder package.                             #
#                                                                       #
# MacSyFinder is free software: you can redistribute it and/or modify   #
# it under the terms of the GNU General Public License as published by  #
# the Free Software Foundation, either version 3 of the License, or     #
# (at your option) any later version.                                   #
#########################################################################

"""
Support for the lab in-house **aleph v2.5** accession scheme.

An aleph accession is five ``~``-separated hierarchy levels::

    {db}~{domain}~{assembly_acc}~{replicon_idx}~{feature_idx}[.{isoform}][@start-end]

e.g. ``GTDB~B~GCF_043575855~001~00050`` (and, for a eukaryote alternative
isoform, ``EUKP~E~EP00083~00056~01000.1000``).

v2.5 shortened the string by moving every field that is redundant with, or
retrievable from, the lab-db index parquet out of the accession: the taxonomy
level collapsed to the single ``{domain}`` char, and ``genome_type``,
``replicon_type``, ``biotype`` and ``completeness`` left the assembly, replicon
and feature levels. The retired v2.4 form spelled them all out::

    GTDB~B.act.KUBU001~GCF_043575855.C~001.c~p.001.i_00050   # v2.4, RETIRED

The level *count* did not change (still 5), so the replicon is still "all but
the last level"; what changed is the grammar of every level and, crucially, the
feature level — v2.4's ``p.001.i_00050`` became the bare ``00050`` with an
optional ``.{isoform}`` suffix. There is **no ``_`` in a v2.5 feature level**.

Why MacSyFinder needs its own mode: gembase assumes ``<replicon-name>_<seq-name>``
and splits on the **last ``_``**. On a v2.5 id that ``_`` is the one *inside the
assembly accession*, so ``GTDB~B~GCF_043575855~001~00050`` would be read as
replicon ``GTDB~B~GCF`` — every genome whose assembly accession starts with
``GCF_`` collapsing into a single pseudo-replicon, making unrelated contigs look
colocalized. This module is the **single source of truth** for aleph parsing;
every db_type dispatch site imports from here rather than re-implementing a
split (mirrors build_aleph's ``core/accession.py``).

For MacSyFinder we need two things from an id:

- the **replicon** (contig) it belongs to: the first four ``~``-levels
  (``db~domain~assembly~replicon``). The fifth level is per-protein info and is
  ignored for replicon grouping.
- the protein's **ordinal position on that contig**: the ``feature_idx`` (the
  leading ``\\d{5}`` of the last level, before any ``.isoform``), used as the
  on-contig rank that drives colocalization / clustering.

.. note::
   Alternative isoforms of one locus share a ``feature_idx`` by design
   (``…~00042`` and ``…~00042.012``), so they map to the **same position**.
   :func:`macsypy.cluster.build_clusters` keeps the best-scoring hit per
   position, i.e. one hit per locus — which is what a locus-level ordinal
   means. ``feature_idx`` is monotonic over all features of a replicon (CDS and
   RNA share one numbering), so distinct loci never collide.
"""

import gzip
import re

# Separators (kept in sync with docs/01_accession_scheme.md / build_aleph core.accession)
SEP_HIERARCHY = "~"
SEP_FIELD = "."       # v2.5: sole use is the optional isoform suffix (…00302.012)
SEP_REGION = "@"

#: The accession scheme this module implements — mirrors
#: ``build_aleph/core/accession.py:SCHEME_VERSION``. Bump in lock-step with
#: :data:`ACC_RE`.
SCHEME_VERSION = "v2.5"

# Full v2.5 accession regex — copied verbatim from build_aleph
# core/accession.py (docs/01_accession_scheme.md). Used as a *schema* check
# (not the bare presence of '~') so a genuine gembase id is never mistaken for
# aleph.
ACC_RE = re.compile(
    r'^(?P<db>[A-Z]{4})'
    r'~(?P<domain>[BAEVUP])'
    r'~(?P<assembly_acc>[A-Za-z0-9_]+)'
    r'~(?P<replicon_idx>\d{3,6})'
    r'~(?P<feature_idx>\d{5})'
    r'(?:\.(?P<isoform>\d{3,}))?'
    r'(?:@(?P<region_start>\d+)-(?P<region_end>\d+))?$'
)

# The RETIRED v2.4 grammar. Kept for one purpose only: telling a user who points
# this fork at a pre-v2.5 database that their data is stale, instead of letting
# the ids fall through to the gembase parser and silently produce wrong
# replicons. Never used for parsing — see :func:`looks_like_legacy_aleph`.
LEGACY_ACC_RE = re.compile(
    r'^(?P<db>[A-Z]{4})'
    r'~(?P<domain>[BAEVU])\.'
    r'(?P<phylum>[a-z]{3})\.'
    r'(?P<species>[A-Z]{4})(?P<species_idx>\d{3})'
    r'~(?P<assembly_acc>[A-Za-z0-9_]+)\.(?P<genome_type>[CHSDMATRGOX])'
    r'~(?P<replicon_idx>\d{3,6})\.(?P<replicon_type>[cpmktso])'
    r'~(?P<biotype>[pr])\.'
    r'(?P<isoform>\d{3})\.'
    r'(?P<completeness>[ilrb])'
    r'_(?P<feature_idx>\d{5})'
    r'(?:@(?P<region_start>\d+)-(?P<region_end>\d+))?$'
)

#: Human-readable name of the retired scheme :data:`LEGACY_ACC_RE` describes.
LEGACY_SCHEME_VERSION = "v2.4"

# Number of trailing ``~``-hierarchy levels that carry *per-feature* (per-protein)
# information and are therefore EXCLUDED from the replicon (contig) identity.
# Today the scheme has 5 levels (db ~ domain ~ assembly ~ replicon ~ feature)
# and only the last one is per-feature, so this is 1 and the replicon is "all but
# the last level". If a future scheme adds another trailing per-feature level,
# bump this constant — :func:`replicon_name` / :func:`seq_name` follow it and no
# other module needs touching. See docs/ALEPH_MAINTENANCE.md.
N_FEATURE_LEVELS = 1

# A canonical, currently-valid accession. Tests and the maintenance doc reference
# it; update it in lock-step with ACC_RE when the scheme changes.
GOLDEN_ACCESSION = "GTDB~B~GCF_043575855~001~00050"

# A canonical accession carrying the optional ``.{isoform}`` suffix (the only
# v2.5 field that is not always present). Same maintenance rule as
# :data:`GOLDEN_ACCESSION`.
GOLDEN_ACCESSION_ISOFORM = "EUKP~E~EP00083~00056~01000.1000"


def is_aleph_id(seq_id: str) -> bool:
    """
    :param seq_id: a sequence identifier
    :return: True if seq_id is a well-formed aleph v2.5 accession, False otherwise.
    """
    return bool(ACC_RE.match(seq_id))


def is_legacy_aleph_id(seq_id: str) -> bool:
    """
    :param seq_id: a sequence identifier
    :return: True if seq_id is a well-formed accession of the **retired** aleph
             v2.4 scheme (:data:`LEGACY_ACC_RE`), False otherwise. Such an id is
             *not* parseable by this module; the only use is diagnosing a stale
             sequence-db (see :func:`looks_like_legacy_aleph`).
    """
    return bool(LEGACY_ACC_RE.match(seq_id))


def replicon_name(seq_id: str) -> str:
    """
    Derive the replicon (contig) an aleph protein belongs to.

    The replicon is every ``~``-level except the last :data:`N_FEATURE_LEVELS`
    (the per-feature tail, ``feature_idx[.isoform]``); any ``@start-end`` region
    suffix is dropped first. With the current scheme (``N_FEATURE_LEVELS == 1``)
    this is the first four levels ``db~domain~assembly~replicon``, e.g.
    ``GTDB~B~GCF_043575855~001``.

    Parsing is *structural* (split on ``@`` then ``~``), not regex-based, so it is
    robust to id variants — but callers gate on :func:`is_aleph_id` / db_type.

    :param seq_id: an aleph sequence identifier
    :return: the replicon name
    """
    core = seq_id.split(SEP_REGION, 1)[0]
    levels = core.split(SEP_HIERARCHY)
    return SEP_HIERARCHY.join(levels[:-N_FEATURE_LEVELS])


def seq_name(seq_id: str) -> str:
    """
    The per-protein "seq-name": the trailing :data:`N_FEATURE_LEVELS` (feature)
    hierarchy level(s), e.g. ``00050`` for ``GTDB~B~GCF_043575855~001~00050``, or
    ``01000.1000`` when the accession carries an alternative-isoform suffix.
    Any ``@start-end`` region suffix is stripped.

    This is the aleph analogue of the gembase seq-name; it is stored (with the
    length) in :class:`macsypy.database.RepliconInfo`'s ``genes`` list. Kept here
    so no other module has to know where the level boundary is. Unlike
    :func:`feature_idx` it keeps the isoform suffix, so two isoforms of one locus
    remain distinguishable in that list.

    :param seq_id: an aleph sequence identifier
    :return: the trailing feature-level string
    """
    core = seq_id.split(SEP_REGION, 1)[0]
    levels = core.split(SEP_HIERARCHY)
    return SEP_HIERARCHY.join(levels[-N_FEATURE_LEVELS:])


def feature_idx(seq_id: str) -> int:
    """
    The protein's ordinal position on its contig: the ``feature_idx`` field, as
    an int.

    In v2.5 the feature level is the bare ``\\d{5}`` index followed by an
    OPTIONAL ``.{isoform}`` suffix (``00050`` / ``01000.1000``), so the index is
    the part before the first ``.``. Isoforms of one locus therefore share a
    position, which is the intended locus-level semantics (see the module
    docstring).

    Operating on the last ``~``-level first is what makes this safe: the ``_``
    inside ``assembly_acc`` (e.g. ``GCF_043575855``) lives in an earlier level.

    :param seq_id: an aleph sequence identifier
    :return: the integer feature index (on-contig ordinal)
    :raise ValueError: if the last level does not start with an integer — e.g. a
                       retired v2.4 id (``p.001.i_00050``), which must fail loudly
                       rather than yield a wrong position.
    """
    core = seq_id.split(SEP_REGION, 1)[0]
    last_level = core.rsplit(SEP_HIERARCHY, 1)[-1]   # e.g. '00050' or '01000.1000'
    return int(last_level.split(SEP_FIELD, 1)[0])


def _open_text(path: str):
    """
    Open a (possibly gzipped) text file. ``.gz`` is decided on the extension,
    the same rule as :func:`macsypy.utils.open_compressed` — duplicated here so
    this module stays import-free (``macsypy.utils`` imports *this* module).

    :param path: path to a plain or gzipped text file
    :return: an open text-mode file object
    """
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path)


def iter_seq_ids(fasta_path: str, limit: int | None = None):
    """
    Yield the sequence identifiers of a fasta (the first whitespace-separated
    token of each header, ``>`` stripped), transparently handling gzip.

    The single fasta-header reader for aleph mode: :func:`looks_like_aleph`,
    :func:`looks_like_legacy_aleph` and
    :func:`macsypy.utils._get_aleph_replicon_names` all go through it, so header
    handling (gzip, blank ids) is defined in exactly one place.

    :param fasta_path: path to a (possibly gzipped) fasta
    :param limit: yield at most that many ids (None = read the whole file;
                  ``0`` yields nothing)
    :return: an iterator of sequence ids
    """
    if limit is not None and limit <= 0:
        return
    seen = 0
    with _open_text(fasta_path) as fh:
        for line in fh:
            if not line.startswith('>'):
                continue
            fields = line[1:].split(None, 1)
            if not fields:
                # a bare '>' line: no id to report, and it must not count
                # towards `limit` nor towards a sniffer's denominator
                continue
            yield fields[0]
            seen += 1
            if limit is not None and seen >= limit:
                return


def _fraction_matching(fasta_path: str, predicate, sample: int) -> float | None:
    """
    Fraction of the first ``sample`` sequence ids of ``fasta_path`` satisfying
    ``predicate``.

    :param fasta_path: path to the sequence-db fasta
    :param predicate: a callable str -> bool
    :param sample: max number of headers to inspect
    :return: the fraction in [0, 1], or None if the file is unreadable or holds
             no header at all
    """
    seen = 0
    matched = 0
    try:
        for seq_id in iter_seq_ids(fasta_path, limit=sample):
            seen += 1
            if predicate(seq_id):
                matched += 1
    except (OSError, EOFError, gzip.BadGzipFile, UnicodeDecodeError):
        # unreadable, truncated, or not actually text: not our business to
        # diagnose here — the real reader downstream will report it properly
        return None
    if seen == 0:
        return None
    return matched / seen


def looks_like_aleph(fasta_path: str, sample: int = 50, threshold: float = 0.8) -> bool:
    """
    Sniff a sequence-db fasta and decide whether its headers follow the aleph
    v2.5 scheme. Reads at most ``sample`` headers (first whitespace token, ``>``
    stripped) and returns True iff at least ``threshold`` of them match
    :func:`is_aleph_id`.

    Used for autodetect: it lets ``--db-type gembase`` (or the default) run on
    aleph data without the user having to pass ``--db-type aleph``. The
    ``ACC_RE`` schema check (not a bare ``~`` test) keeps genuine gembase input
    from being mis-detected.

    :param fasta_path: path to the sequence-db fasta
    :param sample: max number of headers to inspect
    :param threshold: fraction of sampled headers that must be aleph ids
    :return: True if the file looks like an aleph dataset
    """
    fraction = _fraction_matching(fasta_path, is_aleph_id, sample)
    return fraction is not None and fraction >= threshold


def looks_like_legacy_aleph(fasta_path: str, sample: int = 50, threshold: float = 0.8) -> bool:
    """
    Same sniff as :func:`looks_like_aleph`, but against the **retired**
    :data:`LEGACY_ACC_RE` (v2.4) grammar.

    A file that answers True here cannot be parsed by this fork: v2.4 ids are
    not aleph ids any more, and handing them to the gembase parser splits on the
    ``_`` before ``feature_idx``, silently inventing replicons. Callers use this
    to abort with an actionable message instead. Rebuild the sequence-db from a
    v2.5 lab-db (or use a fork pinned to v2.4).

    :param fasta_path: path to the sequence-db fasta
    :param sample: max number of headers to inspect
    :param threshold: fraction of sampled headers that must be legacy aleph ids
    :return: True if the file looks like a pre-v2.5 aleph dataset
    """
    fraction = _fraction_matching(fasta_path, is_legacy_aleph_id, sample)
    return fraction is not None and fraction >= threshold
