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
Support for the lab in-house **aleph v2.4** accession scheme.

An aleph accession is five ``~``-separated hierarchy levels::

    {db}~{domain}.{phylum}.{species}{species_idx}~{assembly_acc}.{genome_type}~{replicon_idx}.{replicon_type}~{biotype}.{isoform}.{completeness}_{feature_idx}[@start-end]

e.g. ``GTDB~B.act.KUBU001~GCF_043575855.C~001.c~p.001.i_00050``.

Gembase assumes ``<replicon-name>_<seq-name>`` and splits on the **last ``_``**.
That mis-parses an aleph id, which uses ``~`` between levels and carries several
``_`` (inside ``GCF_043575855`` and before ``feature_idx``). This module is the
**single source of truth** for aleph parsing; every db_type dispatch site imports
from here rather than re-implementing a split (mirrors build_aleph's
``core/accession.py``).

For MacSyFinder we need two things from an id:

- the **replicon** (contig) it belongs to: the first four ``~``-levels
  (``db~taxonomy~assembly~replicon``). The fifth level is per-protein info and is
  ignored for replicon grouping.
- the protein's **ordinal position on that contig**: the ``feature_idx`` (the
  ``\\d{5}`` after the last ``_``), used as the on-contig rank that drives
  colocalization / clustering.
"""

import re

# Separators (kept in sync with docs/01_accession_scheme.md / build_aleph core.accession)
SEP_HIERARCHY = "~"
SEP_REGION = "@"

# Full v2.4 accession regex — copied verbatim from docs/01_accession_scheme.md.
# Used as a *schema* check (not the bare presence of '~') so a genuine gembase id
# is never mistaken for aleph.
ACC_RE = re.compile(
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

# Number of trailing ``~``-hierarchy levels that carry *per-feature* (per-protein)
# information and are therefore EXCLUDED from the replicon (contig) identity.
# Today the scheme has 5 levels (db ~ taxonomy ~ assembly ~ replicon ~ feature)
# and only the last one is per-feature, so this is 1 and the replicon is "all but
# the last level". If a future scheme adds another trailing per-feature level,
# bump this constant — :func:`replicon_name` / :func:`seq_name` follow it and no
# other module needs touching. See docs/ALEPH_MAINTENANCE.md.
N_FEATURE_LEVELS = 1

# A canonical, currently-valid accession. Tests and the maintenance doc reference
# it; update it in lock-step with ACC_RE when the scheme changes.
GOLDEN_ACCESSION = "GTDB~B.act.KUBU001~GCF_043575855.C~001.c~p.001.i_00050"


def is_aleph_id(seq_id: str) -> bool:
    """
    :param seq_id: a sequence identifier
    :return: True if seq_id is a well-formed aleph v2.4 accession, False otherwise.
    """
    return bool(ACC_RE.match(seq_id))


def replicon_name(seq_id: str) -> str:
    """
    Derive the replicon (contig) an aleph protein belongs to.

    The replicon is every ``~``-level except the last :data:`N_FEATURE_LEVELS`
    (the per-feature tail, ``biotype.isoform.completeness_featureidx``); any
    ``@start-end`` region suffix is dropped first. With the current scheme
    (``N_FEATURE_LEVELS == 1``) this is the first four levels
    ``db~taxonomy~assembly~replicon``.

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
    hierarchy level(s), e.g. ``p.001.i_00050`` for ``...~001.c~p.001.i_00050``.
    Any ``@start-end`` region suffix is stripped.

    This is the aleph analogue of the gembase seq-name; it is stored (with the
    length) in :class:`macsypy.database.RepliconInfo`'s ``genes`` list. Kept here
    so no other module has to know where the level boundary is.

    :param seq_id: an aleph sequence identifier
    :return: the trailing feature-level string
    """
    core = seq_id.split(SEP_REGION, 1)[0]
    levels = core.split(SEP_HIERARCHY)
    return SEP_HIERARCHY.join(levels[-N_FEATURE_LEVELS:])


def feature_idx(seq_id: str) -> int:
    """
    The protein's ordinal position on its contig: the ``feature_idx`` field
    (the ``\\d{5}`` after the last ``_``), as an int.

    ``rsplit('_', 1)`` is safe: the ``_`` inside ``assembly_acc`` (e.g.
    ``GCF_043575855``) live in an earlier ``~``-level, so operating on the last
    ``~``-level isolates the feature.

    :param seq_id: an aleph sequence identifier
    :return: the integer feature index (on-contig ordinal)
    """
    core = seq_id.split(SEP_REGION, 1)[0]
    last_level = core.rsplit(SEP_HIERARCHY, 1)[-1]   # e.g. 'p.001.i_00050'
    return int(last_level.rsplit('_', 1)[-1])


def looks_like_aleph(fasta_path: str, sample: int = 50, threshold: float = 0.8) -> bool:
    """
    Sniff a sequence-db fasta and decide whether its headers follow the aleph
    scheme. Reads at most ``sample`` headers (first whitespace token, ``>``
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
    seen = 0
    matched = 0
    try:
        with open(fasta_path) as fh:
            for line in fh:
                if not line.startswith('>'):
                    continue
                seq_id = line[1:].split(None, 1)[0]
                seen += 1
                if is_aleph_id(seq_id):
                    matched += 1
                if seen >= sample:
                    break
    except OSError:
        return False
    if seen == 0:
        return False
    return (matched / seen) >= threshold
