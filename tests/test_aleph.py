#########################################################################
# MacSyFinder - Detection of macromolecular systems in protein dataset  #
#               using systems modelling and similarity search.          #
#                                                                       #
# Tests for the lab in-house 'aleph' accession-scheme support.          #
#                                                                       #
# This file is part of MacSyFinder package.                             #
#                                                                       #
# MacSyFinder is free software: you can redistribute it and/or modify   #
# it under the terms of the GNU General Public License as published by  #
# the Free Software Foundation, either version 3 of the License, or     #
# (at your option) any later version.                                   #
#########################################################################

import argparse
import ast
import gzip
import itertools
import os
import re
import shutil
import tempfile
import unittest

import colorlog

from macsypy import aleph
from macsypy.config import Config, MacsyDefaults
from macsypy.database import RepliconDB, Indexes, RepliconInfo
from macsypy.report import AlephHMMReport
from macsypy.scripts import macsyfinder, macsyprofile
from macsypy.system import System, AbstractUnordered, RejectedCandidate
from macsypy.utils import get_replicon_names

from tests import MacsyTest


# Real v2.5 accessions, taken from the lab smoke build (tests_2.5/outputs) so the
# fixtures cover every shape the grammar allows and every built sub-DB:
#  - 3-digit replicon_idx (Complete genome), 5-digit (MAG/draft), 6-digit (transcriptome)
#  - domains B, A, E and P (P was rejected by the v2.4 charset [BAEVU])
#  - assembly accessions with many '_' (mOTUs) -> the gembase mis-split trap
#  - the optional '.isoform' suffix, 3-digit and wider
ACC_GTDB = "GTDB~B~GCA_000008885~001~00001"                        # bacterium, complete
ACC_GTDA = "GTDA~A~GCA_000204585~00001~00002"                      # archaeon, 5-digit contig
ACC_EUKP = "EUKP~E~EP00001~000001~00001"                           # eukaryote, 6-digit contig
ACC_EUKP_ISO = "EUKP~E~EP00001~000162~00002.002"                   # alternative isoform
ACC_EUKP_WIDE_ISO = "EUKP~E~EP00083~00056~01000.1000"              # isoform rank > 999
ACC_MOTU = "MOTU~B~JGIG23_1_GA0055041_GENO_10000001~00001~00003"   # 5 '_' in assembly_acc
ACC_MOTA = "MOTA~A~POLT23_1_SAMN37257462_MAG_00000237~00001~00001"
ACC_INPH = "INPH~P~AB626962~001~00042"                             # phage, domain P

ALL_V25 = (ACC_GTDB, ACC_GTDA, ACC_EUKP, ACC_EUKP_ISO, ACC_EUKP_WIDE_ISO,
           ACC_MOTU, ACC_MOTA, ACC_INPH)

# Accessions of the RETIRED v2.4 scheme. This fork must reject them as aleph ids
# *and* recognise them as legacy, so a stale sequence-db is refused instead of
# being mis-parsed as gembase.
LEGACY_ESCO = "GTDB~B.act.KUBU001~GCF_043575855.C~001.c~p.001.i_00050"
LEGACY_HAL = "GTDA~A.hal.MEBA002~GCF_000969985.C~001.c~p.001.i_02277"
LEGACY_NDB = "GTDA~A.ndb.ARSP001~GCA_018304245.M~022.s~p.001.i_00030"
ALL_V24 = (LEGACY_ESCO, LEGACY_HAL, LEGACY_NDB)

# genuine gembase ids: must never match the aleph grammar (autodetect must not
# hijack a real gembase run)
GEMBASE_IDS = ("PSAE001c01_006940", "ESCO030p01_000010", "NC_000913_42",
               "VICH001.B.00001.C001_01397", "GCF_000005845_000010", "foobar")


def _write_fasta(path, accessions_lengths):
    """write a mini protein fasta with the given [(acc, length), ...]"""
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'wt') as fh:
        for acc, length in accessions_lengths:
            fh.write(f">{acc}\n")
            fh.write("M" * length + "\n")


class TestAlephParsing(MacsyTest):

    def test_scheme_version(self):
        self.assertEqual(aleph.SCHEME_VERSION, 'v2.5')
        self.assertEqual(aleph.LEGACY_SCHEME_VERSION, 'v2.4')

    def test_is_aleph_id(self):
        for acc in ALL_V25:
            self.assertTrue(aleph.is_aleph_id(acc), f"{acc} should be a valid aleph v2.5 id")
        # with a region suffix
        self.assertTrue(aleph.is_aleph_id(ACC_GTDB + "@58-369"))
        self.assertTrue(aleph.is_aleph_id(ACC_EUKP_ISO + "@58-369"))
        # genuine gembase ids must NOT match
        for bad in GEMBASE_IDS:
            self.assertFalse(aleph.is_aleph_id(bad), f"{bad} should not match aleph ACC_RE")
        # retired v2.4 ids are NOT aleph ids any more
        for legacy in ALL_V24:
            self.assertFalse(aleph.is_aleph_id(legacy), f"{legacy} is v2.4 and must not match")

    def test_is_aleph_id_every_domain(self):
        for domain in ('B', 'A', 'E', 'V', 'U', 'P'):
            acc = f"GTDB~{domain}~GCF_000005845~001~00050"
            self.assertTrue(aleph.is_aleph_id(acc), f"domain {domain} must be accepted")
        for domain in ('Z', 'b', '1', 'BB'):
            acc = f"GTDB~{domain}~GCF_000005845~001~00050"
            self.assertFalse(aleph.is_aleph_id(acc), f"domain {domain} must be rejected")

    def test_is_aleph_id_malformed(self):
        malformed = (
            "",
            "GTD~B~GCF_000005845~001~00050",              # db tag too short
            "GTDBB~B~GCF_000005845~001~00050",            # db tag too long
            "gtdb~B~GCF_000005845~001~00050",             # db tag lowercase
            "GTDB~B~GCF_000005845.2~001~00050",           # '.' in assembly_acc (unversioned only)
            "GTDB~B~GCF_000005845~01~00050",              # replicon_idx too narrow (<3)
            "GTDB~B~GCF_000005845~0000001~00050",         # replicon_idx too wide (>6)
            "GTDB~B~GCF_000005845~001~0050",              # feature_idx not 5 digits
            "GTDB~B~GCF_000005845~001~000500",            # feature_idx not 5 digits
            "GTDB~B~GCF_000005845~001~00050.01",          # isoform < 3 digits
            "GTDB~B~GCF_000005845~001~00050.0012.3",      # two isoform suffixes
            "GTDB~B~GCF_000005845~001",                   # replicon, not a feature
            "GTDB~B~GCF_000005845~001~00050~00060",       # 6 levels
            "GTDB~B~GCF_000005845~001~00050@58",          # truncated region
            "GTDB~B~GCF_000005845~001~00050@58-",         # truncated region
            "GTDB~B~GCF_000005845~001~00050:58-369",      # v2.2 region separator
            " GTDB~B~GCF_000005845~001~00050",            # leading blank
            "GTDB~B~GCF_000005845~001~00050 ",            # trailing blank
        )
        for bad in malformed:
            self.assertFalse(aleph.is_aleph_id(bad), f"{bad!r} should not match aleph ACC_RE")

    def test_acc_re_groups(self):
        m = aleph.ACC_RE.match(ACC_GTDB + "@58-369")
        self.assertEqual(m.group('db'), 'GTDB')
        self.assertEqual(m.group('domain'), 'B')
        self.assertEqual(m.group('assembly_acc'), 'GCA_000008885')
        self.assertEqual(m.group('replicon_idx'), '001')
        self.assertEqual(m.group('feature_idx'), '00001')
        self.assertIsNone(m.group('isoform'))
        self.assertEqual(m.group('region_start'), '58')
        self.assertEqual(m.group('region_end'), '369')
        # the optional isoform, narrow and wide
        self.assertEqual(aleph.ACC_RE.match(ACC_EUKP_ISO).group('isoform'), '002')
        self.assertEqual(aleph.ACC_RE.match(ACC_EUKP_WIDE_ISO).group('isoform'), '1000')

    def test_is_legacy_aleph_id(self):
        for legacy in ALL_V24:
            self.assertTrue(aleph.is_legacy_aleph_id(legacy), f"{legacy} is a v2.4 id")
        self.assertTrue(aleph.is_legacy_aleph_id(LEGACY_ESCO + "@58-369"))
        # v2.5 and gembase ids are not legacy aleph ids
        for acc in ALL_V25 + GEMBASE_IDS:
            self.assertFalse(aleph.is_legacy_aleph_id(acc), f"{acc} is not a v2.4 id")

    def test_replicon_name(self):
        expected = {
            ACC_GTDB: "GTDB~B~GCA_000008885~001",
            ACC_GTDA: "GTDA~A~GCA_000204585~00001",
            ACC_EUKP: "EUKP~E~EP00001~000001",
            ACC_EUKP_ISO: "EUKP~E~EP00001~000162",
            ACC_EUKP_WIDE_ISO: "EUKP~E~EP00083~00056",
            ACC_MOTU: "MOTU~B~JGIG23_1_GA0055041_GENO_10000001~00001",
            ACC_MOTA: "MOTA~A~POLT23_1_SAMN37257462_MAG_00000237~00001",
            ACC_INPH: "INPH~P~AB626962~001",
        }
        for acc, rep in expected.items():
            with self.subTest(acc=acc):
                self.assertEqual(aleph.replicon_name(acc), rep)
                # a region suffix is stripped before deriving the replicon
                self.assertEqual(aleph.replicon_name(acc + "@58-369"), rep)

    def test_replicon_name_groups_isoforms_together(self):
        # main isoform and alternative isoform of one locus share the replicon
        main = "EUKP~E~EP00001~000162~00002"
        self.assertEqual(aleph.replicon_name(main), aleph.replicon_name(ACC_EUKP_ISO))

    def test_feature_idx(self):
        expected = {
            ACC_GTDB: 1,
            ACC_GTDA: 2,
            ACC_EUKP: 1,
            ACC_EUKP_ISO: 2,           # the '.002' isoform suffix is NOT the index
            ACC_EUKP_WIDE_ISO: 1000,
            ACC_MOTU: 3,               # the '_' inside the assembly must not confuse it
            ACC_MOTA: 1,
            ACC_INPH: 42,
        }
        for acc, idx in expected.items():
            with self.subTest(acc=acc):
                self.assertEqual(aleph.feature_idx(acc), idx)
                self.assertEqual(aleph.feature_idx(acc + "@58-369"), idx)

    def test_feature_idx_isoforms_share_a_position(self):
        # documented semantics: isoforms of one locus map to the same ordinal
        self.assertEqual(aleph.feature_idx("EUKP~E~EP00001~000162~00002"),
                         aleph.feature_idx(ACC_EUKP_ISO))

    def test_feature_idx_rejects_legacy_and_garbage(self):
        # a v2.4 feature level ('p.001.i_00050') must fail LOUDLY, never return a
        # plausible-but-wrong ordinal
        for legacy in ALL_V24:
            with self.subTest(acc=legacy):
                with self.assertRaises(ValueError):
                    aleph.feature_idx(legacy)
        for bad in ("GTDB~B~GCF_000005845~001~abcde", "PSAE001c01_006940", ""):
            with self.subTest(acc=bad):
                with self.assertRaises(ValueError):
                    aleph.feature_idx(bad)

    def test_seq_name(self):
        self.assertEqual(aleph.seq_name(ACC_GTDB), "00001")
        self.assertEqual(aleph.seq_name(ACC_GTDB + "@58-369"), "00001")
        # the isoform suffix stays: it is what distinguishes two records of one locus
        self.assertEqual(aleph.seq_name(ACC_EUKP_ISO), "00002.002")
        self.assertEqual(aleph.seq_name(ACC_EUKP_WIDE_ISO), "01000.1000")
        self.assertNotEqual(aleph.seq_name("EUKP~E~EP00001~000162~00002"),
                            aleph.seq_name(ACC_EUKP_ISO))

    def test_public_api_contract(self):
        # names / attributes the rest of the fork imports (see docs/ALEPH_MAINTENANCE.md)
        for attr in ("SEP_HIERARCHY", "SEP_FIELD", "SEP_REGION", "SCHEME_VERSION",
                     "ACC_RE", "LEGACY_ACC_RE", "LEGACY_SCHEME_VERSION",
                     "N_FEATURE_LEVELS", "GOLDEN_ACCESSION", "GOLDEN_ACCESSION_ISOFORM",
                     "is_aleph_id", "is_legacy_aleph_id", "replicon_name", "seq_name",
                     "feature_idx", "iter_seq_ids", "looks_like_aleph",
                     "looks_like_legacy_aleph"):
            self.assertTrue(hasattr(aleph, attr), f"aleph.{attr} is part of the public API")

    def test_separators(self):
        self.assertEqual(aleph.SEP_HIERARCHY, '~')
        self.assertEqual(aleph.SEP_FIELD, '.')
        self.assertEqual(aleph.SEP_REGION, '@')
        # the constants and ACC_RE must agree
        self.assertEqual(aleph.GOLDEN_ACCESSION.count(aleph.SEP_HIERARCHY), 4)
        self.assertIn(aleph.SEP_HIERARCHY, aleph.ACC_RE.pattern)
        self.assertIn(aleph.SEP_REGION, aleph.ACC_RE.pattern)

    def test_golden_accession_roundtrips(self):
        for golden in (aleph.GOLDEN_ACCESSION, aleph.GOLDEN_ACCESSION_ISOFORM):
            with self.subTest(golden=golden):
                self.assertTrue(aleph.is_aleph_id(golden))
                # replicon (all but last N_FEATURE_LEVELS) + seq_name recompose the whole id
                self.assertEqual(golden,
                                 aleph.replicon_name(golden) + aleph.SEP_HIERARCHY + aleph.seq_name(golden))
        # the isoform golden really carries the optional suffix
        self.assertIsNotNone(aleph.ACC_RE.match(aleph.GOLDEN_ACCESSION_ISOFORM).group('isoform'))
        self.assertIsNone(aleph.ACC_RE.match(aleph.GOLDEN_ACCESSION).group('isoform'))

    def test_replicon_excludes_exactly_n_feature_levels(self):
        # replicon_name must drop precisely N_FEATURE_LEVELS trailing '~'-levels
        for acc in ALL_V25:
            with self.subTest(acc=acc):
                n_total = acc.count(aleph.SEP_HIERARCHY) + 1
                n_rep = aleph.replicon_name(acc).count(aleph.SEP_HIERARCHY) + 1
                self.assertEqual(n_rep, n_total - aleph.N_FEATURE_LEVELS)


class TestAlephSchemeNotDrifted(MacsyTest):
    """
    ``aleph.ACC_RE`` is a verbatim copy of build_aleph's ``core/accession.py``
    (upstream truth, see docs/ALEPH_MAINTENANCE.md §4). When build_aleph sits
    next to this checkout, prove the copy has not drifted.
    """

    @staticmethod
    def _accession_py():
        candidates = []
        env = os.environ.get('BUILD_ALEPH_DIR')
        if env:
            candidates.append(os.path.join(env, 'core', 'accession.py'))
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repo root
        candidates.append(os.path.join(os.path.dirname(here), 'build_aleph', 'core', 'accession.py'))
        for path in candidates:
            if os.path.exists(path):
                return path
        return None

    @staticmethod
    def _extract_acc_re(source):
        """the ACC_RE = re.compile( ... ) block, exec'd in isolation"""
        start = source.index('ACC_RE = re.compile(')
        depth = 0
        for offset, char in enumerate(source[start:], start):
            if char == '(':
                depth += 1
            elif char == ')':
                depth -= 1
                if depth == 0:
                    block = source[start:offset + 1]
                    break
        else:
            raise AssertionError("unbalanced ACC_RE block in build_aleph accession.py")
        namespace = {'re': re}
        exec(block, namespace)
        return namespace['ACC_RE']

    @staticmethod
    def _extract_str_constant(source, name):
        match = re.search(rf'^{name} = ("[^"]*"|\'[^\']*\')', source, flags=re.MULTILINE)
        return ast.literal_eval(match.group(1)) if match else None

    def setUp(self):
        path = self._accession_py()
        if path is None:
            self.skipTest("build_aleph/core/accession.py not found next to this checkout "
                          "(set BUILD_ALEPH_DIR to enable the drift check)")
        with open(path) as fh:
            self.source = fh.read()

    def test_acc_re_identical_to_build_aleph(self):
        upstream = self._extract_acc_re(self.source)
        self.assertEqual(aleph.ACC_RE.pattern, upstream.pattern,
                         "aleph.ACC_RE drifted from build_aleph/core/accession.py:ACC_RE")

    def test_scheme_version_identical_to_build_aleph(self):
        self.assertEqual(aleph.SCHEME_VERSION,
                         self._extract_str_constant(self.source, 'SCHEME_VERSION'))

    def test_separators_identical_to_build_aleph(self):
        for name in ('SEP_HIERARCHY', 'SEP_FIELD', 'SEP_REGION'):
            with self.subTest(name=name):
                self.assertEqual(getattr(aleph, name),
                                 self._extract_str_constant(self.source, name))


class TestAlephHeaderReading(MacsyTest):

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="test_aleph_headers_")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _path(self, name):
        return os.path.join(self.tmp, name)

    def test_iter_seq_ids(self):
        path = self._path("mini.fasta")
        _write_fasta(path, [(ACC_GTDB, 10), (ACC_GTDA, 20)])
        self.assertEqual(list(aleph.iter_seq_ids(path)), [ACC_GTDB, ACC_GTDA])

    def test_iter_seq_ids_gzip(self):
        path = self._path("mini.fasta.gz")
        _write_fasta(path, [(ACC_GTDB, 10), (ACC_GTDA, 20)])
        self.assertEqual(list(aleph.iter_seq_ids(path)), [ACC_GTDB, ACC_GTDA])

    def test_iter_seq_ids_limit(self):
        path = self._path("mini.fasta")
        _write_fasta(path, [(ACC_GTDB, 10), (ACC_GTDA, 20), (ACC_INPH, 30)])
        self.assertEqual(list(aleph.iter_seq_ids(path, limit=2)), [ACC_GTDB, ACC_GTDA])
        self.assertEqual(list(aleph.iter_seq_ids(path, limit=None)),
                         [ACC_GTDB, ACC_GTDA, ACC_INPH])
        self.assertEqual(list(aleph.iter_seq_ids(path, limit=0)), [])

    def test_iter_seq_ids_full_header(self):
        # lab-db fasta headers carry TAB-separated fields after the accession
        path = self._path("tabbed.fasta")
        with open(path, 'w') as fh:
            fh.write(f">{ACC_GTDB}\tD\tATG\tTAA\t190\t255\t21\t-\tb0001\tNP_414542.1\tthr operon leader\n")
            fh.write("MKR\n")
            fh.write(">\n")            # a bare '>' line must be ignored
            fh.write("MKR\n")
            fh.write(f">{ACC_INPH} some description\n")
            fh.write("MKR\n")
        self.assertEqual(list(aleph.iter_seq_ids(path)), [ACC_GTDB, ACC_INPH])

    def test_looks_like_aleph(self):
        path = self._path("aleph.fasta")
        _write_fasta(path, [(acc, 10) for acc in ALL_V25])
        self.assertTrue(aleph.looks_like_aleph(path))
        self.assertFalse(aleph.looks_like_legacy_aleph(path))

    def test_looks_like_aleph_gzip(self):
        path = self._path("aleph.fasta.gz")
        _write_fasta(path, [(acc, 10) for acc in ALL_V25])
        self.assertTrue(aleph.looks_like_aleph(path))

    def test_looks_like_aleph_legacy_file(self):
        path = self._path("legacy.fasta")
        _write_fasta(path, [(acc, 10) for acc in ALL_V24])
        self.assertFalse(aleph.looks_like_aleph(path))
        self.assertTrue(aleph.looks_like_legacy_aleph(path))

    def test_looks_like_aleph_threshold(self):
        # 4 aleph ids + 4 gembase ids = 0.5, below the 0.8 default
        path = self._path("mixed.fasta")
        _write_fasta(path, [(acc, 10) for acc in ALL_V25[:4]] +
                           [(acc, 10) for acc in GEMBASE_IDS[:4]])
        self.assertFalse(aleph.looks_like_aleph(path))
        self.assertTrue(aleph.looks_like_aleph(path, threshold=0.5))
        self.assertFalse(aleph.looks_like_legacy_aleph(path))

    def test_looks_like_aleph_sample(self):
        # only the first `sample` headers are inspected
        path = self._path("head_aleph.fasta")
        _write_fasta(path, [(acc, 10) for acc in ALL_V25] +
                           [(acc, 10) for acc in GEMBASE_IDS])
        self.assertTrue(aleph.looks_like_aleph(path, sample=len(ALL_V25)))
        self.assertFalse(aleph.looks_like_aleph(path))

    def test_looks_like_aleph_unreadable(self):
        # missing file, empty file, and binary junk must answer False, not raise
        self.assertFalse(aleph.looks_like_aleph(self._path("does_not_exist.fasta")))
        self.assertFalse(aleph.looks_like_legacy_aleph(self._path("does_not_exist.fasta")))
        empty = self._path("empty.fasta")
        open(empty, 'w').close()
        self.assertFalse(aleph.looks_like_aleph(empty))
        no_header = self._path("no_header.fasta")
        with open(no_header, 'w') as fh:
            fh.write("MKRISTTITTTITITTGNGAG\n")
        self.assertFalse(aleph.looks_like_aleph(no_header))
        binary = self._path("binary.fasta")
        with open(binary, 'wb') as fh:
            fh.write(b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff\x00\x8b\xde\xad\xbe\xef")
        self.assertFalse(aleph.looks_like_aleph(binary))
        truncated_gz = self._path("truncated.fasta.gz")
        with open(truncated_gz, 'wb') as fh:
            fh.write(b"not gzip at all")
        self.assertFalse(aleph.looks_like_aleph(truncated_gz))


class TestAlephRepliconDB(MacsyTest):

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="test_aleph_")
        # two replicons on the same MAG assembly, feature order deliberately
        # SHUFFLED in the file to prove position comes from the accession, not
        # the fasta rank. Replicon A = contig 00022, replicon B = contig 00023.
        self.rep_a = "GTDA~A~GCA_018304245~00022"
        self.rep_b = "GTDA~A~GCA_018304245~00023"
        self.records = [
            (f"{self.rep_a}~00003", 120),
            (f"{self.rep_b}~00002", 200),
            (f"{self.rep_a}~00001", 90),
            (f"{self.rep_b}~00010", 310),
            (f"{self.rep_a}~00005", 150),
        ]
        self.fasta = os.path.join(self.tmp, "aleph_mini.fasta")
        _write_fasta(self.fasta, self.records)
        self.cfg = self._config(self.fasta)
        Indexes(self.cfg).build(force=True)

    def _config(self, sequence_db, topology_file=None):
        args = argparse.Namespace()
        args.db_type = 'aleph'
        args.sequence_db = sequence_db
        args.models_dir = self.find_data('models')
        args.log_level = 30
        args.out_dir = os.path.join(self.tmp, f"out_{os.path.basename(sequence_db)}")
        os.makedirs(args.out_dir, exist_ok=True)
        if topology_file:
            args.topology_file = topology_file
        return Config(MacsyDefaults(), args)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_replicon_grouping_and_extremes(self):
        db = RepliconDB(self.cfg)
        # exactly the two contigs, keyed by the first four ~-levels
        self.assertIn(self.rep_a, db)
        self.assertIn(self.rep_b, db)
        self.assertEqual(sorted(db.replicon_names()), sorted([self.rep_a, self.rep_b]))

        info_a = db[self.rep_a]
        self.assertIsInstance(info_a, RepliconInfo)
        # min/max are feature_idx extremes (1 and 5), independent of file order
        self.assertEqual(info_a.min, 1)
        self.assertEqual(info_a.max, 5)
        self.assertEqual(len(info_a.genes), 3)
        # genes hold the aleph seq-name (the feature level), not the whole accession
        self.assertEqual([g[0] for g in info_a.genes], ['00003', '00001', '00005'])
        self.assertEqual([g[1] for g in info_a.genes], [120, 90, 150])

        info_b = db[self.rep_b]
        self.assertEqual(info_b.min, 2)
        self.assertEqual(info_b.max, 10)
        self.assertEqual(len(info_b.genes), 2)

    def test_isoforms_share_a_position(self):
        rep = "EUKP~E~EP00001~000162"
        records = [(f"{rep}~00002", 300), (f"{rep}~00002.002", 250), (f"{rep}~00007", 100)]
        fasta = os.path.join(self.tmp, "aleph_isoforms.fasta")
        _write_fasta(fasta, records)
        cfg = self._config(fasta)
        Indexes(cfg).build(force=True)
        db = RepliconDB(cfg)
        self.assertEqual(list(db.replicon_names()), [rep])
        info = db[rep]
        self.assertEqual((info.min, info.max), (2, 7))
        # both isoform records are kept, told apart by their seq-name
        self.assertEqual([g[0] for g in info.genes], ['00002', '00002.002', '00007'])

    def test_topology_file(self):
        topo = os.path.join(self.tmp, "topology.txt")
        with open(topo, 'w') as fh:
            fh.write("# aleph replicon names are the first four ~-levels\n")
            fh.write(f"{self.rep_a} : circular\n")
            fh.write(f"{self.rep_b} : linear\n")
        cfg = self._config(self.fasta, topology_file=topo)
        db = RepliconDB(cfg)
        self.assertEqual(db[self.rep_a].topology, 'circular')
        self.assertEqual(db[self.rep_b].topology, 'linear')

    def test_get_replicon_names(self):
        names = get_replicon_names(self.fasta, 'aleph')
        self.assertEqual(set(names), {self.rep_a, self.rep_b})
        # first-occurrence order, one entry per contig even when interleaved
        self.assertEqual(names, [self.rep_a, self.rep_b])

    def test_get_replicon_names_gzip(self):
        gz = os.path.join(self.tmp, "aleph_mini.fasta.gz")
        _write_fasta(gz, self.records)
        self.assertEqual(get_replicon_names(gz, 'aleph'), [self.rep_a, self.rep_b])

    def test_looks_like_aleph(self):
        self.assertTrue(aleph.looks_like_aleph(self.fasta))

    def test_report_class_selects_feature_idx_position(self):
        # AlephHMMReport._fill_my_db stores feature_idx as the position
        report = AlephHMMReport.__new__(AlephHMMReport)
        report.cfg = self.cfg
        my_db = {rec[0]: None for rec in self.records}
        report._fill_my_db(my_db)
        seqid = f"{self.rep_a}~00005"
        length, position = my_db[seqid]
        self.assertEqual(position, 5)          # feature_idx, not the fasta rank (5th record)
        self.assertEqual(length, 150)
        # the fasta rank and the feature_idx differ for this record set: prove it
        first_seqid = f"{self.rep_a}~00003"
        self.assertEqual(my_db[first_seqid][1], 3)     # rank 1, feature_idx 3
        self.assertEqual(report._get_replicon_name(seqid), self.rep_a)

    def test_macsyprofile_aleph_branch(self):
        # the standalone macsyprofile tool shares the same aleph semantics
        hmm_prof = macsyprofile.HmmProfile.__new__(macsyprofile.HmmProfile)
        hmm_prof.cfg = self.cfg
        db = {rec[0]: None for rec in self.records}
        hmm_prof._fill_my_db(db)
        self.assertEqual(db[f"{self.rep_a}~00005"], (150, 5))
        self.assertEqual(db[f"{self.rep_b}~00010"], (310, 10))
        self.assertEqual(hmm_prof._get_replicon_name(f"{self.rep_b}~00010"), self.rep_b)


class TestGembaseNotDetectedAsAleph(MacsyTest):
    """Regression: a genuine gembase dataset must not be auto-upgraded to aleph."""

    def test_gembase_fixture_not_aleph(self):
        gembase = self.find_data("base", "test_base.fa")
        self.assertFalse(aleph.looks_like_aleph(gembase))
        self.assertFalse(aleph.looks_like_legacy_aleph(gembase))

    def test_gembase_short_fixture_not_aleph(self):
        # ids of the shape GCF_000005845_000010: an underscore-rich gembase id
        gembase = self.find_data("base", "gembase_short.fa")
        self.assertFalse(aleph.looks_like_aleph(gembase))
        self.assertFalse(aleph.looks_like_legacy_aleph(gembase))


class TestAlephFunctional(MacsyTest):
    """
    End-to-end runs of the aleph db_type on a v2.5-headered dataset (real
    hmmsearch). ``tests/data/base/test_3.fasta`` is re-headered so that
    ``feature_idx`` == the fasta rank; an ``ordered_replicon`` run on the
    original file is then the reference the aleph run must reproduce.
    """

    GENOME = "GTDB~B~GCF_000005845"

    def setUp(self):
        self.tmp_dir = tempfile.mkdtemp(prefix="test_aleph_functional_")
        self.index_dir = os.path.join(self.tmp_dir, 'idx')
        os.makedirs(self.index_dir)
        System._id = itertools.count(1)
        AbstractUnordered._id = itertools.count(1)
        RejectedCandidate._id = itertools.count(1)

    def tearDown(self):
        shutil.rmtree(self.tmp_dir, ignore_errors=True)
        # macsyfinder.main adds a handler at each call: drop them again
        logger = colorlog.getLogger('macsypy')
        for handler in logger.handlers[:]:
            logger.removeHandler(handler)

    def _recode(self, name, contig_size=None, template=None):
        """
        re-header tests/data/base/test_3.fasta with aleph accessions.

        :param contig_size: records per contig (None = one single contig)
        :param template: a format string taking `rank`, for the legacy fixture
        :return: (fasta path, {rank: accession})
        """
        src = self.find_data('base', 'test_3.fasta')
        dest = os.path.join(self.tmp_dir, name)
        accessions = {}
        opener = gzip.open if name.endswith('.gz') else open
        with open(src) as fasta_in, opener(dest, 'wt') as fasta_out:
            rank = 0
            for line in fasta_in:
                if line.startswith('>'):
                    rank += 1
                    if template is not None:
                        acc = template.format(rank=rank)
                    elif contig_size is None:
                        acc = f"{self.GENOME}~001~{rank:05d}"
                    else:
                        contig = (rank - 1) // contig_size + 1
                        acc = f"{self.GENOME}~{contig:03d}~{(rank - 1) % contig_size + 1:05d}"
                    accessions[rank] = acc
                    fasta_out.write(f">{acc}\n")
                else:
                    fasta_out.write(line)
        return dest, accessions

    def _run(self, sequence_db, db_type, out_name, extra='', loglevel='ERROR'):
        """
        :param loglevel: forced log level; pass None to keep the configured one
                         (needed when a test inspects macsyfinder.log for a warning)
        """
        out_dir = os.path.join(self.tmp_dir, out_name)
        args = (f"--sequence-db {sequence_db} "
                f"--db-type {db_type} "
                f"--models-dir {self.find_data('models')} "
                "-m functional T12SS-simple-exch "
                f"-o {out_dir} "
                f"--index-dir {self.index_dir} "
                f"{extra}")
        System._id = itertools.count(1)
        RejectedCandidate._id = itertools.count(1)
        macsyfinder.main(args=args.split(), loglevel=loglevel)
        return out_dir

    # MacSyFinder's system-id counter is global and its value is not predictable
    # across runs (upstream's own functional tests exclude it); `used_in` embeds
    # the ids of other systems, so it moves with it.
    VOLATILE_COLUMNS = {'sys_id', 'used_in', 'counterpart'}

    @classmethod
    def _read_tsv_stable(cls, path):
        """rows without the columns that carry the unpredictable system id"""
        return [{k: v for k, v in row.items() if k not in cls.VOLATILE_COLUMNS}
                for row in cls._read_tsv(path)]

    @staticmethod
    def _read_tsv(path):
        rows = []
        with open(path) as fh:
            header = None
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                fields = line.rstrip('\n').split('\t')
                if header is None:
                    header = fields
                    continue
                rows.append(dict(zip(header, fields)))
        return rows

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_matches_ordered_replicon(self):
        aleph_fasta, accessions = self._recode('aleph_one_contig.faa')
        aleph_out = self._run(aleph_fasta, 'aleph', 'aleph_run')
        ordered_out = self._run(self.find_data('base', 'test_3.fasta'),
                                'ordered_replicon', 'ordered_run')

        aleph_rows = self._read_tsv(os.path.join(aleph_out, 'best_solution.tsv'))
        ordered_rows = self._read_tsv(os.path.join(ordered_out, 'best_solution.tsv'))
        self.assertTrue(aleph_rows, "the aleph run found no system at all")
        self.assertEqual(len(aleph_rows), len(ordered_rows))

        # everything but the identifiers must be identical: same genes, same
        # positions (feature_idx == rank by construction), same scores
        volatile = {'replicon', 'hit_id', 'sys_id', 'counterpart', 'used_in'}
        for aleph_row, ordered_row in zip(aleph_rows, ordered_rows):
            with self.subTest(hit=aleph_row['hit_id']):
                self.assertEqual({k: v for k, v in aleph_row.items() if k not in volatile},
                                 {k: v for k, v in ordered_row.items() if k not in volatile})
                # the replicon is the contig accession, and the hit id is the
                # accession whose feature_idx is that position
                self.assertEqual(aleph_row['replicon'], f"{self.GENOME}~001")
                self.assertEqual(aleph_row['hit_id'], accessions[int(aleph_row['hit_pos'])])
                self.assertEqual(aleph.replicon_name(aleph_row['hit_id']), aleph_row['replicon'])

        # the summary lists the contig accession, not the file name
        summary = self._read_tsv(os.path.join(aleph_out, 'best_solution_summary.tsv'))
        self.assertEqual([row['replicon'] for row in summary], [f"{self.GENOME}~001"])

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_autodetect_from_gembase(self):
        # --db-type gembase on aleph data: autodetect must override, otherwise
        # gembase would split on the '_' of GCF_000005845 and merge every contig
        aleph_fasta, _ = self._recode('aleph_one_contig.faa')
        explicit_out = self._run(aleph_fasta, 'aleph', 'explicit_aleph')
        # keep the configured log level so the override warning reaches the log file
        autodetect_out = self._run(aleph_fasta, 'gembase', 'autodetected',
                                   extra='--mute', loglevel=None)

        for file_name in ('best_solution.tsv', 'all_systems.tsv', 'best_solution_summary.tsv'):
            with self.subTest(file_name=file_name):
                # replicon / hit_id / hit_pos are compared here: a gembase parse
                # of these ids would show up as a different replicon column
                self.assertEqual(self._read_tsv_stable(os.path.join(explicit_out, file_name)),
                                 self._read_tsv_stable(os.path.join(autodetect_out, file_name)))
        with open(os.path.join(autodetect_out, 'macsyfinder.log')) as log:
            self.assertIn("overriding db_type 'gembase' -> 'aleph'", log.read())

    def test_autodetect_scope(self):
        # only the db_types that would MIS-PARSE an aleph id are upgraded
        self.assertEqual(macsyfinder.AUTODETECT_ALEPH_FROM, ('gembase', 'ordered_replicon'))
        self.assertNotIn('unordered', macsyfinder.AUTODETECT_ALEPH_FROM)
        self.assertNotIn('aleph', macsyfinder.AUTODETECT_ALEPH_FROM)
        self.assertNotIn(None, macsyfinder.AUTODETECT_ALEPH_FROM)

    def test_legacy_refusal_scope(self):
        # a stale sequence-db is refused only where its ids would be parsed
        self.assertEqual(macsyfinder.REFUSE_LEGACY_ALEPH_FOR, ('aleph', 'gembase'))
        self.assertNotIn('unordered', macsyfinder.REFUSE_LEGACY_ALEPH_FOR)
        self.assertNotIn('ordered_replicon', macsyfinder.REFUSE_LEGACY_ALEPH_FOR)

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_autodetect_from_ordered_replicon(self):
        # ordered_replicon would take the whole file as ONE replicon with
        # fasta-rank positions -> it is upgraded too
        aleph_fasta, _ = self._recode('aleph_two_contigs.faa', contig_size=20)
        explicit_out = self._run(aleph_fasta, 'aleph', 'explicit_aleph')
        autodetect_out = self._run(aleph_fasta, 'ordered_replicon', 'autodetected_ordered',
                                   extra='--mute', loglevel=None)
        self.assertEqual(self._read_tsv_stable(os.path.join(explicit_out, 'best_solution.tsv')),
                         self._read_tsv_stable(os.path.join(autodetect_out, 'best_solution.tsv')))
        with open(os.path.join(autodetect_out, 'macsyfinder.log')) as log:
            self.assertIn("overriding db_type 'ordered_replicon' -> 'aleph'", log.read())

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_unordered_is_honoured(self):
        # 'unordered' derives neither replicon nor position from an id, so an
        # explicit choice must NOT be silently upgraded to aleph (it would change
        # the analysis the user asked for)
        aleph_fasta, _ = self._recode('aleph_unordered.faa', contig_size=20)
        out_dir = self._run(aleph_fasta, 'unordered', 'unordered_run',
                            extra='--mute', loglevel=None)
        with open(os.path.join(out_dir, 'macsyfinder.log')) as log:
            self.assertNotIn('overriding db_type', log.read())
        # unordered output shape: no best solution, an uncomplete-systems report
        self.assertFalse(os.path.exists(os.path.join(out_dir, 'best_solution.tsv')))
        self.assertTrue(os.path.exists(os.path.join(out_dir, 'uncomplete_systems.txt')))

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_two_contigs_gzip(self):
        # 20 records per contig: the hits at rank 2, 3 land on contig 001, the
        # ones at rank 37, 38 on contig 002 -> no cluster may span both
        aleph_fasta, accessions = self._recode('aleph_two_contigs.faa.gz', contig_size=20)
        out_dir = self._run(aleph_fasta, 'gembase', 'two_contigs')   # gz + autodetect

        systems = self._read_tsv(os.path.join(out_dir, 'all_systems.tsv'))
        self.assertTrue(systems, "no system found on the two-contig dataset")
        by_system = {}
        for row in systems:
            self.assertEqual(row['replicon'], aleph.replicon_name(row['hit_id']))
            by_system.setdefault(row['sys_id'], set()).add(row['replicon'])
        for sys_id, replicons in by_system.items():
            with self.subTest(sys_id=sys_id):
                self.assertEqual(len(replicons), 1, "a system spans two contigs")

        # both contigs are reported, gzipped input and all
        summary = self._read_tsv(os.path.join(out_dir, 'best_solution_summary.tsv'))
        self.assertEqual([row['replicon'] for row in summary],
                         [f"{self.GENOME}~001", f"{self.GENOME}~002"])

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_isoform_suffix_does_not_move_positions(self):
        # give EVERY protein an alt-isoform suffix at its own locus: the analysis
        # must be identical to the suffix-less run, and every reported hit_pos must
        # be the feature_idx, never the isoform rank
        plain, _ = self._recode('aleph_plain.faa')
        suffixed, _ = self._recode('aleph_isoforms.faa',
                                   template=f"{self.GENOME}~001~{{rank:05d}}.002")
        plain_out = self._run(plain, 'aleph', 'plain_run')
        suffixed_out = self._run(suffixed, 'aleph', 'isoform_run')

        volatile = self.VOLATILE_COLUMNS | {'hit_id'}
        plain_rows = [{k: v for k, v in row.items() if k not in volatile}
                      for row in self._read_tsv(os.path.join(plain_out, 'best_solution.tsv'))]
        suffixed_rows = [{k: v for k, v in row.items() if k not in volatile}
                         for row in self._read_tsv(os.path.join(suffixed_out, 'best_solution.tsv'))]
        self.assertTrue(plain_rows, "the suffix-less run found no system at all")
        self.assertEqual(plain_rows, suffixed_rows)

        for row in self._read_tsv(os.path.join(suffixed_out, 'best_solution.tsv')):
            with self.subTest(hit=row['hit_id']):
                self.assertRegex(row['hit_id'], r'\.002$')
                # the position is the feature_idx, not the '.002' suffix
                self.assertEqual(int(row['hit_pos']), aleph.feature_idx(row['hit_id']))

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_isoforms_of_one_locus_are_one_position(self):
        # Trick: put two genes of the model on ONE locus, as two isoforms
        # (…~00002 and …~00002.002). They share a feature_idx, so they are one
        # position and cannot pass for two neighbouring genes of a system.
        src = self.find_data('base', 'test_3.fasta')
        dest = os.path.join(self.tmp_dir, 'aleph_collapsed.faa')
        collapsed = f"{self.GENOME}~001~00002.002"
        with open(src) as fasta_in, open(dest, 'w') as fasta_out:
            rank = 0
            for line in fasta_in:
                if line.startswith('>'):
                    rank += 1
                    # rank 2 and rank 3 both carry a hit of the model; make rank 3
                    # an alternative isoform of rank 2's locus
                    acc = collapsed if rank == 3 else f"{self.GENOME}~001~{rank:05d}"
                    fasta_out.write(f">{acc}\n")
                else:
                    fasta_out.write(line)
        # reference run: the same data with the two genes on their own loci
        plain, _ = self._recode('aleph_not_collapsed.faa')
        plain_rows = self._read_tsv(os.path.join(self._run(plain, 'aleph', 'not_collapsed_run'),
                                                 'all_systems.tsv'))
        plain_positions = {row['hit_pos'] for row in plain_rows}
        self.assertTrue(plain_rows, "no system found on the reference run")
        # the two genes the trick collapses really are two hits of that system
        self.assertIn('2', plain_positions)
        self.assertIn('3', plain_positions)

        out_dir = self._run(dest, 'aleph', 'collapsed_run')
        rows = self._read_tsv(os.path.join(out_dir, 'all_systems.tsv'))
        seen = {}
        for row in rows:
            self.assertEqual(int(row['hit_pos']), aleph.feature_idx(row['hit_id']))
            key = (row['sys_id'], row['hit_pos'])
            # two hits of one system may never sit at the same position
            self.assertNotIn(key, seen,
                             f"{row['hit_id']} and {seen.get(key)} are one locus but count twice")
            seen[key] = row['hit_id']
        # one locus, one gene: the two isoforms are never both used, in any system
        used = {row['hit_id'] for row in rows}
        self.assertFalse({f"{self.GENOME}~001~00002", collapsed} <= used,
                         "a system uses both isoforms of locus 2 as two genes")
        for sys_id in {row['sys_id'] for row in rows}:
            at_locus = [row['hit_id'] for row in rows
                        if row['sys_id'] == sys_id and int(row['hit_pos']) == 2]
            self.assertLessEqual(len(at_locus), 1, f"{sys_id} uses both isoforms of locus 2")

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_isoform_rank_is_not_a_position(self):
        # Trick: move a gene far away but give it an isoform suffix whose digits
        # equal the position it used to occupy (…~09000.003 instead of …~00003).
        # Reading the isoform as the position would place it next to its partner
        # again and invent a cluster.
        src = self.find_data('base', 'test_3.fasta')
        dest = os.path.join(self.tmp_dir, 'aleph_decoy.faa')
        decoy = f"{self.GENOME}~001~09000.003"
        with open(src) as fasta_in, open(dest, 'w') as fasta_out:
            rank = 0
            for line in fasta_in:
                if line.startswith('>'):
                    rank += 1
                    acc = decoy if rank == 3 else f"{self.GENOME}~001~{rank:05d}"
                    fasta_out.write(f">{acc}\n")
                else:
                    fasta_out.write(line)
        self.assertEqual(aleph.feature_idx(decoy), 9000)
        out_dir = self._run(dest, 'aleph', 'decoy_run')

        rows = self._read_tsv(os.path.join(out_dir, 'all_systems.tsv'))
        for row in rows:
            self.assertEqual(int(row['hit_pos']), aleph.feature_idx(row['hit_id']))
        decoy_rows = [row for row in rows if row['hit_id'] == decoy]
        for row in decoy_rows:
            # if it is used at all it is at 9000, and never in a cluster with the
            # neighbours of its former position
            self.assertEqual(row['hit_pos'], '9000')
            partners = [other['hit_pos'] for other in rows
                        if other['sys_id'] == row['sys_id'] and other['hit_id'] != decoy]
            self.assertNotIn('2', partners)

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_refuses_legacy_scheme(self):
        legacy_fasta, _ = self._recode(
            'legacy_v24.faa',
            template="GTDB~B.act.KUBU001~GCF_000005845.C~001.c~p.001.i_{rank:05d}")
        for db_type in ('aleph', 'gembase'):
            with self.subTest(db_type=db_type):
                with self.assertRaises(SystemExit) as ctx:
                    self._run(legacy_fasta, db_type, f'legacy_{db_type}')
                msg = str(ctx.exception)
                self.assertIn('RETIRED aleph v2.4', msg)
                self.assertIn(aleph.GOLDEN_ACCESSION, msg)
                self.assertIn(f"as '{db_type}'", msg)

    @unittest.skipIf(not shutil.which('hmmsearch'), 'hmmsearch not found in PATH')
    def test_functional_unordered_accepts_legacy_scheme(self):
        # 'unordered' never parses an accession (no positions, no replicons), so a
        # stale dataset is harmless there and must NOT be refused
        legacy_fasta, _ = self._recode(
            'legacy_v24_unordered.faa',
            template="GTDB~B.act.KUBU001~GCF_000005845.C~001.c~p.001.i_{rank:05d}")
        out_dir = self._run(legacy_fasta, 'unordered', 'legacy_unordered')
        self.assertTrue(os.path.exists(os.path.join(out_dir, 'all_systems.txt')))


if __name__ == '__main__':
    unittest.main()
