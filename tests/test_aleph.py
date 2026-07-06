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

import os
import shutil
import tempfile
import argparse

from macsypy import aleph
from macsypy.config import Config, MacsyDefaults
from macsypy.database import RepliconDB, Indexes, RepliconInfo
from macsypy.report import AlephHMMReport, GembaseHMMReport
from macsypy.utils import get_replicon_names

from tests import MacsyTest


# A couple of real-world aleph accessions (from the user's GTDB archaea set) plus
# an E. coli complete-genome example. Note the several '_' inside each id.
ACC_ESCO = "GTDB~B.act.KUBU001~GCF_043575855.C~001.c~p.001.i_00050"
ACC_HAL = "GTDA~A.hal.MEBA002~GCF_000969985.C~001.c~p.001.i_02277"
ACC_NDB = "GTDA~A.ndb.ARSP001~GCA_018304245.M~022.s~p.001.i_00030"
ACC_THE = "GTDA~A.the.WYSP002~GCA_032249255.M~023.s~p.001.i_00020"


class TestAlephParsing(MacsyTest):

    def test_is_aleph_id(self):
        for acc in (ACC_ESCO, ACC_HAL, ACC_NDB, ACC_THE):
            self.assertTrue(aleph.is_aleph_id(acc), f"{acc} should be a valid aleph id")
        # with a region suffix
        self.assertTrue(aleph.is_aleph_id(ACC_ESCO + "@58-369"))
        # genuine gembase ids must NOT match
        for bad in ("PSAE001c01_006940", "ESCO030p01_000010", "NC_000913_42", "foobar"):
            self.assertFalse(aleph.is_aleph_id(bad), f"{bad} should not match aleph ACC_RE")

    def test_replicon_name(self):
        self.assertEqual(aleph.replicon_name(ACC_ESCO),
                         "GTDB~B.act.KUBU001~GCF_043575855.C~001.c")
        self.assertEqual(aleph.replicon_name(ACC_NDB),
                         "GTDA~A.ndb.ARSP001~GCA_018304245.M~022.s")
        # region suffix is stripped before deriving the replicon
        self.assertEqual(aleph.replicon_name(ACC_ESCO + "@58-369"),
                         "GTDB~B.act.KUBU001~GCF_043575855.C~001.c")

    def test_feature_idx(self):
        # the '_' inside GCF_.../GCA_... must not confuse the feature parse
        self.assertEqual(aleph.feature_idx(ACC_ESCO), 50)
        self.assertEqual(aleph.feature_idx(ACC_HAL), 2277)
        self.assertEqual(aleph.feature_idx(ACC_NDB), 30)
        self.assertEqual(aleph.feature_idx(ACC_THE), 20)
        self.assertEqual(aleph.feature_idx(ACC_ESCO + "@58-369"), 50)

    def test_seq_name(self):
        self.assertEqual(aleph.seq_name(ACC_ESCO), "p.001.i_00050")
        self.assertEqual(aleph.seq_name(ACC_ESCO + "@58-369"), "p.001.i_00050")

    def test_public_api_contract(self):
        # names / attributes the rest of the fork imports (see docs/ALEPH_MAINTENANCE.md)
        for attr in ("SEP_HIERARCHY", "SEP_REGION", "ACC_RE", "N_FEATURE_LEVELS",
                     "GOLDEN_ACCESSION", "is_aleph_id", "replicon_name", "seq_name",
                     "feature_idx", "looks_like_aleph"):
            self.assertTrue(hasattr(aleph, attr), f"aleph.{attr} is part of the public API")

    def test_golden_accession_roundtrips(self):
        g = aleph.GOLDEN_ACCESSION
        self.assertTrue(aleph.is_aleph_id(g))
        # replicon (all but last N_FEATURE_LEVELS) + seq_name recompose the whole id
        self.assertEqual(g,
                         aleph.replicon_name(g) + aleph.SEP_HIERARCHY + aleph.seq_name(g))

    def test_replicon_excludes_exactly_n_feature_levels(self):
        # replicon_name must drop precisely N_FEATURE_LEVELS trailing '~'-levels
        n_total = aleph.GOLDEN_ACCESSION.count(aleph.SEP_HIERARCHY) + 1
        n_rep = aleph.replicon_name(aleph.GOLDEN_ACCESSION).count(aleph.SEP_HIERARCHY) + 1
        self.assertEqual(n_rep, n_total - aleph.N_FEATURE_LEVELS)


def _write_fasta(path, accessions_lengths):
    """write a mini protein fasta with the given [(acc, length), ...]"""
    with open(path, 'w') as fh:
        for acc, length in accessions_lengths:
            fh.write(f">{acc}\n")
            fh.write("M" * length + "\n")


class TestAlephRepliconDB(MacsyTest):

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="test_aleph_")
        # two replicons on the same MAG assembly, feature order deliberately
        # SHUFFLED in the file to prove position comes from the accession, not
        # the fasta rank. Replicon A = contig 022.s, replicon B = contig 023.s.
        self.rep_a = "GTDA~A.ndb.ARSP001~GCA_018304245.M~022.s"
        self.rep_b = "GTDA~A.ndb.ARSP001~GCA_018304245.M~023.s"
        self.records = [
            (f"{self.rep_a}~p.001.i_00003", 120),
            (f"{self.rep_b}~p.001.i_00002", 200),
            (f"{self.rep_a}~p.001.i_00001", 90),
            (f"{self.rep_b}~p.001.i_00010", 310),
            (f"{self.rep_a}~p.001.i_00005", 150),
        ]
        self.fasta = os.path.join(self.tmp, "aleph_mini.fasta")
        _write_fasta(self.fasta, self.records)

        self.args = argparse.Namespace()
        self.args.db_type = 'aleph'
        self.args.sequence_db = self.fasta
        self.args.models_dir = self.find_data('models')
        self.args.log_level = 30
        self.args.out_dir = os.path.join(self.tmp, "out")
        os.mkdir(self.args.out_dir)
        self.cfg = Config(MacsyDefaults(), self.args)
        Indexes(self.cfg).build(force=True)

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

        info_b = db[self.rep_b]
        self.assertEqual(info_b.min, 2)
        self.assertEqual(info_b.max, 10)
        self.assertEqual(len(info_b.genes), 2)

    def test_get_replicon_names(self):
        names = get_replicon_names(self.fasta, 'aleph')
        self.assertEqual(set(names), {self.rep_a, self.rep_b})

    def test_looks_like_aleph(self):
        self.assertTrue(aleph.looks_like_aleph(self.fasta))

    def test_report_class_selects_feature_idx_position(self):
        # AlephHMMReport._fill_my_db stores feature_idx as the position
        report = AlephHMMReport.__new__(AlephHMMReport)
        report.cfg = self.cfg
        my_db = {rec[0]: None for rec in self.records}
        report._fill_my_db(my_db)
        seqid = f"{self.rep_a}~p.001.i_00005"
        length, position = my_db[seqid]
        self.assertEqual(position, 5)          # feature_idx, not the fasta rank
        self.assertEqual(length, 150)
        self.assertEqual(report._get_replicon_name(seqid), self.rep_a)


class TestGembaseNotDetectedAsAleph(MacsyTest):
    """Regression: a genuine gembase dataset must not be auto-upgraded to aleph."""

    def test_gembase_fixture_not_aleph(self):
        gembase = self.find_data("base", "test_base.fa")
        self.assertFalse(aleph.looks_like_aleph(gembase))


if __name__ == '__main__':
    import unittest
    unittest.main()
