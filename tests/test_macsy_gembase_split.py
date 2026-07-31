#########################################################################
# MacSyFinder - Detection of macromolecular systems in protein dataset  #
#               using systems modelling and similarity search.          #
# Authors: Sophie Abby, Bertrand Neron                                  #
# Copyright (c) 2014-2024  Institut Pasteur (Paris) and CNRS.           #
# See the COPYRIGHT file for details                                    #
#                                                                       #
# This file is part of MacSyFinder package.                             #
#                                                                       #
# MacSyFinder is free software: you can redistribute it and/or modify   #
# it under the terms of the GNU General Public License as published by  #
# the Free Software Foundation, either version 3 of the License, or     #
# (at your option) any later version.                                   #
#                                                                       #
# MacSyFinder is distributed in the hope that it will be useful,        #
# but WITHOUT ANY WARRANTY; without even the implied warranty of        #
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the          #
# GNU General Public License for more details .                         #
#                                                                       #
# You should have received a copy of the GNU General Public License     #
# along with MacSyFinder (COPYING).                                     #
# If not, see <https://www.gnu.org/licenses/>.                          #
#########################################################################

import tempfile
import shutil
import os
import argparse
import sys
import colorlog
import glob
import unittest
import platform

from tests import MacsyTest
from macsypy.scripts import macsy_gembase_split


class TestSplit(MacsyTest):

    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()
        self.test_dir = os.path.join(self.tmpdir, 'macsyfinder_test_split')
        os.mkdir(self.test_dir)

        self.args = argparse.Namespace()


    def tearDown(self):
        try:
            shutil.rmtree(self.tmpdir)
        except Exception:
            pass
        # some function in macsydata script suppress the traceback
        # but without traceback it's hard to debug test :-(
        sys.tracebacklimit = 1000  # the default value

        logger = colorlog.getLogger('macsypy')
        for h in logger.handlers[:]:
            logger.removeHandler(h)


    def test_functional_split(self):
        gembase = self.find_data('base', 'gembase_short.fa')
        seq_dir = os.path.join(self.test_dir, 'base')
        cmd = f"macsy_gembase_split -o {seq_dir} --mute -qqq {gembase}"
        with self.catch_io(out=True):
            macsy_gembase_split.main(cmd.split()[1:])
            seq_files = sys.stdout.getvalue().strip().split()

        expected_dir = self.find_data('gembase_split')
        expected_out_files = glob.glob(os.path.join(expected_dir, '*.fasta'))

        self.assertSetEqual(set([os.path.basename(f) for f in expected_out_files]),
                            set([os.path.basename(f) for f in seq_files])
                            )
        for file in [os.path.basename(f) for f in expected_out_files]:
            with self.subTest(file):
                expected_seq = os.path.join(expected_dir, file)
                split_seq = os.path.join(seq_dir, file)
                self.assertFileEqual(expected_seq, split_seq)


    def test_functional_split_out_error(self):
        gembase = self.find_data('base', 'gembase_short.fa')
        seq_dir = os.path.join(self.test_dir, 'base')

        ###########################
        # the -o option is a file
        ###########################
        open(seq_dir, 'w').close()
        cmd = f"macsy_gembase_split -o {seq_dir} {gembase}"
        with self.catch_io(out=True):
            # we cannot test the log message here
            # because the logger are init when main is called
            # after that the context is establish
            # so when the wrapper is called the handler cannot be substitute by the fake
            # but we can catch stdout
            with self.assertRaises(IOError):
                macsy_gembase_split.main(args=cmd.split()[1:], log_level='WARNING')
            stdout = sys.stdout.getvalue().strip()
        self.assertEqual(self.remove_red_ansi_color(stdout),
                         f'{seq_dir} is not a directory')
        os.unlink(seq_dir)


    @unittest.skipIf(platform.system() == 'Windows' or os.getuid() == 0, 'Skip test on Windows or if run as root')
    def test_functional_split_out_not_writable(self):
        gembase = self.find_data('base', 'gembase_short.fa')
        seq_dir = os.path.join(self.test_dir, 'base')

        ######################################
        # the -o option is a dir NOT writable
        #####################################

        os.mkdir(seq_dir, mode=0o444)
        cmd = f"macsy_gembase_split -o {seq_dir} {gembase}"
        try:
            with self.catch_io(out=True):
                with self.assertRaises(IOError):
                    macsy_gembase_split.main(args=cmd.split()[1:], log_level='WARNING')
                stdout = sys.stdout.getvalue().strip()
            self.assertEqual(self.remove_red_ansi_color(stdout),
                             f'{seq_dir} is not writable')
        finally:
            shutil.rmtree(seq_dir)

        ######################################
        # the -o option parent is NOT writable
        ######################################
        os.chmod(self.test_dir, mode=0o444)
        with self.catch_io(out=True):
            with self.assertRaises(IOError):
                macsy_gembase_split.main(args=cmd.split()[1:], log_level='WARNING')
            stdout = sys.stdout.getvalue().strip()
        self.assertEqual(self.remove_red_ansi_color(stdout),
                         f"Cannot create {seq_dir} : [Errno 13] Permission denied: '{seq_dir}'")


class TestSplitAleph(MacsyTest):
    """
    Splitting a lab in-house **aleph** dataset: the replicon is the accession's
    first four ``~``-levels, NOT everything before the last ``_`` (that ``_`` sits
    inside the assembly accession, so the gembase rule would merge every ``GCF_*``
    genome into a single file).
    """

    GENOME = "GTDB~B~GCF_000005845"
    OTHER_GENOME = "GTDB~B~GCF_000006725"

    def setUp(self):
        self.tmpdir = tempfile.mkdtemp(prefix='test_split_aleph_')
        self.outdir = os.path.join(self.tmpdir, 'out')

    def tearDown(self):
        shutil.rmtree(self.tmpdir, ignore_errors=True)
        sys.tracebacklimit = 1000
        logger = colorlog.getLogger('macsypy')
        for h in logger.handlers[:]:
            logger.removeHandler(h)

    def _write(self, name, accessions, wrap=None):
        """
        write a mini fasta; `wrap` line-wraps the sequences, as a real
        proteins.faa does (byte-range splitting must not care)
        """
        path = os.path.join(self.tmpdir, name)
        with open(path, 'w') as fh:
            for i, acc in enumerate(accessions, 1):
                fh.write(f">{acc}\n")
                sequence = "M" * (10 * i)
                if wrap:
                    for offset in range(0, len(sequence), wrap):
                        fh.write(sequence[offset: offset + wrap] + "\n")
                else:
                    fh.write(sequence + "\n")
        return path

    @staticmethod
    def _records_of(path):
        """[(accession, sequence), ...] of a fasta, wrapped lines joined"""
        records, acc, seq = [], None, []
        with open(path) as fh:
            for line in fh:
                if line.startswith('>'):
                    if acc is not None:
                        records.append((acc, ''.join(seq)))
                    acc, seq = line[1:].split()[0], []
                else:
                    seq.append(line.strip())
        if acc is not None:
            records.append((acc, ''.join(seq)))
        return records

    @classmethod
    def _accessions_of(cls, path):
        return [acc for acc, _ in cls._records_of(path)]

    def _run(self, path, extra=''):
        cmd = f"macsysplit -o {self.outdir} --mute -qqq {extra} {path}"
        with self.catch_io(out=True):
            macsy_gembase_split.main(cmd.split()[1:], log_level='WARNING')
            return sys.stdout.getvalue().strip().split()

    def test_gembase_replicon_name(self):
        self.assertEqual(macsy_gembase_split.gembase_replicon_name('PSAE001c01_006940'), 'PSAE001c01')
        self.assertEqual(macsy_gembase_split.gembase_replicon_name('GCF_000005845_000010'), 'GCF_000005845')

    def test_group_by_replicon(self):
        index = {f"{self.GENOME}~001~00001": (0, 10),
                 f"{self.GENOME}~002~00001": (10, 20),
                 f"{self.GENOME}~001~00002": (20, 30)}
        aleph_groups = macsy_gembase_split.group_by_replicon(index, db_type='aleph')
        self.assertEqual(list(aleph_groups), [f"{self.GENOME}~001", f"{self.GENOME}~002"])
        # the two ranges of contig 001 are kept, even though they are not contiguous
        self.assertEqual(aleph_groups[f"{self.GENOME}~001"], [(0, 10), (20, 30)])
        # the gembase rule on the same ids collapses everything into one bogus group
        gembase_groups = macsy_gembase_split.group_by_replicon(index, db_type='gembase')
        self.assertEqual(list(gembase_groups), ['GTDB~B~GCF'])

    def test_functional_split_aleph(self):
        accessions = [f"{self.GENOME}~001~00001", f"{self.GENOME}~001~00002",
                      f"{self.GENOME}~002~00001",
                      f"{self.OTHER_GENOME}~001~00001"]
        path = self._write('aleph.faa', accessions)
        seq_files = self._run(path)

        self.assertEqual([os.path.basename(f) for f in seq_files],
                         [f"{self.GENOME}~001.fasta", f"{self.GENOME}~002.fasta",
                          f"{self.OTHER_GENOME}~001.fasta"])
        # one file per contig, each holding exactly its own sequences
        self.assertEqual(self._accessions_of(seq_files[0]), accessions[0:2])
        self.assertEqual(self._accessions_of(seq_files[1]), accessions[2:3])
        self.assertEqual(self._accessions_of(seq_files[2]), accessions[3:4])
        # and NOT the gembase mis-split (one file per assembly-accession prefix)
        self.assertFalse(os.path.exists(os.path.join(self.outdir, 'GTDB~B~GCF.fasta')))

    def test_functional_split_aleph_interleaved(self):
        # aleph carries the position in the accession, so the input is not
        # guaranteed to be grouped by contig
        accessions = [f"{self.GENOME}~001~00003", f"{self.GENOME}~002~00001",
                      f"{self.GENOME}~001~00001", f"{self.GENOME}~002~00002"]
        path = self._write('interleaved.faa', accessions, wrap=13)
        seq_files = self._run(path)
        self.assertEqual(len(seq_files), 2)
        # each record must travel intact with its own sequence, not be shifted
        source = {acc: seq for acc, seq in self._records_of(path)}
        self.assertEqual(self._records_of(seq_files[0]),
                         [(acc, source[acc]) for acc in (f"{self.GENOME}~001~00003",
                                                         f"{self.GENOME}~001~00001")])
        self.assertEqual(self._records_of(seq_files[1]),
                         [(acc, source[acc]) for acc in (f"{self.GENOME}~002~00001",
                                                         f"{self.GENOME}~002~00002")])

    def test_functional_split_forced_db_type(self):
        # an explicit --db-type is honoured (here: the gembase rule on aleph ids,
        # which is exactly what autodetection exists to avoid)
        accessions = [f"{self.GENOME}~001~00001", f"{self.OTHER_GENOME}~001~00001"]
        path = self._write('forced.faa', accessions)
        seq_files = self._run(path, extra='--db-type gembase')
        self.assertEqual([os.path.basename(f) for f in seq_files], ['GTDB~B~GCF.fasta'])

    def test_functional_split_refuses_legacy_aleph(self):
        legacy = ["GTDB~B.act.KUBU001~GCF_000005845.C~001.c~p.001.i_00001",
                  "GTDB~B.act.KUBU001~GCF_000005845.C~001.c~p.001.i_00002"]
        path = self._write('legacy.faa', legacy)
        with self.assertRaises(SystemExit) as ctx:
            self._run(path)
        self.assertIn('RETIRED aleph v2.4', str(ctx.exception))

    def test_functional_split_gembase_still_detected(self):
        # a genuine gembase dataset must keep the gembase behaviour under 'auto'
        gembase = self.find_data('base', 'gembase_short.fa')
        seq_files = self._run(gembase)
        self.assertEqual(sorted(os.path.basename(f) for f in seq_files),
                         ['GCF_000005845.fasta', 'GCF_000006725.fasta',
                          'GCF_000006745.fasta', 'GCF_000006765.fasta'])

    def test_copy_chunk_still_supported(self):
        path = self._write('one.faa', [f"{self.GENOME}~001~00001"])
        out = os.path.join(self.tmpdir, 'copy.fasta')
        os.makedirs(self.outdir, exist_ok=True)
        size = os.path.getsize(path)
        with open(path) as fh:
            macsy_gembase_split.copy_chunk(fh, out, 0, size)
        self.assertFileEqual(path, out)
