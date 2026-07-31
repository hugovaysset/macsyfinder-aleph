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

import sys
import os.path
import argparse
import typing

import colorlog
from collections import OrderedDict


import macsypy
from macsypy import aleph
from macsypy.config import MacsyDefaults

# main() re-binds it (after init_logger) but the module-level default lets the
# functions below be used as a library, without going through main()
_log = colorlog.getLogger('macsypy.split')


def gembase_replicon_name(seq_id: str) -> str:
    """
    in gembase the identifier of fasta sequence follows the following schema:
    <replicon-name>_<seq-name> with eventually '_' inside the <replicon_name>
    but not in the <seq-name>.
    so this allows to group sequences belonging to the same replicon.

    :param seq_id: a gembase sequence identifier
    :return: the replicon name
    """
    return "_".join(seq_id.split('_')[: -1])


#: how to derive a replicon name from a sequence id, per db_type. An aleph
#: accession must NOT be split on '_' — in aleph v2.5 the last '_' sits inside
#: the assembly accession, so the gembase rule would return `GTDB~B~GCF` for
#: `GTDB~B~GCF_043575855~001~00050`, merging every GCF_* genome into one file.
REPLICON_NAME = {'gembase': gembase_replicon_name,
                 'aleph': aleph.replicon_name}


def copy_chunk(fh_in: typing.IO, out: str, start: int, stop: int) -> None:
    """
    Copy file from fh_in to out from position start to stop

    :param fh_in: the source file
    :type fh_in: file like object
    :param out: the destination file name
    :param start: the position to start the copy
    :param stop: the position to end the copy
    """
    copy_chunks(fh_in, out, [(start, stop)])


def copy_chunks(fh_in: typing.IO, out: str, chunks: list[tuple[int, int]]) -> None:
    """
    Copy several [start, stop[ ranges of fh_in into out, in the given order.

    Several ranges (instead of one) is what allows a replicon whose sequences are
    **not contiguous** in the input file to be written correctly — an aleph
    dataset carries the position in the accession and is not guaranteed to be
    sorted by replicon. For a contiguous replicon the result is byte-identical to
    copying the single enclosing range.

    :param fh_in: the source file
    :type fh_in: file like object
    :param out: the destination file name
    :param chunks: the (start, stop) positions to copy
    """
    chunk_size = 1024
    with open(out, 'w') as f_out:
        for start, stop in chunks:
            fh_in.seek(start)
            remaining = stop - start
            while remaining > 0:
                content = fh_in.read(min(remaining, chunk_size))
                if not content:
                    break
                remaining -= len(content)
                f_out.write(content)


def group_by_replicon(seq_index: dict[str: tuple[int, int]],
                      db_type: str = 'gembase') -> dict[str: list[tuple[int, int]]]:
    """
    Group the indexed sequences by the replicon they belong to.

    :param seq_index: the sequences index (see :func:`index_seq`)
    :type seq_index: dict [str seq_id] : (int start, int stop)
    :param db_type: the naming scheme the sequence ids follow, a key of
                    :data:`REPLICON_NAME` ('gembase' or 'aleph')
    :return: replicon name -> the ordered (start, stop) ranges of its sequences,
             in first-occurrence order of the replicons
    :raise KeyError: if db_type is not supported
    """
    replicon_name = REPLICON_NAME[db_type]
    replicons = OrderedDict()
    for seq_id, (start, stop) in seq_index.items():
        replicons.setdefault(replicon_name(seq_id), []).append((start, stop))
    return replicons


def split(seq_index: dict[str: tuple[int, int]], genome_path: str, outdir: str = '.',
          db_type: str = 'gembase') -> list[str]:
    """
    split a file with different replicons (in gembase or aleph format)
    in several files with one replicon per file

    :seq_index: the sequences index
    :type seq_index: dict [str seq_id] : (int start, int stop)
    :param str genome_path: the path to the file to split
    :param str outdir: the path of the directory where to write the replicons
    :param str db_type: the naming scheme the sequence ids follow ('gembase' or
                        'aleph'); it decides how a replicon name is derived
    :return: the list of created replicons files
    :rtype: list of string
    """
    all_seq_files = []
    with open(genome_path, 'r') as fh_in:
        for rep_name, chunks in group_by_replicon(seq_index, db_type=db_type).items():
            seq_file = os.path.normpath(os.path.join(outdir, f"{rep_name}.fasta"))
            _log.info(f"Writing replicon {seq_file}")
            copy_chunks(fh_in, seq_file, chunks)
            all_seq_files.append(seq_file)
    return all_seq_files


def detect_db_type(genome_path: str) -> str:
    """
    Decide which naming scheme the sequence ids of ``genome_path`` follow.

    :param genome_path: the path to the file to split
    :return: 'aleph' if the headers match the aleph accession scheme, 'gembase'
             otherwise (the historical assumption of this tool)
    :raise SystemExit: if the headers follow the RETIRED aleph grammar — splitting
                       those on '_' would silently invent replicons
    """
    if aleph.looks_like_aleph(genome_path):
        return 'aleph'
    if aleph.looks_like_legacy_aleph(genome_path):
        msg = (f"The file '{genome_path}' headers follow the RETIRED aleph "
               f"{aleph.LEGACY_SCHEME_VERSION} accession scheme; this MacSyFinder supports aleph "
               f"{aleph.SCHEME_VERSION} (e.g. '{aleph.GOLDEN_ACCESSION}'). Splitting these ids as "
               f"'gembase' would silently produce wrong replicons. Rebuild the file from a "
               f"{aleph.SCHEME_VERSION} database.")
        _log.critical(msg)
        sys.exit(f"macsysplit: {msg} Run Aborted.")
    return 'gembase'


def index_seq(genome_path: str) -> dict[str: tuple[int, int]]:
    """
    Index the sequence in the file represented by genome_path

    :param str genome_path: the path to a file containing several sequences in fasta format
    :return: the sequences index
    :rtype: dict [str seq_id] : (int start, int stop)
    """
    index = OrderedDict()
    with open(genome_path, 'r') as fh:
        start = None
        _id = None
        line = fh.readline()
        while line:
            if line.startswith('>') and start is not None:
                end = fh.tell() - len(line)
                index[_id] = start, end
                start = end
                _id = line.split()[0][1:]
            elif line.startswith('>'):  # and start is None
                # The first sequence
                start = fh.tell() - len(line)
                _id = line.split()[0][1:]
            line = fh.readline()
        # this is the end of file
        # add the last sequence
        end = fh.tell()
        index[_id] = start, end

    return index


def parse_args(args: list[str]) -> argparse.Namespace:
    """
    :param args: The arguments passed on the command line (without the name of the program)
                 Typically sys.argv[1:]
    :type args: list of string.
    :return: the arguments parsed.
    :rtype: a :class:`argparse.Namespace` object.
    """
    parser = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter,
                                     description="Split a gembase or aleph protein file in several files, "
                                                 "one per replicon.")
    parser.add_argument('genome_path',
                        help='Path to the genomes file (in gembase or aleph format), '
                             'eg : path/to/file.fst or file.fst')

    parser.add_argument('-o', '--outdir',
                        default='.',
                        help='The path to the directory where to write the chunks.')
    parser.add_argument('--db-type',
                        choices=['auto', 'gembase', 'aleph'],
                        default='auto',
                        help='The naming scheme the sequence identifiers follow, which decides how the '
                             'replicon name is derived: "gembase" splits on the last "_", "aleph" on the '
                             '"~"-levels of a lab in-house aleph accession. '
                             'By default ("auto") it is detected from the headers.')
    parser.add_argument("--mute",
                        action='store_true',
                        default=False,
                        help="mute the log on stdout."
                             "(continue to log on macsy_gembase_split.out)")

    verbosity_grp = parser.add_argument_group()
    verbosity_grp.add_argument('-v', '--verbose',
                               action='count',
                               default=0,
                               help='Increase verbosity of output (can be cumulative : -vv)')
    verbosity_grp.add_argument('-q', '--quiet',
                               action='count',
                               default=0,
                               help='Decrease verbosity of output (can be cumulative : -qq)'
                               )
    parsed_args = parser.parse_args(args)
    return parsed_args


def main(args: list[str] | None = None, log_level: int | str | None = None):
    """
    main entry point to macsy_gembase_split

        1. index the file to identify start/end of each sequence
        2. resolve which naming scheme the ids follow (--db-type, 'auto' by default)
        3. use this information to split the file in several files one per replicon

    :param args: the arguments passed on the command line
    :type args: list of str
    :param log_level: the output verbosity
    :type log_level: a positive int or a string among 'DEBUG', 'INFO', 'WARNING', 'ERROR', 'CRITICAL'
    """
    global _log

    args = sys.argv[1:] if args is None else args
    parsed_args = parse_args(args)

    outdir_err = None
    if not os.path.exists(parsed_args.outdir):
        try:
            os.mkdir(parsed_args.outdir)
        except PermissionError as err:
            outdir_err = f"Cannot create {parsed_args.outdir} : {err}"
    elif not os.path.isdir(parsed_args.outdir):
        outdir_err = f"{parsed_args.outdir} is not a directory"
    elif not os.access(parsed_args.outdir, os.W_OK):
        outdir_err = f"{parsed_args.outdir} is not writable"
    if outdir_err:
        log = colorlog.getLogger('macsypy.split')
        stdout_handler = colorlog.StreamHandler(sys.stdout)
        stdout_formatter = colorlog.ColoredFormatter("%(log_color)s%(message)s",
                                                     datefmt=None,
                                                     reset=True,
                                                     log_colors={'CRITICAL': 'bold_red'},
                                                     secondary_log_colors={},
                                                     style='%'
                                                     )
        stdout_handler.setFormatter(stdout_formatter)
        log.addHandler(stdout_handler)
        log.critical(outdir_err)
        sys.tracebacklimit = 0
        raise IOError() from None

    macsypy.init_logger(log_file=os.path.join(parsed_args.outdir, 'macsy_gembase_split.out'),
                        out=not parsed_args.mute)
    _log = colorlog.getLogger('macsypy.split')

    if not log_level:
        # logs are specify from args options
        config = MacsyDefaults()
        log_level = max(config.log_level - (10 * parsed_args.verbose) + (10 * parsed_args.quiet), 1)
        macsypy.logger_set_level(log_level)
    else:
        # used by unit tests to mute or unmute logs
        macsypy.logger_set_level(log_level)

    db_type = parsed_args.db_type
    if db_type == 'auto':
        db_type = detect_db_type(parsed_args.genome_path)
        _log.info(f"Detected '{db_type}' sequence identifiers in {parsed_args.genome_path}")

    idx = index_seq(parsed_args.genome_path)
    replicon_names = split(idx, parsed_args.genome_path, outdir=parsed_args.outdir, db_type=db_type)
    print(' '.join(replicon_names))


if __name__ == '__main__':
    main()
