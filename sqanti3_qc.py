#!/usr/bin/env python
# SQANTI: Structural and Quality Annotation of Novel Transcript Isoforms
# Authors: Lorena de la Fuente, Hector del Risco, Cecile Pereira and Manuel Tardaguila
# Modified by Liz (etseng@pacb.com) as SQANTI2/3 versions
# Modified by Fran (francisco.pardo.palacios@gmail.com) currently as SQANTI3 version (05/15/2020)
# Modified by Pablo (pabloatienzalo@gmail.com)

import os
import shutil
import sys
# Import SQANTI3 modules
from src.qc_argparse import qc_argparse
from src.qc_pipeline import run
from src.parallel import (read_shared_inputs, split_input_run, combine_split_runs, get_split_dir,
                          WorkerKilledError)
from src.commands import KILLED_EXIT_CODE
from src.config import __version__
from src.helpers import get_class_junc_filenames
from src.qc_output import write_table_parquet
from src.argparse_utils import qc_args_validation
from src.logging_config import qc_art, art_logger
from src.module_logging import qc_logger, update_logger
from src.write_parameters import write_qc_parameters

def run_qc(args, genome_dict=None, reference=None):
    """
    Run SQANTI3-QC with parsed arguments. SQANTI-reads calls it in a forked
    process for each sample, with the genome and the parsed reference annotation
    it read once for all of them.

    :param args: arguments parsed by qc_argparse
    :param genome_dict: genome read by read_shared_inputs, or None to read it here
    :param reference: reference annotation parsed by read_shared_inputs, or None
                      to parse it here
    """
    update_logger(qc_logger,args.dir,"qc",args.log_level)

    # Check if the output directory exists, if not create it
    os.makedirs(f"{args.dir}/logs", exist_ok=True)
    args = qc_args_validation(args)
    if not os.path.exists(os.path.join(args.dir,'logs')):
        os.makedirs(os.path.join(args.dir,'logs'))
    write_qc_parameters(args)

    # Running functionality based on the chunks
    qc_logger.info(f"Initialising QC pipeline.")
    
    if args.chunks == 1:
        run(args, genome_dict, reference)

    else:
        SPLIT_ROOT_DIR = get_split_dir(args.dir,args.output)
        if genome_dict is None:
            genome_dict, reference = read_shared_inputs(args)
        split_dirs = split_input_run(args, SPLIT_ROOT_DIR, genome_dict, reference)
        qc_logger.info("Split runs completed. Merging results...")
        combine_split_runs(args,split_dirs,genome_dict)
        qc_logger.info("All runs have been combined.")
        shutil.rmtree(SPLIT_ROOT_DIR)

    if args.isoAnnotLite:
        from src.helpers import get_corr_filenames
        from src.qc_pipeline import run_isoAnnotLite 
        corrGTF, _, _, _ , _ = get_corr_filenames(args.dir,args.output)
        outputClassPath, outputJuncPath = get_class_junc_filenames(args.dir,args.output)
        run_isoAnnotLite(corrGTF, outputClassPath, outputJuncPath, args.output, args.gff3)

    # The tables are converted last, once every step that reads the text has run
    if args.parquet:
        for txt_path in get_class_junc_filenames(args.dir, args.output):
            if os.path.exists(txt_path):
                qc_logger.info(f"Writing {os.path.basename(txt_path)} in Parquet")
                write_table_parquet(txt_path, os.path.splitext(txt_path)[0] + ".parquet")
                os.remove(txt_path)

def main():
    art_logger.info(qc_art())
    args = qc_argparse().parse_args()
    # A chunk killed for lack of memory gives the exit code of a killed process, so that a
    # wrapper can tell it from other errors and retry with more memory
    try:
        run_qc(args)
    except WorkerKilledError as error:
        qc_logger.error(f"{error} Exiting with code {KILLED_EXIT_CODE}")
        sys.exit(KILLED_EXIT_CODE)

if __name__ == "__main__":
    main()