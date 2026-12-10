import logging
import os
import sys
import shlex
import shutil
import signal
import subprocess
import platform

from src.module_logging import qc_logger
from src.logging_config import MAIN_LOGGING_CONFIG
from src.config import utilitiesPath

sys.path.insert(0, utilitiesPath)

# Transcripts of the GTF given to gtfToGenePred at a time (about 300 MB of memory)
GENEPRED_PIECE_TRANSCRIPTS = 200_000

# Exit code of a run when one of its processes was killed by SIGKILL, which the kernel sends when
# the job passes its memory limit: that of a shell whose command was killed so (128 + 9), so that
# a wrapper (Nextflow, SLURM...) can retry the run with more memory
KILLED_EXIT_CODE = 128 + signal.SIGKILL


def killed_by_sigkill(exit_code: int | None) -> bool:
    """
    Tell whether a process ended killed by SIGKILL, as the kernel kills one out of memory: Python
    reports it as -9, and a shell that ran it as 137.

    :param exit_code: exit code of the process (returncode or Process.exitcode)
    :return: True if the process was killed by SIGKILL
    """
    result = exit_code in (-signal.SIGKILL, KILLED_EXIT_CODE)

    return result

GMAP_CMD = "gmap --cross-species -n 1 --max-intronlength-middle=2000000 --max-intronlength-ends=2000000 -L 3000000 -f samse -t {cpus} -D {dir} -d {name} -z sense_force {i} > {o}"
# -G 2000000 matches GMAP's max intron length. With minimap2's 200 kb default, transcripts with
# longer introns are split into supplementary alignments (issue #216).
MINIMAP2_OPTIONS = "--secondary=no -C5 -uf -G 2000000"
# The preset (--minimap2_preset) goes first, because minimap2 resets every option given before -x.
# {extra} holds --minimap2_args: they go after the default options, so they can change them
MINIMAP2_CMD = "minimap2 -ax {preset} " + MINIMAP2_OPTIONS + "{extra} -t {cpus} {g} {i} > {o}"
# Options that --minimap2_args cannot hold, because SQANTI3 sets them: threads (-t), output (-o),
# index (-d), preset (-x, see --minimap2_preset) and PAF output (-c, --paf-no-hit)
MINIMAP2_RESERVED_SHORT = "todxc"
MINIMAP2_RESERVED_LONG = ["--paf-no-hit"]
DESALT_CMD = "deSALT aln {dir} {i} -t {cpus} -x ccs -o {o}"
ULTRA_CMD = "uLTRA pipeline {g} {a} {i} {o_dir} --t {cpus} --prefix {prefix} --isoseq"

# GTF - Platform-specific binary selection
def _get_gtftogenepred_binary():
    """
    Select the correct gtfToGenePred binary based on the platform.
    Supports Linux and macOS (Darwin). Raises an error for unsupported platforms.
    """
    system = platform.system()
    if system == "Linux":
        binary_name = "gtfToGenePred-linux-x86_64"
    elif system == "Darwin":
        binary_name = "gtfToGenePred-darwin-x86_64"
    else:
        raise OSError(f"Unsupported platform: {system}. gtfToGenePred binary is only available for Linux and macOS.")

    binary_path = os.path.join(utilitiesPath, binary_name)
    if not os.path.exists(binary_path):
        raise FileNotFoundError(f"gtfToGenePred binary not found at {binary_path}")

    return binary_path

GTF2GENEPRED_PROG = _get_gtftogenepred_binary()
GFFREAD_PROG = "gffread"
SAMTOOLS_PROG = "samtools"

# Rscript QC
RSCRIPTPATH = shutil.which('Rscript')
RSCRIPT_QC_REPORT = os.path.join(utilitiesPath,"report_qc","SQANTI3_report.R")
RSCRIPT_TUSCO_REPORT = os.path.join(utilitiesPath,"report_qc","TUSCO_report.R")

# Rscript filter
RSCRIPT_FILTER_REPORT = os.path.join(utilitiesPath,"report_filter","SQANTI3_filter_report.R")
RSCRIPT_ML = os.path.join(utilitiesPath,"filter","SQANTI3_MLfilter.R")

#Rscript rescue
RESCUE_RANDOM_FOREST = os.path.join(utilitiesPath, "rescue","run_randomforest_on_reference.R")

# IsoAnnot

ISOANNOT_PROG =  os.path.join(utilitiesPath, "IsoAnnotLite_SQ3.py")

# PYTHONPATH
PYTHONPATH = shutil.which('python')

def split_minimap2_args(minimap2_args: str) -> list[str]:
    """
    Split the extra minimap2 arguments of --minimap2_args, as a shell would, and check that
    none of them is an option that SQANTI3 sets itself.

    :param minimap2_args: the arguments as one string, e.g. "-ub --junc-bed introns.bed"
    :return: the arguments as a list
    :raises ValueError: if the quotes are unbalanced or an argument is a reserved option
    """
    result = shlex.split(minimap2_args)
    reserved = [arg for arg in result
                if arg.split("=")[0] in MINIMAP2_RESERVED_LONG
                or (arg.startswith("-") and not arg.startswith("--")
                    and arg[1:2] != "" and arg[1] in MINIMAP2_RESERVED_SHORT)]
    if reserved:
        raise ValueError(f"--minimap2_args cannot hold {', '.join(reserved)}: SQANTI3 sets the threads "
                         f"(-t), output (-o), index (-d), preset (-x, use --minimap2_preset) and the "
                         f"SAM output format (-c, --paf-no-hit) of minimap2")

    return result

def minimap2_index_command(preset: str, minimap2_args: str, cpus: int, genome: str,
                           index: str) -> list[str]:
    """
    Build the command that writes the minimap2 index (.mmi) of a genome with the same options
    used to align, so the options that change the index (e.g. -k, -w, -I) are kept.

    :param preset: minimap2 preset (--minimap2_preset)
    :param minimap2_args: extra minimap2 arguments (--minimap2_args)
    :param cpus: threads for minimap2
    :param genome: genome FASTA file
    :param index: index file to write
    :return: the command as an argv list
    :raises ValueError: if minimap2_args is not valid (see split_minimap2_args)
    """
    result = (["minimap2", "-x", preset] + MINIMAP2_OPTIONS.split()
              + split_minimap2_args(minimap2_args)
              + ["-t", str(cpus), "-d", index, genome])

    return result

def get_aligner_command(aligner_choice, genome, isoforms, annotation, 
                        outdir, corrSAM, n_cpu, gmap_index,logger=qc_logger,
                        minimap2_preset="splice", minimap2_args="", minimap2_index=None):
    # Even though the speed does not change form the ifelse, this is cleaner
    match aligner_choice:
        case "gmap":
            logger.info("****Aligning reads with GMAP...")
            cmd = GMAP_CMD.format(
                cpus=n_cpu,
                dir=os.path.dirname(gmap_index),
                name=os.path.basename(gmap_index),
                i=isoforms,
                o=corrSAM,
            )
        case "minimap2":
            logger.info("****Aligning reads with Minimap2...")
            extra = "".join(" " + shlex.quote(arg) for arg in split_minimap2_args(minimap2_args))
            # A prebuilt index (--minimap2_index) replaces the genome FASTA for the alignment only
            cmd = MINIMAP2_CMD.format(
                preset=minimap2_preset,
                extra=extra,
                cpus=n_cpu,
                g=minimap2_index if minimap2_index else genome,
                i=isoforms,
                o=corrSAM,
            )
        case "deSALT":
            logger.info("****Aligning reads with deSALT...")
            cmd = DESALT_CMD.format(
                cpus=n_cpu,
                dir=gmap_index,
                i=isoforms,
                o=corrSAM,
            )
        case "uLTRA":
            logger.info("****Aligning reads with uLTRA...")
            cmd = ULTRA_CMD.format(
                cpus=n_cpu,
                prefix="../" + os.path.splitext(os.path.basename(corrSAM))[0],
                g=genome,
                a=annotation,
                i=isoforms,
                o_dir=outdir + "/uLTRA_out/",
            )
        case _:
            logger.error(f"Unsupported aligner choice: {aligner_choice}")
            raise ValueError()
    return cmd

# TransDecoder2
def run_td2(corrFASTA, orf_input, psauron_thr, threads):
    """
    Runs the TD2 ORF prediction tool on the corrected FASTA file.
    """
    # Initial setup
    sqanti_path = os.path.dirname(corrFASTA)

    if orf_input is None:
        orf_input = corrFASTA
    qc_logger.info(f"Running TD2 ORF search on {orf_input}...")
    td2_path = os.path.join(sqanti_path, "TD2")
    orf_output = os.path.join(td2_path, f"{os.path.basename(orf_input)}.TD2.pep")

    # First we run the ORF search
    search_cmd = f"TD2.LongOrfs -t {corrFASTA} -O {td2_path} -S --threads {threads}"
    logFile = f"{sqanti_path}/logs/TD2_LongOrfs.log"
    run_command(search_cmd, qc_logger, logFile, description="TD2 ORF search")

    # Now the actual prediction
    longest_orfs = os.path.join(td2_path, "longest_orfs.pep")
    if os.path.exists(orf_output):
        qc_logger.info(f"{orf_output} already exists. Using it.")
    elif not os.path.exists(longest_orfs) or os.path.getsize(longest_orfs) == 0:
        # No ORF candidate (e.g. a chunk with only short isoforms): TD2.Predict would fail
        # without its inputs, so no ORF is predicted and the isoforms are non-coding
        qc_logger.warning(f"TD2 found no ORF candidates in {corrFASTA}; skipping TD2 ORF prediction.")
        open(orf_output, 'w').close()
    else:
        qc_logger.info(f"Running TD2 ORF prediction on {orf_input}...")
        predict_cmd = f"cd {td2_path}; TD2.Predict -t {corrFASTA} -O ./ -P {psauron_thr} --retain-long-orfs-mode strict"
        logFile = f"{sqanti_path}/logs/TD2_Predict.log"
        run_command(predict_cmd, qc_logger, logFile, description="TD2 ORF prediction")
    
    # get the name of the output file
    return orf_output

def get_genepred_name(corrGTF: str) -> str:
    """
    The genePred of the corrected isoforms, next to their GTF.

    :param corrGTF: corrected GTF
    :return: path of the genePred
    """
    result = os.path.splitext(corrGTF)[0] + ".genePred"

    return result

def GTF_to_genePred(corrGTF):
    """
    Converts a GTF file to a genePred file.

    gtfToGenePred holds the whole GTF in memory (about 1.5 KB per transcript), so the GTF is
    converted GENEPRED_PIECE_TRANSCRIPTS transcripts at a time, split before a transcript line.
    gtfToGenePred writes the transcripts in input order, and every transcript of the corrected
    GTF (written by gffread -T) is a transcript line followed by its exons, so the pieces give
    the same genePred as the whole file.
    """
    queryFile = get_genepred_name(corrGTF)
    logFile = f"{os.path.dirname(corrGTF)}/logs/GTF_to_genePred.log"
    if os.path.exists(queryFile):
        qc_logger.info(f"{queryFile} already exists. Using it.")
    else:
        piece_gtf = f"{queryFile}.piece.gtf"
        piece_genepred = f"{queryFile}.piece"
        with open(corrGTF) as gtf, open(f"{queryFile}.tmp", "w") as out:
            line = gtf.readline()
            while line:
                # One piece: up to GENEPRED_PIECE_TRANSCRIPTS transcripts, ending before the
                # transcript line that starts the next piece
                n_transcripts = 0
                with open(piece_gtf, "w") as piece:
                    while line and not (n_transcripts == GENEPRED_PIECE_TRANSCRIPTS
                                        and "\ttranscript\t" in line):
                        n_transcripts += "\ttranscript\t" in line
                        piece.write(line)
                        line = gtf.readline()
                cmd = (f"{GTF2GENEPRED_PROG} {piece_gtf} {piece_genepred} -genePredExt -allErrors "
                       f"-ignoreGroupsWithoutExons")
                run_command(cmd,qc_logger,logFile, "GTF to genePred conversion")
                with open(piece_genepred) as h:
                    shutil.copyfileobj(h, out)
        # An empty GTF gives no piece
        for path in (piece_gtf, piece_genepred):
            if os.path.exists(path):
                os.remove(path)
        os.rename(f"{queryFile}.tmp", queryFile)
    return queryFile

def run_command(cmd,logger,out_file='log/program.log',description="command execution",silent=True, fail_ok=False):
    """
    Executes a shell command and handles errors gracefully.
    
    :param cmd: The command to execute (string).
    :param description: A short description of the operation for better error messages (default: "command execution").
    :raises SystemExit: Exits the script if the command fails.
    """
    try:
        logger.debug(out_file)
        os.makedirs(os.path.dirname(out_file), exist_ok=True) # Just in case

        MAIN_LOGGING_CONFIG['handlers']['process_handler']['filename'] = out_file
        logging.config.dictConfig(MAIN_LOGGING_CONFIG)
        process_logger = logging.getLogger('process_logger')
        result = subprocess.run(
            cmd,
            shell=True,
            capture_output=silent,
            check=True,
            encoding="utf-8",
        )
        # On success, log both STDOUT and STDERR so that tools like Rscript
        # (which emit informative messages to STDERR) are not lost.
        if result.stdout:
            process_logger.info(result.stdout)
        if result.stderr:
            process_logger.info(result.stderr)

        logger.debug(f"Process {cmd} had {result.returncode}")
        logger.debug(f"Returncode {result.returncode} class is {type(result.returncode)}")
        
        if result.returncode !=0:
            logger.debug("EROOOOOOR")
            raise BrokenPipeError(result.stderr)
    except subprocess.CalledProcessError as e:
        process_logger.error(f"Details: {e}")
        process_logger.info(e.stdout)
        process_logger.error(e.stderr)
        logger.error(f"Something went wrong during {description}")
        logger.error(f"For more inflo, check {out_file}")
        if fail_ok:
            logger.warning(f"Continuing despite failure in {description}.")
            return -1
        elif killed_by_sigkill(e.returncode):
            logger.error(f"The command was killed by SIGKILL, most likely because the job ran out "
                         f"of memory. Exiting with code {KILLED_EXIT_CODE}")
            sys.exit(KILLED_EXIT_CODE)
        else:
            sys.exit(1)
    except BrokenPipeError as e:
        if fail_ok:
            logger.warning(f"Continuing despite failure in {description}: {e}")
            return -1
        else:
            sys.exit(1)
    
