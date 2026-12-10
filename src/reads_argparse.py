import argparse
from src.config import __reads_version__

def auto_or_positive_int(value):
    """
    Parse a value that is either 'auto' or a positive integer.

    :param value: the text given on the command line
    :return: 'auto' or the integer
    :raises argparse.ArgumentTypeError: if the value is neither
    """
    result = value
    if value != 'auto':
        try:
            result = int(value)
        except ValueError:
            result = 0
        if result < 1:
            raise argparse.ArgumentTypeError(f"expected 'auto' or a positive integer, got '{value}'")
    return result

def reads_argparser():
    #arguments
    parser = argparse.ArgumentParser(description="Structural and Quality Annotation of Novel Transcript Isoforms")

    pr = parser.add_argument_group("Required arguments")
    # refFasta is only needed when SQANTI3-QC is run from scratch (fastq/GTF input).
    # In fast mode (--sqanti_dirs with existing QC output) it is unused, so it is
    # optional here and validated conditionally in sqanti3_reads.main().
    pr.add_argument('--refFasta',  required=False, default=None, help='Reference genome (Fasta format). Required unless running in fast mode (--sqanti_dirs).')
    pr.add_argument('--refGTF',  required= True, help='Reference annotation file (GTF format)')
    pr.add_argument('-de', '--design', type=str, dest="inDESIGN" ,required=True, help='Path to design file, must have sampleID and file_acc column.')
    
    pio = parser.add_argument_group("Input/Output options")
    pio.add_argument('-i', '--raw_data_dir', type=str, dest='input_dir', default = './', help = '\t\tPath to directory where fastq/BAM/SAM/GTF files are stored (for running SQANTI3 from scratch). Default: Directory where the script was run.')
    pio.add_argument('-p','--prefix', type=str, dest="PREFIX", required=False, help='SQANTI-reads output filename prefix. Default: sqantiReads')
    pio.add_argument('-d', '--sqanti_dirs', type=str, dest='sqanti_dirs', help='\t\tDirectory containing existing SQANTI3 output folders (e.g. those of --qc_only runs). Use this to skip re-running QC and proceed directly to aggregation. Every sample must have its classification and junctions there (the reads classification and junctions with --skip_hash), unless its reads are in --raw_data_dir and --refFasta is given, in which case its QC is run.', default = None, required=False)
    pio.add_argument('--qc_only', dest="QCONLY", action='store_true', help='\t\tRun only the SQANTI3-QC of each sample of the design and keep its classification and junctions in the output directory, without UJC hashing, tables or plots (their options are ignored). Gather the samples afterwards with --sqanti_dirs pointing at that directory, so that each sample can be a separate job. Requires --refFasta; not allowed with --sqanti_dirs')
    pio.add_argument('-o','--output', type=str, dest="OUTPUT", help='\t\tDirectory for output sqanti_reads files (plots, tables, design file). Default: Directory where the script was run.', default = "./", required=False)
    pio.add_argument('--report', type=str, choices = ["pdf", "html", "both"], default = 'pdf', help = "\t\tDefault: pdf")
    pio.add_argument('--config', type=str, dest="CONFIG", default=None, required=False, help='\t\tYAML file overriding QC-flag thresholds and other cut-offs (intra-priming %%A, PCA variance, length bins). Defaults reproduce the standard behaviour.')
    pio.add_argument('--all_tables', dest="ALLTABLES", action='store_true', help='Export all output tables. Default tables are gene counts, ujc counts, length_summary, cv and underannotated gene tables')
    pio.add_argument('--pca_tables', dest="PCATABLES", action='store_true', help='Export table for making PCA plots')
    pio.add_argument('--parquet', action='store_true', help='Write the per-read tables in Parquet (zstd) instead of text: the classification and junctions of the SQANTI3-QC of each sample, its reads classification, and the gene_counts, ujc_counts, cv and site_offsets tables of the run (the other tables stay CSV). pandas reads the same columns, types and missing values as from the text. --sqanti_dirs and --skip_hash read QC outputs in either format')

    pf = parser.add_argument_group("Filtering options")
    pf.add_argument('--min_ref_len', type=int, default=0, help="\t\tMinimum reference transcript length. Default: 0 bp")
    pf.add_argument('-ge','--gene_expression', type=int, dest="ANNOTEXP", required=False, help='Expression cut off level for determining underannotated genes. Default = 100', default = 100)
    pf.add_argument('-je','--jxn_expression', type=int, dest="JXNEXP", required=False, help='Coverage threshold for detected reference donors and acceptor. Default = 10', default = 10)
    pf.add_argument('-pc','--perc_coverage', type=int, dest="PERCCOV", required=False, help='Percent gene coverage of UJC for determining well-covered unannotated transcripts. Default = 20', default = 20)
    pf.add_argument('-pj','--perc_junctions', type=int, dest="PERCMAXJXN", required=False, help='Percent of the max junctions in gene for determining near full-length putative novel transcripts. Default = 80', default = 80)
   
    pa = parser.add_argument_group("Analysis options")
    pa.add_argument('--aligner_choice', type=str, choices=['minimap2', "uLTRA"], default='minimap2', help="\t\tDefault: minimap2")
    pa.add_argument("--minimap2_preset", choices=['splice', 'splice:hq'], default='splice', help="\t\tminimap2 preset given to SQANTI3-QC: 'splice' for noisy long reads (ONT, PacBio CLR), 'splice:hq' for accurate ones (PacBio HiFi/CCS). Default: splice")
    pa.add_argument("--minimap2_args", default='', help="\t\tExtra minimap2 arguments given to SQANTI3-QC, added after the default ones (--secondary=no -C5 -uf -G 2000000) so they can change them, e.g. --minimap2_args='-ub --junc-bed introns.bed' for reads of unknown orientation and annotated introns. Write it with '=' and quotes, as the value starts with '-'. -t, -o, -d, -x, -c and --paf-no-hit are not allowed")
    pa.add_argument("--minimap2_index", default=None, help="\t\tminimap2 index (.mmi) of --refFasta, built with the same preset and arguments (e.g. minimap2 -x splice -d genome.mmi genome.fa), shared by the samples to align. Without it, the index is built once in the output directory when two or more samples are aligned, and removed at the end. Default: None")
    pa.add_argument("--strand_source", choices=['tag', 'flag'], default='tag', help="\t\tStrand given to each aligned read in SQANTI3-QC: 'tag' uses the transcript strand tag (ts from minimap2, XS from other aligners) and the SAM flag when there is no tag; 'flag' always uses the SAM flag. Default: tag")
    pa.add_argument('-s','--sites', type=str, default="ATAC,GCAG,GTAG", help='\t\tSet of splice sites to be considered as canonical (comma-separated list of splice sites). Default: GTAG,GCAG,ATAC.', required=False)
    pa.add_argument('--skip_hash', dest="SKIPHASH", action='store_true', help='Skip UJC hashing and read the already-hashed reads_classification straight from --sqanti_dirs. Use when the classification files already carry a jxnHash column (avoids re-hashing).')

    pv = parser.add_argument_group("Visualization options")
    pv.add_argument('-f', '--factor', type=str, dest="inFACTOR" ,required=False, help='This is the column name that plots are to be faceted by. Default: None')
    pv.add_argument('-fl','--factor_level', type=str, dest="FACTORLVL", required=False, help='Factor level to evaluate for underannotation', default = None)
    pv.add_argument('--skip_plots', dest="SKIPPLOTS", action='store_true', help='Skip the plotting step')

    pp = parser.add_argument_group("Performance options")
    pp.add_argument('--keep_intermediates', action='store_true', help='\t\tKeep every SQANTI3-QC output of each sample (alignments, corrected FASTA and GTF, genePred...). By default each file is removed as soon as SQANTI-reads no longer reads it, so that only the reads classification and the junctions of each sample are left. Files in --sqanti_dirs are never removed')
    pp.add_argument('-t', '--cpus', default=10, type=int, help='\t\tNumber of CPUs of the whole run, limited to those the process may use (e.g. its SLURM allocation). They are shared among the samples processed at the same time and the chunks of each sample. Default: 10')
    pp.add_argument('-n', '--chunks', default='auto', type=auto_or_positive_int, help='\t\tNumber of chunks to split the SQANTI3-QC of each sample in. auto: as many as CPUs the sample gets, so that all the CPUs are used when there are fewer samples than CPUs. Default: auto')
    pp.add_argument('-j', '--jobs', default='auto', type=auto_or_positive_int, help='\t\tMaximum number of samples processed at the same time (per-sample SQANTI3-QC and UJC hashing). auto: as many as CPUs, up to the number of samples. A new sample starts only while memory use stays below 85%%. Default: auto')

    # Check because this might not be needed
    parser.add_argument('--force_id_ignore', action="store_true", default=False, help="\t\t Allow the usage of transcript IDs non related with PacBio's nomenclature (PB.X.Y)")


    poa = parser.add_argument_group("Optional arguments")
    poa.add_argument('--verbose', help = 'If verbose is run, it will print all steps, by default it is FALSE', action="store_true")
    poa.add_argument('-v', '--version', help="Display program version number.", action='version', version='sqanti-reads '+str(__reads_version__))


    return parser