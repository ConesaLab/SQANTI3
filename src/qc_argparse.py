import argparse
from src.config import __version__,__author__

def qc_argparse():
    ap = argparse.ArgumentParser(description="Structural and Quality Annotation of Novel Transcript Isoforms",
                                 exit_on_error=True)
    # Required arguments
    apr = ap.add_argument_group("Required arguments")
    apr.add_argument('--isoforms',  required= True,help='Isoforms (FASTA/FASTQ) or GTF format. It is recommended to provide them in GTF format, but if it is needed to map the sequences to the genome use a FASTA/FASTQ file with the --fasta option. Sequences already aligned to the reference genome can be given as a BAM/SAM file (.bam or .sam), which is used instead of aligning them. A BAM/SAM file without @SQ header lines (e.g. PacBio reads) is taken as unaligned sequences, which are aligned.')
    apr.add_argument('--refGTF',  required= True, help='Reference annotation file (GTF format)')
    apr.add_argument('--refFasta',  required=True, help='Reference genome (Fasta format)')

    # Customization and filtering args
    apc = ap.add_argument_group("Customization and filtering")
    apc.add_argument("--min_ref_len", type=int, default=0, help="Minimum reference transcript length (default: 0 bp)")
    apc.add_argument('--fasta', action='store_true', help='Use when running SQANTI by using as input a FASTA/FASTQ with the sequences of isoforms')
    apc.add_argument('--genename', action='store_true' ,help='Use gene_name tag from GTF to define genes. Default: gene_id used to define genes',)
    apc.add_argument('--novel_gene_prefix', default=None, help='Prefix for novel isoforms (default: None)')
    apc.add_argument('-s','--sites', default="ATAC,GCAG,GTAG", help='Set of splice sites to be considered as canonical, in a comma separated list. (default: %(default)s)')
    apc.add_argument('-w','--window', default=20, type=int, help='Size of the window in the genomic DNA screened for Adenine content downstream of TTS (default: %(default)s)')

    # Aligner and mapping options
    apa = ap.add_argument_group("Aligner and mapping options")
    apa.add_argument("--aligner_choice", choices=['minimap2', 'deSALT', 'gmap', "uLTRA"], default='minimap2', help="Select your aligner of choice: minimap2, deSALT, gmap, uLTRA (default: %(default)s)")
    apa.add_argument('-x','--gmap_index', help='Path and prefix of the reference index created by gmap_build. Mandatory if using GMAP .')
    apa.add_argument("--strand_source", choices=['tag', 'flag'], default='tag', help="Strand given to each aligned isoform: 'tag' uses the transcript strand tag (ts from minimap2, XS from other aligners) and the SAM flag when there is no tag; 'flag' always uses the SAM flag (default: %(default)s)")
    apa.add_argument("--minimap2_preset", choices=['splice', 'splice:hq'], default='splice', help="minimap2 preset: 'splice' for noisy long reads (ONT, PacBio CLR), 'splice:hq' for accurate ones (PacBio HiFi/CCS) (default: %(default)s)")
    apa.add_argument("--minimap2_args", default='', help="Extra minimap2 arguments, added after the default ones (--secondary=no -C5 -uf -G 2000000) so they can change them, e.g. --minimap2_args='-ub --junc-bed introns.bed' for reads of unknown orientation and annotated introns. Write it with '=' and quotes, as the value starts with '-'. -t, -o, -d, -x, -c and --paf-no-hit are not allowed")
    apa.add_argument("--minimap2_index", default=None, help="minimap2 index (.mmi) of --refFasta, used instead of it to align, so it is not built again in each run. Build it with the same preset and arguments, e.g. minimap2 -x splice -d genome.mmi genome.fa (--refFasta is still needed for the rest of the steps)")

    # ORF prediction
    apo = ap.add_argument_group("ORF prediction")
    apo.add_argument("--include_ORF", action="store_true", help="Include ORF prediction.")
    apo.add_argument("--orf_input",  help="Input fasta to run ORF on. By default, ORF is run on genome-corrected fasta - this overrides it. If input is fusion (--is_fusion), this must be provided for ORF prediction.")
    apo.add_argument("--psauron_threshold", type=float, default=0.5, help="Threshold for P-Sauron ORF prediction (default: %(default)s)..")
    
    # Orthogonal data inputs
    apod = ap.add_argument_group("Orthogonal data inputs")
    apod.add_argument('--short_reads',  help='File Of File Names (fofn, space separated) with paths to FASTA or FASTQ from Short-Read RNA-Seq. If expression or coverage files are not provided, Kallisto (just for pair-end data) and STAR, respectively, will be run to calculate them.')
    apod.add_argument('--SR_bam',  help=' Directory or fofn file with the sorted bam files of Short Reads RNA-Seq mapped against the genome')
    apod.add_argument('--CAGE_peak',  help='FANTOM5 Cage Peak (BED format, optional)')
    apod.add_argument("--polyA_motif_list",  help="Ranked list of polyA motifs (text, optional)")
    apod.add_argument("--polyA_peak",  help='PolyA Peak (BED format, optional)')
    apod.add_argument("--phyloP_bed",  help="PhyloP BED for conservation score (BED, optional)")
    apod.add_argument('-e','--expression',  help='Expression matrix (supported: Kallisto tsv)')
    apod.add_argument('-c','--coverage', help='Junction coverage files (provide a single file, comma-delmited filenames, or a file pattern, ex: "mydir/*.junctions").')
    apod.add_argument('-fl', '--fl_count', help='Full-length abundance file')
    apod.add_argument('--counts_design', default=None, help='TSV/CSV file assigning the samples of a multi-sample --fl_count file to experimental groups, with a header and the columns "sample" and "group" (one row per sample). Adds one prevalence_<group> column per group to the classification file.')
    apod.add_argument('--min_expression', type=float, default=0, help='Minimum count for a transcript to be considered expressed in a sample of a multi-sample --fl_count file; prevalence and prevalence_<group> count those samples. With the default, 0, any count above 0 is expression, which keeps fractional counts (e.g. bambu); with any other value the count must be greater than or equal to it. Default: %(default)s')

    # Functional annotation
    apf = ap.add_argument_group("Functional annotation")
    apf.add_argument('--isoAnnotLite', action='store_true', help='Run isoAnnot Lite to output a tappAS-compatible gff3 file')
    apf.add_argument('--gff3' , help='Precomputed tappAS species specific GFF3 file. It will serve as reference to transfer functional attributes')
    
    # Output options
    apout = ap.add_argument_group("Output options")
    apout.add_argument('-o','--output',default= "isoforms", help='Prefix for output files')
    apout.add_argument('-d','--dir',  default='./sqanti3_results', help='Directory for output files. (Default: Directory where the script was run.)')
    apout.add_argument("--saturation", action="store_true", default=False, help='Include saturation curves into report')
    apout.add_argument("--report", choices=['html', 'pdf', 'both', 'skip'], default='html', help=f"Select report format: {', '.join(['html', 'pdf', 'both', 'skip'])} (default: %(default)s)")
    apout.add_argument('--classification_only', action='store_true', help='Only write the classification (and the corrected GTF): no junctions file, RT-switching, corrected FASTA (unless Kallisto needs it) or report. The junction summary columns of the classification are still computed; RTS_stage is NA. Not compatible with --include_ORF, --isoAnnotLite or --tusco')
    apout.add_argument('--parquet', action='store_true', help='Write the classification and the junctions in Parquet (zstd), as <prefix>_classification.parquet and <prefix>_junctions.parquet instead of the .txt tables, once the report and IsoAnnot Lite have read them. pandas reads the same columns, types and missing values as from the text. sqanti3_filter.py and sqanti3_rescue.py read the text tables')
    apout.add_argument('--isoform_hits' , action='store_true', help=' Report all FSM/ISM isoform hits in a separate file')
    apout.add_argument('--ratio_TSS_metric' , choices=['max', 'mean', 'median', '3quartile'], default='max', help=' Define which statistic metric should be reported in the ratio_TSS column (default: %(default)s)')

    # Performance options
    app = ap.add_argument_group("Performance options")
    app.add_argument('-t', '--cpus', default=8, type=int, help='Number of threads used during alignment by aligners. (default: 10)')
    app.add_argument('-n', '--chunks', default=1, type=int, help='Number of chunks to split SQANTI3 analysis in for speed up (default: 1).')
    app.add_argument("-l","--log_level", default="INFO",choices=["ERROR","WARNING","INFO","DEBUG"],
                        help="Set the logging level %(default)s")

    # Optional arguments
    apoa = ap.add_argument_group("Optional arguments")
    apoa.add_argument("--is_fusion", action="store_true", help="Input are fusion isoforms, must supply GTF as input")
    apoa.add_argument("-v", "--version", help="Display program version number.", action='version', version='SQANTI3 '+str(__version__))
    apoa.add_argument('--tusco', choices=['human','mouse'], help='Generate a TUSCO benchmarking report for the given species (human or mouse)', required=False)

    # Not an option: SQANTI-reads sets it to False for the QC of each sample, as it only keeps
    # the classification and the junctions. The QC then writes no corrected FASTA, sorted BAM
    # or indels table, no corrected GTF when it runs in chunks (needs_corrected_gtf), and its
    # alignment SAM without sequences and qualities
    ap.set_defaults(alignment_outputs=True)
    # Not an option either: SQANTI-reads sets it to True so that the QC of each sample also
    # writes the alignment summary of its reads (aligned, unaligned, chimeric, mapping quality
    # and identity), which the classification alone cannot give
    ap.set_defaults(alignment_summary=False)

    return ap
