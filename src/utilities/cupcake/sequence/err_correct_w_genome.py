#!/usr/bin/env python

__version__ = '1.0'

import sys
from Bio import SeqIO
import src.utilities.cupcake.sequence.coordinate_mapper as sp
from src.utilities.cupcake.io import BioReaders

# #### MODIFY FILENAME BELOW #######
#genome_file = 'hg38.fa'
#sam_file = 'alz.rep.fq.sam'
#sam_file = 'isoseq_flnc.fasta.sam'
#output_err_corrected_fasta = 'alz.rep.genome_corrected.fasta'
#output_err_corrected_fasta = 'isoseq_flnc.genome_corrected.fasta'
# ##################################

def err_correct(genome_file, sam_file, output_err_corrected_fasta, genome_dict=None, strand_source="tag"):
    """
    Write the genome sequence of the exons of each primary alignment.

    :param strand_source: "tag" or "flag", see BioReaders.transcript_strand. Use the same
        value as for the GTF, so that the corrected FASTA and the GTF agree on the strand.
    """
    if genome_dict is None:
        genome_dict = {}
        for r in SeqIO.parse(open(genome_file), 'fasta'):
            genome_dict[r.name] = r
        print("done reading {0}".format(genome_file), file=sys.stderr)

    f = open(output_err_corrected_fasta, 'w')
    # Only primary alignments: supplementary/secondary ones would duplicate the qID (issue #216)
    reader = BioReaders.GMAPSAMReader(sam_file, True, skip_non_primary=True)
    for r in reader:
        if r.sID == '*': continue
        strand = BioReaders.transcript_strand(r._flag_strand, r.ts_tag, r.xs_tag, strand_source)
        seq = sp.consistute_genome_seq_from_exons(genome_dict, r.sID, r.segments, strand)
        f.write(">{0}\n{1}\n".format(r.qID, seq))

    f.close()

    print("output written to {}".format(output_err_corrected_fasta), file=sys.stderr)


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser("Generate sequences using genome bases and SAM alignment file")
    parser.add_argument("genome_file", help="Genome Fasta File")
    parser.add_argument("sam_file", help="GMAP SAM File")
    parser.add_argument("output_file", help="Output Fasta File")
    args = parser.parse_args()

    err_correct(args.genome_file, args.sam_file, args.output_file)
