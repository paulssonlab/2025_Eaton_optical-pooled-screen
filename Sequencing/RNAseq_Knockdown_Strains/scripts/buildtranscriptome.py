import re
import pandas as pd

from Bio import SeqIO

def parse_header(description):
    ## tags of an NCBI "from_genomic" header, e.g. [locus_tag=b0001] [gene=thrL] [location=190..255]
    return dict(re.findall(r"\[(\w+)=([^\]]*)\]", description))

def parse_location(location):
    ## NCBI location string -> start, end, strand (also for complement() and join())
    positions = [int(position) for position in re.findall(r"\d+", location)]
    strand = "-" if "complement" in location else "+"
    if len(positions) == 0:
        return 0, 0, strand
    return min(positions), max(positions), strand

cdspath = snakemake.input["cdspath"]
rnapath = snakemake.input["rnapath"]
transcriptomepath = snakemake.output["transcriptomepath"]
geneinfopath = snakemake.output["geneinfopath"]

## one transcript per locus tag (the longest sequence, if a locus tag appears more than once)
transcript_dict = {}
for fastapath in [cdspath, rnapath]:
    for record in SeqIO.parse(fastapath, "fasta"):
        tags = parse_header(record.description)
        locus_tag = tags.get("locus_tag")
        if not locus_tag:
            continue
        if locus_tag in transcript_dict and len(record.seq) <= len(transcript_dict[locus_tag][0]):
            continue
        transcript_dict[locus_tag] = (str(record.seq), tags)

gene_info_df = []
with open(transcriptomepath, "w") as outfile:
    for locus_tag, (seq, tags) in transcript_dict.items():
        outfile.write(">" + locus_tag + "\n")
        for i in range(0, len(seq), 70):
            outfile.write(seq[i:i+70] + "\n")
        start, end, strand = parse_location(tags.get("location", ""))
        biotype = tags.get("gbkey", "NA")
        if biotype == "ncRNA":
            biotype = tags.get("ncRNA_class", "ncRNA") or "ncRNA"
        product = (tags.get("protein") or tags.get("product") or "NA").replace("\t", " ")
        gene_info_df.append([locus_tag, tags.get("gene", locus_tag), start, end, strand, biotype, product, len(seq)])

gene_info_df = pd.DataFrame(gene_info_df, columns=["locus_tag","gene","start","end","strand","biotype","product","length"])
gene_info_df.to_csv(geneinfopath, sep="\t", index=False)
