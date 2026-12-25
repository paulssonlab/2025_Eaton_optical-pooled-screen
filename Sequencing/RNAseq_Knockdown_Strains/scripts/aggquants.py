import json
import pandas as pd

quantpaths = snakemake.input["quantpaths"]
metapaths = snakemake.input["metapaths"]
geneinfopath = snakemake.input["geneinfopath"]
countspath = snakemake.output["countspath"]
statspath = snakemake.output["statspath"]

## read counts of each gene in each library (salmon NumReads)
all_counts_df = []
for quantpath in quantpaths:
    fullsamplename = quantpath.split("/")[-2]
    quant_df = pd.read_csv(quantpath, sep="\t", index_col="Name")
    all_counts_df.append(quant_df["NumReads"].rename(fullsamplename))
all_counts_df = pd.concat(all_counts_df, axis=1)
all_counts_df.index.name = "locus_tag"

gene_info_df = pd.read_csv(geneinfopath, sep="\t", index_col="locus_tag")
## genes whose sequence duplicates another gene are not quantified separately by salmon, and have no counts
all_counts_df = gene_info_df.join(all_counts_df, how="left")
all_counts_df.columns = pd.MultiIndex.from_tuples([("Gene", column) if column in gene_info_df.columns else ("Read Count", column)\
                                                   for column in all_counts_df.columns])
all_counts_df.to_pickle(countspath)

## mapping statistics of each library
all_stats_df = []
for metapath in metapaths:
    fullsamplename = metapath.split("/")[-3]
    with open(metapath, "r") as infile:
        meta = json.load(infile)
    all_stats_df.append([fullsamplename, meta["num_processed"], meta["num_mapped"], meta["percent_mapped"], meta["salmon_version"]])
all_stats_df = pd.DataFrame(all_stats_df, columns=["Full Sample Name","Read Pairs","Mapped Read Pairs","Percent Mapped","Salmon Version"])
all_stats_df = all_stats_df.set_index("Full Sample Name")
all_stats_df.to_pickle(statspath)
