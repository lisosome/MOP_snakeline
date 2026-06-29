# Snakefile for the pipeline to wrap MOPline (https://github.com/stat-lab/MOPline), to call SV from cohorts
# The pipeline will wrap 9 different SV tools (MOPline-9t)
#
# 26/09/2023
#
# Author: giuseppe giovanni [dot] nardone [at] burlo [dot] trieste [dot] it
#import libraries

import pandas as pd
import os
from snakemake.exceptions import print_exception, WorkflowError
from snakemake.utils import validate, min_version
import glob

##### set minimum snakemake version #####
min_version("5.32.0")

samples_df = pd.read_csv(config["paths"]["samples"], sep=" ", header=0, dtype='object').set_index("SAMPLE_ID", drop=False)
sample_names = list(samples_df.SAMPLE_ID)
#tools = ['MATCHCLIP', 'inGAP', 'Lumpy', 'CNVnator', 'SoftSV', 'Manta', 'DELLY', 'Wham', 'MELT']
call_chr = ["chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22","chrX","chrY"]

include_prefix="rules"
base_out = config["paths"]["baseout"]
pipeline_mode = config["pipe_mode"]
cov_mode = config["cov_mode"]
sif_sand = config["paths"]["sif_sand"]
# All singularity: rules require --singularity-args "-B <paths.bind_path>" at invocation

include:
    include_prefix + "/functions.py"

if pipeline_mode == "BATCH":
    include:
        include_prefix + "/bam_converter.smk"
    include:
        include_prefix + "/inGAP.smk"
    include:
        include_prefix + "/CNVpytor.smk"
    include:
        include_prefix + "/Manta.smk"
    include:
        include_prefix + "/matchclips.smk"
    include:
        include_prefix + "/MELT.smk"
    include:
        include_prefix + "/Whamg.smk"
    include:
        include_prefix + "/delly.smk"
    include:
        include_prefix + "/lumpy.smk"
    include:
        include_prefix + "/softsv.smk"
else:
    if cov_mode == "HC": 
        include:
            include_prefix + "/joint_call.smk"
        include:
            include_prefix + "/smc_genotype.smk"
        include:
            include_prefix + "/annotate.smk"
    else:
        include:
            include_prefix + "/joint_call_lc.smk"
        include:
            include_prefix + "/smc_genotype.smk"
        include:
            include_prefix + "/annotate.smk"



if pipeline_mode == "BATCH":
    localrules:
        all

    rule all:
        input:
            expand(base_out + "/0.BAM/{sample}/{sample}.sorted.fixedmate.bam", sample = sample_names),
            expand(base_out + "/0.BAM/{sample}/chr_split/{chr}/{sample}.{chr}.bam", sample=sample_names, chr=call_chr),
            expand(base_out + "/0.BAM/{sample}/chr_split/{chr}/{sample}.{chr}.bam.bai", sample=sample_names, chr=call_chr),
            expand(base_out + "/1.SV_CALLING/{sample}/inGAP/inGAP.{sample}.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/inGAP/{chr}/inGAP.{sample}.vcf", sample = sample_names, chr = call_chr),
            #expand(base_out + "/1.SV_CALLING/{sample}/inGAP/inGAP_clean.token", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/CNVnator/CNVnator.{sample}.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/Manta/Manta.{sample}.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/MATCHCLIP/MATCHCLIP.{sample}.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/MATCHCLIP/{chr}/MATCHCLIP.{sample}.vcf", sample = sample_names, chr = call_chr),
            expand(base_out + "/1.SV_CALLING/{sample}/MELT/MELT.{sample}.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/Wham/Wham.{sample}.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/DELLY/DELLY.{sample}.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/Lumpy/Lumpy.{sample}.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/SoftSV/SoftSV.{sample}.vcf", sample = sample_names),
            #expand(base_out + "/1.SV_CALLING/{sample}/SoftSV/SoftSV_clean.token", sample = sample_names)
            #expand(base_out + "/1.SV_CALLING/{sample}/SoftSV/{chr}/BAM/{sample}.{chr}.bam", chr = call_chr, sample = sample_names),
            #expand(base_out + "/1.SV_CALLING/{sample}/SoftSV/{chr}/BAM/{sample}.{chr}.bam.bai", chr = call_chr, sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/SoftSV/{chr}/VCF/SoftSV.{sample}.{chr}.vcf", sample = sample_names, chr = call_chr)

elif pipeline_mode == "JOINT":

    onstart:
        sam = sample_names.sort()
        sam_dir = next(os.walk(base_out + "/1.SV_CALLING"), (None, [], None))[1].sort()
        if sam == sam_dir:
            print("Samples consistency check completed. Proceeding with the JOINT calling")
        else:
            print(f"""Samples in the directory {base_out}/1.SV_CALLING don't match the ones present in the manifest.\nPlease, check that everything is set before running the JOINT CALL mode""")
            shell("exit 1")

    rule all:
        input:
            expand(base_out + "/1.SV_CALLING/{sample}/MERGING/{sample}.Merge.ALL.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/ADD_COV/{sample}.Merge.ALL.vcf", sample = sample_names),
            expand(base_out + "/1.SV_CALLING/{sample}/Cov/create_cov.{sample}.token", sample = sample_names),
            base_out + "/2.JOINT_CALL/" + config["proj_name"] + ".All-samples.vcf",
            base_out + "/3.SMC/" + config["proj_name"] + ".vcf",
            base_out + "/4.ANNOTATION/" + config["proj_name"] + ".fixed.tags.vcf",
            base_out + "/4.ANNOTATION/" + config["proj_name"] + ".fixed.freq.vcf",
            base_out + "/4.ANNOTATION/" + config["proj_name"] + ".filtered.vcf",
            base_out + "/4.ANNOTATION/" + config["proj_name"] + ".annot.vcf",
            base_out + "/4.ANNOTATION/" + config["proj_name"] + ".complete.annotation.vcf.gz",
            base_out + "/4.ANNOTATION/" + config["proj_name"] + ".complete.annotation.vcf.gz.tbi"




