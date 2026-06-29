import os
from glob import glob

def bam_from_sample(wildcards):
    return samples_df.loc[wildcards.sample, "BAM"]

def get_all_softsv_vcf(wildcards):
    wdir = config.get("paths").get("baseout")
    chrs = call_chr
    vcf_list = [f"""{wdir}/1.SV_CALLING/{wildcards.sample}/SoftSV/{chr}/VCF/SoftSV.{wildcards.sample}.{chr}.vcf""" for chr in chrs]
    return vcf_list
    
def get_all_ingap_vcf(wildcards):
    wdir = config.get("paths").get("baseout")
    chrs = call_chr
    vcf_list = [f"""{wdir}/1.SV_CALLING/{wildcards.sample}/inGAP/{chr}/inGAP.{wildcards.sample}.vcf""" for chr in chrs]
    return vcf_list

def get_all_sv_vcf(wildcards, tool):
    wdir = config.get("paths").get("baseout")
    chrs = call_chr
    vcf_list = [f"""{wdir}/1.SV_CALLING/{wildcards.sample}/{tool}/{chr}/{tool}.{wildcards.sample}.vcf""" for chr in chrs]
    return vcf_list

def get_lumpy(wildcards):
    wdir = config.get("paths").get("baseout")
    chrs = call_chr
    vcf_list = [f"""{wdir}/1.SV_CALLING/{wildcards.sample}/Lumpy/{chr}/{wildcards.sample}.{chr}.lumpy.vcf""" for chr in chrs]
    return vcf_list