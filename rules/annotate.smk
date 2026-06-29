rule fix_tags:
    input:
        rules.smc.output.gt
    output:
        fix = base_out + "/4.ANNOTATION/" + config["proj_name"] + ".fixed.tags.vcf",
        freq = base_out + "/4.ANNOTATION/" + config["proj_name"] + ".fixed.freq.vcf"
    resources:
        partition="EPYC",
        runtime=5760,
        mem_mb=10000,
        cpus_per_task=5
    log:
        config["paths"]["log_dir"] + "/4.ANNOTATION/fix_tags.log"    
    benchmark:
        config["paths"]["bench_dir"] + "/4.ANNOTATION/fix_tags.benchmark.tsv"
    params:
        lines = os.path.join(workflow.basedir, "data/header_lines_to_add.txt")
    envmodules:
        "bcftools/1.21"
    message: """ Fixing VCF tags and AFs """
    shell:
        """
        cat <(bcftools view -h {input} | sed '$e cat {params.lines}') <(bcftools view -H {input}) > {output.fix} 2> {log} &&
        bcftools annotate --set-id '%CHROM\_%POS\_%INFO/END\_%INFO/SVTYPE' {output.fix} | bcftools +fill-tags | bcftools view -e 'AC == 0' -Ov -o {output.freq} 2>> {log}
        """

rule filtering:
    input:
        rules.fix_tags.output.freq
    output:
        filt = base_out + "/4.ANNOTATION/" + config["proj_name"] + ".filtered.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=10000,
        cpus_per_task=5
    log:
        config["paths"]["log_dir"] + "/4.ANNOTATION/filtering.log"    
    benchmark:
        config["paths"]["bench_dir"] + "/4.ANNOTATION/filtering.benchmark.tsv"
    params:
        mop = config["joint_call"]["mopline"],
        gap = os.path.join(workflow.basedir, "scripts/MOPline/Data/gap.b38.bed"),
        segdup = os.path.join(workflow.basedir, "scripts/MOPline/Data/genomicSuperDups.b38.txt.gz"),
        lc = os.path.join(workflow.basedir, "scripts/MOPline/Data/Low_confidence.b38.bed"),
        centro = os.path.join(workflow.basedir, "scripts/MOPline/Data/hg38.centromere.bed")
    message: """ Filtering low quality calls """
    shell: 
        """
        {params.mop} filter \
        -v {input} \
        -g {params.gap} \
        -sg {params.segdup} \
        -ex {params.lc} \
        -ec {params.centro} > {output.filt} 2> {log}
        """

rule mop_annotation:
    input:
        rules.filtering.output.filt
    output:
        ann = base_out + "/4.ANNOTATION/" + config["proj_name"] + ".annot.vcf",
        AS = base_out + "/4.ANNOTATION/" + config["proj_name"] + ".AS.annot.vcf"
    resources:
        partition="EPYC",
        runtime=5760,
        mem_mb=120000,
        cpus_per_task=12
    log:
        config["paths"]["log_dir"] + "/4.ANNOTATION/mop_annotation.log",
        config["paths"]["log_dir"] + "/4.ANNOTATION/mop_annotation.err"
    benchmark:
        config["paths"]["bench_dir"] + "/4.ANNOTATION/mop_annotation.benchmark.tsv"
    params:
        mop = config["joint_call"]["mopline"],
        args = "-n 12 -b 38",
        pref = config["proj_name"]
    message: """ Performing MOPline annotation """
    shell:
        """
        cd {base_out}/4.ANNOTATION
        {params.mop} annotate -v {input} -p {params.pref} {params.args} 2> {log[1]} 1> {log[0]}
        """


rule svafotate:
    input:
        rules.mop_annotation.output.ann
    output:
        svaf = base_out + "/4.ANNOTATION/" + config["proj_name"] + ".complete.annotation.vcf.gz",
        idx = base_out + "/4.ANNOTATION/" + config["proj_name"] + ".complete.annotation.vcf.gz.tbi"
    resources:
        partition="EPYC",
        runtime=5760,
        mem_mb=192000,
        cpus_per_task=24
    log:
        config["paths"]["log_dir"] + "/4.ANNOTATION/svafotate.log",
        config["paths"]["log_dir"] + "/4.ANNOTATION/svafotate.err"
    benchmark:
        config["paths"]["bench_dir"] + "/4.ANNOTATION/svafotate.benchmark.tsv"
    params:
        bed = config["paths"]["svafotate_bed"],
        args = "-f 0.5 --cpu 24 -a best EUR -O vcfgz"
    message: """ Adding population frequency with SVAFotate """
    #envmodules:
    #    "conda/23.3.1"
    shell:
        """
        conda activate svafotate

        svafotate annotate \
        -v {input} \
        -b {params.bed} \
        {params.args} \
        -o {output.svaf} &&
        tabix -p vcf {output.svaf}
        """