rule bam_converter:
    input:
        bam = bam_from_sample
    output:
        align = base_out + "/0.BAM/{sample}/" + "{sample}.sorted.fixedmate.bam",
        idx = base_out + "/0.BAM/{sample}/" + "{sample}.sorted.fixedmate.bam.bai",
        fxmt = temp(base_out + "/0.BAM/{sample}/" + "{sample}.unsorted.fixmate.bam"),
        nm_sort = temp(base_out + "/0.BAM/{sample}/" + "{sample}.namesorted.bam")
    envmodules:
        "samtools/1.21"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=100000,
        cpus_per_task=20
    message: """ BAM conversion and fixmate! """
    log:
        config["paths"]["log_dir"] + "/0.BAM/{sample}.fixmate.log",
        config["paths"]["log_dir"] + "/0.BAM/{sample}.fixmate.err"
    benchmark:
        config["paths"]["bench_dir"] + "/0.BAM/{sample}.fixmate_benchmark.tsv"
    params:
        contigs = config["paths"]["contigs"]
    shell:
        """
        in_file={input.bam}
        
        if [[ ${{in_file##*.}} == "cram" ]];then
            echo "Cram file detected for sample {wildcards.sample}! Converting to Bam"
            samtools view -F 1292 -@ 20 -hb ${{in_file}} | samtools sort -O BAM --no-PG -@ 20 -n -o {output.nm_sort} - 2> {log[1]} 1> {log[0]} &&
            samtools fixmate -@ 20 -m {output.nm_sort} {output.fxmt} 2>> {log[1]} 1>> {log[0]} &&
            samtools sort -@ 20 -o {output.align} {output.fxmt} 2>> {log[1]} 1>> {log[0]} &&
            samtools index -@ 20 -b -o {output.idx} {output.align} 2>> {log[1]} 1>> {log[0]}
        else
            echo "Bam file detected for sample {wildcards.sample}!"
            samtools view -F 1292 -h ${{in_file}} | samtools sort -O BAM --no-PG -@ 20 -n -o {output.nm_sort} - 2> {log[1]} 1> {log[0]} &&
            samtools fixmate -@ 20 -m {output.nm_sort} {output.fxmt} 2>> {log[1]} 1>> {log[0]} &&
            samtools sort -@ 20 -O bam -o {output.align} {output.fxmt} 2>> {log[1]} 1>> {log[0]} &&
            samtools index -@ 20 -b -o {output.idx} {output.align} 2>> {log[1]} 1>> {log[0]}
        fi
        """

rule bam_split:
    input:
        rules.bam_converter.output.align
    output:
        bam = base_out + "/0.BAM/{sample}/chr_split/{chr}/{sample}.{chr}.bam",
        bai = base_out + "/0.BAM/{sample}/chr_split/{chr}/{sample}.{chr}.bam.bai"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=72000,
        cpus_per_task=12
    envmodules:
        "samtools/1.17"
    message: """ BAM splitting! """
    log:
        config["paths"]["log_dir"] + "/0.BAM/chr_split/{sample}.{chr}.split.log",
        config["paths"]["log_dir"] + "/0.BAM/chr_split/{sample}.{chr}.split.err"
    benchmark:
        config["paths"]["bench_dir"] + "/0.BAM/chr_split/{sample}.{chr}.split_benchmark.tsv"
    shell:
        """
        samtools view -b {input} {wildcards.chr} -@ 12 -o {output.bam} 2> {log[0]} 1> {log[1]} &&
        samtools index -b -@ 12 -o {output.bai} {output.bam}
        """


