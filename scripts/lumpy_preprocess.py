#!/usr/bin/env python3

import sys
import os
import subprocess

bam=sys.argv[1]
wdir=sys.argv[2]



def open_bam(file):
    command = f"samtools view -h {file}"
    process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, text=True)
    file_handle = process.stdout
    return file_handle


def main():
    
    input_bam=bam
    #lumpy_scripts=scrdir
    workdir=wdir
    out_prefix=os.path.splitext(os.path.basename(input_bam))[0]
    #cores=str(threads)
    chr_len = {}
    read_dist = []
    read_len = []
    read_num = 0
    first_chr = ''

    with open_bam(input_bam) as file:
        for line in file:
            line = line.strip()

            if line.startswith('@'):
                rec = line.split("\t")
                if len(rec) < 3:    
                    if line.startswith('@SQ\tSN:'):
                        _, chr_name, chr_len_str = line.split('\t')
                        chr_len[chr_name[3:]] = int(chr_len_str[3:])
                    continue
                else:
                    continue

            line_data = line.split()
            chr_name = line_data[2]

            if not first_chr:
                first_chr = chr_name

            if chr_name == '*':
                continue

            if chr_name == first_chr:
                tag = int(line_data[1])
                mapq = int(line_data[4])
                distance = int(line_data[8])
                readlen = len(line_data[9])
                read_len.append(readlen)
                read_num += 1

                if tag in {99, 163} and distance > 0 and mapq >= 20 and distance < 1000:
                    read_dist.append(distance)
            else:
                break

    sum_readlen = sum(read_len)
    sum_inssize = sum(read_dist)

    ave_readlen = round(sum_readlen / read_num)
    ave_inssize = round(sum_inssize / len(read_dist))

    sum_diff = sum((x - ave_inssize) ** 2 for x in read_dist)
    ins_sd = round((sum_diff / len(read_dist)) ** 0.5)
    
    with open(os.path.join(workdir, f"{out_prefix}.av_insert_size"), 'w') as avg_ins_size, open(os.path.join(workdir, f"{out_prefix}.insert_size_std"), 'w') as ins_size_std, open(os.path.join(workdir, f"{out_prefix}.avg_read_len"), 'w') as avg_read_len:
        avg_ins_size.write(str(ave_inssize))
        ins_size_std.write(str(ins_sd))
        avg_read_len.write(str(ave_readlen))

if __name__ == '__main__':
    main()
