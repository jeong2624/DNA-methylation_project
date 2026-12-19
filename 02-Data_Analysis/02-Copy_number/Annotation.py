#!/usr/bin/env python
# Created Date  : 2020-09-21
# Modified Date : 2026-12-12
## Running code : python2 Annotation.py Bipolar_CNV_Result.tsv Homo_sapiens.GRCh37.87.gtf
# Tab-delimited (.txt or .tsv) input file containing columns: Sample, Chrom, Start, End, Num_probes, Log2_Ratio.
# Homo_sapiens.GRCh37.87.gtf.gz can be downloaded via: 
# wget -c [https://ftp.ensembl.org/pub/grch37/current/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz](https://ftp.ensembl.org/pub/grch37/current/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz)

import os; import subprocess; import sys; import commands
import pandas as pd; import re

data_path = sys.argv[1]; anno_path = sys.argv[2]

with open(data_path, "r") as data:
    lines = data.readlines()
    CNA_info = []
    for line in lines:
        line = line.strip().split("\t")
        chr_num = line[1]; start = line[2]; end = line[3]
        CNA_info.append([chr_num, start, end])

with open(anno_path, "r") as ano:
    ano_lines = ano.readlines()
    ano_gene = []
    for ano_line in ano_lines:
        if "#!" in ano_line:
            pass
        elif ano_line.split("\t")[2] == "gene":
            ano_gene.append(ano_line)

map_genelist = [[]*i for i in xrange(len(CNA_info)-1)]

for gene in ano_gene:
    for i in xrange(0,len(CNA_info)-1):
        if gene.split("\t")[0] == CNA_info[i+1][0]:
            if int(gene.split("\t")[3]) >= int(CNA_info[i+1][1]) and int(gene.split("\t")[4]) <= int(CNA_info[i+1][2]):
                gene_name = gene.split()
                num = gene_name.index("gene_name")
                result = gene_name[num+1].replace(";","")[1:-1]
                map_genelist[i].append(result)
            elif (int(gene.split("\t")[3]) <= int(CNA_info[i+1][1]) <= int(gene.split("\t")[4])) or (int(gene.split("\t")[3]) <= int(CNA_info[i+1][2]) <= int(gene.split("\t")[4])):
                gene_name = gene.split()
                num = gene_name.index("gene_name")
                result = gene_name[num+1].replace(";","")[1:-1]
                map_genelist[i].append(result)

rm_overlap_gene = []
for map_genelist in map_genelist:
    rm_overlap_gene_list = list(set(map_genelist))
    rm_overlap_gene.append(rm_overlap_gene_list)

output_path = re.sub(r"\.(txt|tsv)(\.gz)?$", "", data_path, flags=re.IGNORECASE) + "_gene.tsv"

group = []; Chr_num = []; Start = []; End = []; Gene = []

for n in xrange(0,len(CNA_info)-1):
    result = lines[n+1].strip() + "\t" + ",".join(rm_overlap_gene[n])
    result = result.split("\t")
    group.append(result[0]); Chr_num.append(result[1])
    Start.append(result[2]); End.append(result[3])
    Gene.append(result[6])

table = pd.DataFrame(
    {"Sample": group, "Chrom": Chr_num, "Start": Start, "End": End, "Gene": Gene},
    columns=["Sample", "Chrom", "Start", "End", "Gene"],
)

for col in ["Chrom", "Start", "End"]:
    table[col] = pd.to_numeric(table[col], errors="coerce")

table = table.sort_values(by=["Chrom", "Start", "End"], ascending=True)
print table

table.to_csv(output_path, index = False, sep = "\t")
