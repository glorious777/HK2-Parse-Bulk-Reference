#!/usr/bin/env bash
set -euo pipefail

mkdir -p ref salmon_out

rsync -av rsync://ftp.ensembl.org/ensembl/pub/release-113/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz ref/
rsync -av rsync://ftp.ensembl.org/ensembl/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz ref/

salmon index -t ref/Homo_sapiens.GRCh38.cdna.all.fa.gz -i ref/hg38_salmon_index -p 4

for sample in Unknown_BF358-01T0001 Unknown_BF358-01T0002 Unknown_BF358-01T0003; do
  salmon quant -i ref/hg38_salmon_index -l A -1 ${sample}_1.fq.gz -2 ${sample}_2.fq.gz -p 4 --gcBias -o salmon_out/${sample}
done
