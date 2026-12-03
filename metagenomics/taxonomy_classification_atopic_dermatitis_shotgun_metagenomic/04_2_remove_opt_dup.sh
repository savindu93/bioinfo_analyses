#!/usr/bin/env bash

DAT=skin_metagenome_dataset/kneaddata_analysis/fastq
OUT=$DAT/deduped

# Removing optical duplicates with clumpify

# For reads with surviving read mates
while read -r sm
do
clumpify.sh \
in1=$DAT/${sm}.R1_kneaddata_paired_1.fastq \
in2=$DAT/${sm}.R1_kneaddata_paired_2.fastq \
out1=$OUT/${sm}_clumped_R1.fastq.gz \
out2=$OUT/${sm}_clumped_R2.fastq.gz \
dedupe=t optical=t dist=10000
done < skin_metagenome_dataset/sorted_fq.txt

$ For reads without their read mate
while read -r sm
do
for idx in 1 2
do
clumpify.sh \
in=$DAT/${sm}.R1_kneaddata_unmatched_${idx}.fastq \
out=$OUT/${sm}_clumped_unmatched_${idx}.fastq.gz \
dedupe=t optical=t dist=10000
done
done < skin_metagenome_dataset/sorted_fq.txt
