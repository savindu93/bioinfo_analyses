#!/usr/bin/env bash


OUT=skin_metagenome_dataset/kneaddata_analysis/common
DAT=skin_metagenome_dataset/kneaddata_analysis/fastq
LIST=skin_metagenome_dataset

mkdir -p $OUT

# After kneaddata host decontamination and QC, checking whether the final output "_paired" and
# "_unmatched" files have common sequences. Generally "_unmatched" files have reads without their
# corresponding mate after QC. However, users have reported (in forums) certain reads to be found in both
# these files therefore running this as a precaution.
# Note: No reads were found to be shared between the files.

while read -r sample
do
sm=$(echo $sample | cut -f3 -d '.')
for idx in 1 2
do
seqkit common -n -i $DAT/${sample}.R1_kneaddata_paired_${idx}.fastq $DAT/${sample}.R1_kneaddata_unmatched_${idx}.fastq \
> $OUT/${sm}_common_${idx}.txt \
2> $OUT/${sm}_common_${idx}.log
done
done < $LIST/sorted_fq.txt


# Checking for any anomalous samples after QC
seqkit stats -a -T \
$DAT/*.R1_kneaddata_paired_1.fastq \
$DAT/*.R1_kneaddata_paired_2.fastq \
$DAT/*.R1_kneaddata_unmatched_1.fastq \
$DAT/*.R1_kneaddata_unmatched_2.fastq \
> seqkit_summary.tsv
