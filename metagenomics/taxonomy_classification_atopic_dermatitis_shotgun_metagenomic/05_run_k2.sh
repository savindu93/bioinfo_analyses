#!/usr/bin/env bash

IN=skin_metagenome_dataset/kneaddata_analysis/fastq/deduped
DB=database
OUT=skin_metagenome_dataset/kraken2
DIR=skin_metagenome_dataset


mkdir -p $OUT

#####################################################################################
#    RUN 1: Taxanomic classification of paired deduplicated reads with kraken2      #
#####################################################################################


while read -r sm
do
k2 classify \
--db $DB \
--unclassified-out $OUT/${sm}_unclass#.fq \
--classified-out $OUT/${sm}_classified#.fq \
--output $OUT/${sm}_out.txt \
--report $OUT/${sm}_report.txt \
--report-zero-counts \
--use-names \
--paired $IN/${sm}_clumped_R1.fastq.gz $IN/${sm}_clumped_R2.fastq.gz
done < $DIR/sorted_fq.txt


#####################################################################################
#   RUN 2: Taxanomic classification of unmatched deduplicated reads with kraken2    #
#####################################################################################



while read -r sm
do
for idx in 1 2
do
k2 classify \
--db $DB \
--unclassified-out $OUT/${sm}_unm_${idx}_unclass.fq \
--classified-out $OUT/${sm}_unm_${idx}_classified.fq \
--output $OUT/${sm}_unm_${idx}_out.txt \
--report $OUT/${sm}_unm_${idx}_report.txt \
--report-zero-counts \
--use-names \
$IN/${sm}_clumped_unmatched_${idx}.fastq.gz 
done
done < $DIR/sorted_fq.txt


