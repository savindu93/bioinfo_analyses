#!/usr/bin/env bash

DIR=skin_metagenome_dataset

# Host decontamination and read QC with kneaddata
# Issue: A nucleotide base bias was observed in the 1st 15 bases of all reads even after adapter sequence trimming. Therefore, trimming of 1st 15 bases was done with trimmomatic option in kneaddata
 
while read -r sm
do
kneaddata \
--input1 $DIR/${sm}.R1.fastq \
--input2 $DIR/${sm}.R2.fastq \
-db $DIR/kneaddata_analysis/GRCh38_idx \
-db $DIR/kneaddata_analysis/SILVA_128_LSUParc_SSUParc_ribosomal_RNA \
--output $DIR/kneaddata_analysis/fastq \
--sequencer-source NexteraPE \
--trimmomatic-options="ILLUMINACLIP:/NexteraPE-PE.fa:2:30:10:8:true SLIDINGWINDOW:4:20 MINLEN:100 HEADCROP:15" \
--run-fastqc-end 
done < $DIR/sorted_fq.txt
