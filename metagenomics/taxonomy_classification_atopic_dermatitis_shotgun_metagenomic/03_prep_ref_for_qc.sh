#!/usr/bin/env bash

# Downloading and indexing GRCh38.p14 human genome assembly for host decontamination 
# of the shotgun metagenomic sequences
DIR=database/library/human/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14
OUT=skin_metagenome_dataset/kneaddata_analysis

# Build bowtie2 index for GRCh38
bowtie2-build -f $DIR/GCF_000001405.40_GRCh38.p14_genomic.fna $OUT/GRCh38_idx

# Downloading the SILVA_128_LSUParc_SSUParc_ribosomal_RNA database
# for decontamination of possible rRNA sequences contaminating 
# the metagenomic samples 
kneaddata_database --download ribosomal_RNA bowtie2 $OUT

