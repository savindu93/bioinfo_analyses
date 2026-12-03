#!/usr/bin/env bash

OUTDIR=skin_metagenome_dataset

# urls.txt contains download urls for the shotgun metagenomic samples
wget -nc -P $OUTDIR -i $OUTDIR/urls.txt


# Downloading S27 and S49 separately to check whether these files are available since they were not downloaded during the initial download run
wget -nc -P $OUTDIR ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR140/ERR14066761/15693.135.S27.L005.R1.fastq.gz
wget -nc -P $OUTDIR ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR140/ERR14066761/15693.135.S27.L005.R2.fastq.gz 
wget -nc -P $OUTDIR ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR140/ERR14066761/15693.179.S49.L005.R1.fastq.gz
wget -nc -P $OUTDIR ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR140/ERR14066761/15693.179.S49.L005.R2.fastq.gz
