#!/usr/bin/env bash

DB=database
K2_REP=skin_metagenome_dataset/kraken2
OUT=K2_REP/bracken

mkdir -p $OUT


bracken \
-d $DB \
-i $K2_REP/${sm}_report.txt \
-o $OUT/${sm}.bracken \
-r 150 \
-l S \
-t 10


