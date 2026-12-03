#!/usr/bin/env bash

DIR=database

mkdir -p $DIR

# Download NCBI taxonomy files that maps sequence accessions to taxon IDs. 
# Issue: Although k2 build runs download-taxonomy, download-library in one command, initial run of k2 build didn't download the taxonomy files therefore it stalled halfway. Hence, k2 download-taxonomy was run before k2 build.

k2 download-taxonomy --db $DIR
k2 build --standard --db $DIR --threads 24 



