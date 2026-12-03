#!/usr/bin/env bash

DB=database

bracken-build \
-d $DB \
-t 30 \
-k 35 \
-l 135 \
-x ~/kraken2
