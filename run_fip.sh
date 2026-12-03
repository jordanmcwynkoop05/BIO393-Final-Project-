#!/bin/bash

################################################
# FIP RNA-seq Project
# Bash Workflow Automation
################################################

# Move to project directory
cd "FIP_RNAseq" || exit 1


# Initialize file counter
COUNT=0

# Loop through all RNA-seq count files
for file in data/supplementary/*.txt.gz
do

    # Count each file
    COUNT=$((COUNT + 1))


    # Check compressed file integrity
    if gzip -t "$file"; then
        echo "File is valid."
    else
        echo "Error: File is corrupted: $file"
        exit 1
    fi

done

# Confirm expected number of files
echo "Total files found: $COUNT"

if [ "$COUNT" -ne 24 ]; then
    echo "Error: Expected 24 count files."
    exit 1
fi

# Check that the R script exists
if [ ! -f "FIP_RNAseq_analysis.R" ]; then
    echo "Error: R analysis script not found."
    exit 1
fi

# Run R analysis
echo "All files passed. Starting R analysis..."

Rscript FIP_RNAseq_analysis.R

# Check whether R completed successfully
if [ $? -eq 0 ]; then
    echo "FIP RNA-seq workflow completed successfully!"
else
    echo "R analysis failed."
    exit 1
fi


