# Bowtie2 Split
Our methods for running Bowtie2 on a lot of samples using a very large database such as NCBI CoreNT. 

It should be noted here that our processing machine for this project has 2x Intel Xeon Gold 5218 (16 core) CPUs, and 1024GB of memory. The examples below are scaled to a machine of that capacity, but the same methods could be used on a much less capable machine with some adjustment. 


## Usage
1. Download the entire blastDB
    ```bash
    #!/usr/bin/env bash
    for lump in 00 01 02 03 04 05 06 07 08 09; do 
        wget https://ftp.ncbi.nlm.nih.gov/blast/db/core_nt.$lump.tar.gz; 
    done
    for lump in {10..74}; do 
        wget https://ftp.ncbi.nlm.nih.gov/blast/db/core_nt.$lump.tar.gz; 
    done
    for lump in {10..74}; do 
        wget https://ftp.ncbi.nlm.nih.gov/blast/db/core_nt.$lump.tar.gz.md5; 
    done
    ```

2. Unpack tar archives
    ```bash
    #!/usr/bin/env bash
    for file in *.tar; do 
        tar xf $file; 
    done
    ```
3. Blast the full database to FASTA

    Note: we used [non-rna-virus-ids.txt]() to eleminate more unneeded data from the database pre-processing. Our study does not focus on RNA or viruses, so we took the opportunity to exclude that data from an already very large database. 
    ```bash
    #!/bin/env bash

    blastdbcmd \
    -db /path/to/database/location \
    -outfmt "%a %g %t " \
    -entry all | grep -i -v RNA | grep -i -v virus > non-rna-virus-ids.txt
    ```
4. Script: [split_fasta.py](split_fasta.py)

    50GB Database chunks required a little over 100GB of memory in our experiments. If your compute gear has more than that, you could potentially use a larger `-s` size.
    ```bash
    python split_fasta.py \
        -i "/path/to/input.fasta" \
        -o "/output/path" \
        -s 50000        # Size in MB (50GB chunks)
    ```
5. Index with Bowtie2
    ```bash
    #!/bin/env bash

    INPUT_DIR=/path/to/split/fasta
    OUTPUT_DIR=/path/for/output/bt2l
    CHUNKS_TO_INDEX=9   # Integer for naming

    for i in $(seq -w 1 $CHUNKS_TO_INDEX); do
        CURRENT_OUTPUT_DIR="$OUTPUT_DIR/core_nt_00$i"
        mkdir -p "$CURRENT_OUTPUT_DIR"

        bowtie2-build --threads 32 "$INPUT_DIR$i.fasta" "$CURRENT_OUTPUT_DIR/core_nt_00$i"
    done

    ```
6. Running the workflow

    The next step after this is the workflow itself. These database chunks are made to be used with the `bowtie2_split` module, which will be described in more detail alongside the workflow itself.