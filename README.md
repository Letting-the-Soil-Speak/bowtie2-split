# Bowtie2 Split
Our methods for running Bowtie2 on a lot of samples using a very large database such as the NCBI's core_nt. 

It should be noted here that our processing machine for this project has 2x Intel Xeon Gold 5218 (16 core) CPUs, and 1024GB of memory. The examples below are scaled to a machine of that capacity, but the same methods could be used on a much less capable machine with some adjustment. 

50GB Database chunks required a little over 100GB of memory in our experiments. If your compute gear has more than that, you could potentially use a larger `-s` size.


## Usage
```bash
python split_fasta.py \
    -i "/path/to/input.fasta" \
    -o "/output/path" \
    -s 50000        # Size in MB (50GB chunks)
```

## Building a Bowtie Index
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
