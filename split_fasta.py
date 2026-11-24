import os, argparse

def parse_args():
    parser = argparse.ArgumentParser(description="Split BAM file by reference number")
    parser.add_argument('-i','--input', help='Input FASTA file to be split', required=True)
    parser.add_argument('-o','--output', help='Output prefix, no number or extension.', required=True)
    parser.add_argument('-s','--size', help="Target chunk size (Megabytes)", required=True, type=float)
    return parser.parse_args()

def split_fasta_by_size(input_file, output_prefix="split_fasta_size", target_size_mb=1000.0):
    target_size_bytes = target_size_mb * 1024 * 1024  # Convert MB to bytes
    current_entries_buffer = []
    current_buffer_size = 0
    file_count = 0

    with open(input_file, 'r') as infile:
        for line in infile:
            line_bytes = len(line.encode('utf-8'))
            
            if line.startswith('>'):
                if current_entries_buffer:  
                    if current_buffer_size + line_bytes > target_size_bytes:
                        file_count += 1
                        output_filename = f"{output_prefix}_part{file_count:03d}.fasta"
                        with open(output_filename, 'w') as outfile:
                            for item_line in current_entries_buffer:
                                outfile.write(item_line) # item_line already includes newline
                        
                        print(f"Wrote {output_filename} (approx {current_buffer_size / (1024*1024):.2f} MB)")
                        current_entries_buffer = []
                        current_buffer_size = 0
                current_entries_buffer.append(line)
                current_buffer_size += line_bytes
            else:
                if current_entries_buffer: # Ensure we're inside an entry
                    current_entries_buffer.append(line)
                    current_buffer_size += line_bytes
                else:
                    print(f"Warning: Skipping sequence line '{line.strip()}' before a header in {input_file}")

        if current_entries_buffer:
            file_count += 1
            output_filename = f"{output_prefix}_part{file_count:03d}.fasta"
            with open(output_filename, 'w') as outfile:
                for item_line in current_entries_buffer:
                    outfile.write(item_line)
            print(f"Wrote {output_filename} (approx {current_buffer_size / (1024*1024):.2f} MB)")

    print(f"\nSuccessfully split '{input_file}' into {file_count} files based on size.")

if __name__ == "__main__":
    args = parse_args()
    split_fasta_by_size(args.input, args.output, args.size)
