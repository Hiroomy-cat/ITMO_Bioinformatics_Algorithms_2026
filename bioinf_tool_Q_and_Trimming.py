import os

def get_phred_score(char):
    """Converts the ASCII quality symbol to the number Phred+33"""
    return ord(char) - 33

def calculate_gc_content(sequence):
    """Calculates the percentage of GC content in a row"""
    if not sequence:
        return 0
    gc_count = sequence.upper().count('G') + sequence.upper().count('C')
    return (gc_count / len(sequence)) * 100

def sliding_window_trim(sequence, quality_string, window_size=5, threshold=30):
    """
    Trims a read by quality (sliding window).
    Returns the trimmed sequence and the quality string.
    """
    scores = [get_phred_score(q) for q in quality_string]
    cut_point = len(scores)
    
    for i in range(len(scores) - window_size + 1):
        window_avg = sum(scores[i : i + window_size]) / window_size
        if window_avg < threshold:
            cut_point = i
            break
            
    return sequence[:cut_point], quality_string[:cut_point]

def process_fastq(input_file, output_file, min_length=61):
    """The main function of data processing"""
    total_reads = 0
    passed_reads = 0
    total_gc = 0
    total_phred = 0
    total_bases = 0

    with open(input_file, 'r') as f_in, open(output_file, 'w') as f_out:
        while True:
            # We read a block of 4 lines (one read)
            header = f_in.readline().strip()
            if not header: break
            seq = f_in.readline().strip()
            plus = f_in.readline().strip()
            qual = f_in.readline().strip()
            
            total_reads += 1

            # 1. Trimming by quality (Sliding Window)
            trimmed_seq, trimmed_qual = sliding_window_trim(seq, qual)

            # 2. Trimming by length
            if len(trimmed_seq) >= min_length:
                passed_reads += 1
                
                # Save the filtered read
                f_out.write(f"{header}\n{trimmed_seq}\n{plus}\n{trimmed_qual}\n")
                
                # collect statistics for filtered data
                total_gc += (trimmed_seq.upper().count('G') + trimmed_seq.upper().count('C'))
                total_phred += sum(get_phred_score(q) for q in trimmed_qual)
                total_bases += len(trimmed_seq)

    # Output of results
    if passed_reads > 0:
        avg_gc = (total_gc / total_bases) * 100
        avg_phred = total_phred / total_bases
        print(f"Processing complete.")
        print(f"Total reads: {total_reads}")
        print(f"Reads passed filter: {passed_reads}")
        print(f"Global GC-content: {avg_gc:.2f}%")
        print(f"Global Average Phred Score: {avg_phred:.2f}")
    else:
        print("No reads passed filters.")

if __name__ == "__main__":
    # Replace 'reads.fastq' with your file name!!!
    process_fastq('reads.fastq', 'filtered_reads.fastq')
