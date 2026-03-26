# FASTQ Quality Control Tool (Custom Implementation)

This project provides a pure Python implementation of a FASTQ data processing pipeline. It handles data loading, quality trimming, length filtering, and basic sequence statistics without using external bioinformatics libraries (like Biopython).

## Features
- **Data Load:** Reads FASTQ files line-by-line (memory-efficient).
- **Sliding Window Trimming:** Truncates reads when average Phred quality in a window (default size 5) drops below a threshold (default 30).
- **Length Filtering:** Removes reads shorter than a specified length (default 61 bp).
- **Statistics:** Calculates global GC-content and average Phred score for filtered reads.
- **Output:** Saves processed reads into a new FASTQ file.

## Usage
To use this script with your own data:
1. Open `bioinf_tool_Q_and_Trimming.py` in a text editor.
2. Scroll to the bottom of the script to the `if __name__ == "__main__":` block.
3. Change the filenames in the following line:
   ```python
   process_fastq('your_input_file.fastq', 'your_output_file.fastq')
   ```

## Key Functions:
- **get_phred_score:** Converts ASCII quality characters into Phred+33 numerical values.
- **sliding_window_trim:** Implements the sliding window algorithm. It scans the read from 5' to 3' and truncates it as soon as the average quality in a window (size 5) drops below 30.
- **calculate_gc_content:** Computes the GC percentage of sequences to monitor library composition.
- **process_fastq:** The main orchestrator. It reads the input file line-by-line (memory-efficiently), applies quality and length filters (min 61 bp), calculates global statistics (Average GC and Phred), and writes surviving reads to a new FASTQ file.

## Testing:
The solution was tested against command-line utilities (awk) and the Trimmomatic tool (via Docker). The results for maximal read length and total read counts matched the outputs of the professional tools, ensuring the correctness of the custom implementation.
