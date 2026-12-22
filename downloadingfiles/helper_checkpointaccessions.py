import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from biowzrd.reads import PATTERN, inventory
from biowzrd.tables import output

def extract_accession(filename):
    match = PATTERN.fullmatch(filename)
    return match.group(1) if match else None

def create_accession_set(directory):
    return {row["Accession"] for row in inventory(directory)}

def save_checkpoint(accessions, output_file):
    with output(output_file) as f:
        for acc in sorted(accessions):
            f.write(f"{acc}\n")

def main():
    parser = argparse.ArgumentParser(description="Create checkpoint file of accessions in a directory.")
    parser.add_argument("directory", help="Path to directory containing gzipped FASTQ files")
    parser.add_argument("-o", "--output", default="completed_accessions.txt", help="Checkpoint output file (default: completed_accessions.txt)")
    
    args = parser.parse_args()
    
    accessions = create_accession_set(args.directory)
    save_checkpoint(accessions, args.output)
    
    print(f"Checkpoint file saved to {args.output} with {len(accessions)} accessions.")

if __name__ == "__main__":
    main()
