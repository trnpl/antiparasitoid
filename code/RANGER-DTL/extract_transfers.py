"""
extract_transfers.py
Reads an AggregateRanger output file and writes a new text file that contains
only the gene-tree nodes where Transfers >= 1. The input file is only read.

Output: <input name>_transferonly.txt, saved in the same folder as the input.

Usage:
    py extract_transfers.py "C:\\path\\Resolution11_AggregateOutput.txt"
"""
import re
import sys
from pathlib import Path

# 1. Check that exactly one file name was given on the command line.
if len(sys.argv) != 2:
    print("Usage: py extract_transfers.py <AggregateOutput.txt>")
    sys.exit(1)

# 2. Turn the text the user typed into a Path object and make sure the file exists.
in_path = Path(sys.argv[1])
if not in_path.is_file():
    print(f"Input file not found: {in_path}")
    sys.exit(1)

# 3. Build the output name: same folder, same base name, plus "_transferonly.txt".
out_path = in_path.with_name(in_path.stem + "_transferonly.txt")

# 4. The pattern we look for: the word Transfers, an equals sign, then a number.
pattern = re.compile(r"Transfers\s*=\s*(\d+)")

# 5. Read the input line by line and keep the lines with Transfers >= 1.
kept = []
with open(in_path, encoding="utf-8-sig") as infile:
    for line in infile:
        match = pattern.search(line)
        if match and int(match.group(1)) >= 1:
            kept.append(line.rstrip("\n"))

# 6. Write the kept lines to the new file (the input file is never opened for writing).
with open(out_path, "w", encoding="utf-8") as outfile:
    for line in kept:
        outfile.write(line + "\n")

# 7. Report what happened.
print(f"Kept {len(kept)} node(s) with Transfers >= 1")
print(f"Saved: {out_path}")
