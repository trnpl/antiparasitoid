"""
count_transfer_support.py   (step 2 of 2)
Reads a *_transferevents.txt file from extract_transfer_events.py and counts how many
reconciliation files contain each distinct transfer: each distinct combination of
gene-tree node, Mapping (donor) and Recipient is counted separately.
Writes one line per distinct transfer, grouped by recipient. The input file is only read.

Output: <prefix>_transfersupport.txt, next to the input.
  e.g. T7_transferevents.txt -> T7_transfersupport.txt
  Each line:  55/100<TAB>m143 = LCA[a, b]: Transfer, Mapping --> n210, Recipient --> X

Usage:
    py count_transfer_support.py "C:\\work\\T7_transferevents.txt"
"""
import re
import sys
from collections import Counter
from pathlib import Path

# 1. Input file and output name.
if len(sys.argv) != 2:
    sys.exit("Usage: py count_transfer_support.py <*_transferevents.txt>")
in_path = Path(sys.argv[1])
if not in_path.is_file():
    sys.exit(f"Input file not found: {in_path}")
out_path = in_path.with_name(in_path.name.removesuffix("_transferevents.txt").removesuffix(".txt")
                             + "_transfersupport.txt")

# 2. The header says how many recon files were read; that is the denominator.
text = in_path.read_text(encoding="utf-8-sig")
found = re.search(r"^# Reconciliation files read: (\d+)", text, re.MULTILINE)
if not found:
    sys.exit("No '# Reconciliation files read' line found. Was this file made by extract_transfer_events.py?")
n_files = int(found.group(1))
lines = text.splitlines()

# 3. Event lines are "recon7<TAB>transfer line". Count each distinct transfer line.
#    A gene-tree node appears once per recon file, so a count is a number of recon files.
support = Counter(line.split("\t", 1)[1] for line in lines if "\t" in line)

# 4. Sort by recipient: species names A-Z first, then internal nodes in number order
#    (n15 before n196). Within one recipient: highest support first, then node order (m3 before m20).
def natural(name):                         # "n196" -> ["n", 196, ""], so numbers compare as numbers
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", name)]

def sort_key(item):
    transfer, count = item
    recipient = transfer.rsplit("Recipient --> ", 1)[1]
    return natural(recipient), -count, int(transfer[1:transfer.index(" ")]), transfer

body = [f"{count}/{n_files}\t{transfer}" for transfer, count in sorted(support.items(), key=sort_key)]
header = [line for line in lines if line.startswith("#")]
header.append(f"# Distinct transfers (node, Mapping, Recipient): {len(support)}")
out_path.write_text("\n".join(header + body) + "\n", encoding="utf-8")
print(f"{len(support)} distinct transfers from {n_files} reconciliations")
print(f"Saved: {out_path}")
