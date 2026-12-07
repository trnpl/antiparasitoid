"""
extract_transfer_events.py   (step 1 of 2)
Collects every transfer-event line from the Ranger-DTL reconciliation files
(recon1, recon2, ...) in one folder, e.g. T7_outputfiles, into one text file.
Each kept line starts with the name of the recon file it came from.
The recon files are only read.

Output: <folder name minus _outputfiles>_transferevents.txt, saved NEXT TO the folder.
  e.g. C:\\work\\T7_outputfiles  ->  C:\\work\\T7_transferevents.txt

Usage:
    py extract_transfer_events.py "C:\\work\\T7_outputfiles"
"""
import re
import sys
from pathlib import Path

# 1. Input folder and output name.
if len(sys.argv) != 2:
    sys.exit("Usage: py extract_transfer_events.py <T#_outputfiles folder>")
folder = Path(sys.argv[1])
if not folder.is_dir():
    sys.exit(f"Folder not found: {folder}")
out_path = folder.parent / (folder.name.removesuffix("_outputfiles") + "_transferevents.txt")

# 2. Find recon1, recon2, ... and sort them by number (recon2 before recon10).
recon_name = re.compile(r"^recon(\d+)(\.txt)?$")
recon_files = sorted((f for f in folder.iterdir() if recon_name.match(f.name)),
                     key=lambda f: int(recon_name.match(f.name).group(1)))
if not recon_files:
    sys.exit(f"No recon files (recon1, recon2, ...) found in {folder}")

# 3. Transfer lines look like:  m141 = LCA[a, b]: Transfer, Mapping --> n16, Recipient --> n336
#    Matching "]: Transfer," skips the cost line, which also contains the word "Transfers".
transfer_line = re.compile(r"^m\d+ = LCA\[.+\]: Transfer, Mapping --> \S+, Recipient --> \S+$")
cost_line = re.compile(r"cost is: (\d+) \(Duplications: (\d+), Transfers: (\d+), Losses: (\d+)\)")

kept, implied_T, first_tree = [], set(), None
for recon in recon_files:
    text = recon.read_text(encoding="utf-8-sig")
    tree, cost = re.search(r"Gene Tree:\s*\n(.*)", text), cost_line.search(text)
    if not (tree and cost):
        sys.exit(f"{recon.name} does not look like a Ranger-DTL reconciliation file.")

    # 4. m-labels only mean the same node if every file has the same gene tree.
    first_tree = first_tree or tree.group(1).strip()
    if tree.group(1).strip() != first_tree:
        sys.exit(f"{recon.name} has a different gene tree from {recon_files[0].name}; stopping.")

    # 5. Keep the transfer lines, each labelled with its recon file name.
    kept += [f"{recon.name}\t{line}" for line in map(str.strip, text.splitlines()) if transfer_line.match(line)]

    # 6. Transfer cost implied by: total = 2*duplications + losses + T*transfers (Ranger defaults D=2, L=1).
    total, dups, transfers, losses = map(int, cost.groups())
    if transfers:
        implied_T.add(round((total - 2 * dups - losses) / transfers, 2))

# 7. Write a short header (lines starting with #), then the kept lines.
header = [f"# Source folder: {folder.resolve()}",
          f"# Reconciliation files read: {len(recon_files)}",
          f"# Implied transfer cost: {', '.join(f'{t:g}' for t in sorted(implied_T)) or 'n/a'}"]
out_path.write_text("\n".join(header + kept) + "\n", encoding="utf-8")
print(f"Read {len(recon_files)} recon files; kept {len(kept)} transfer lines")
print(f"Saved: {out_path}")
