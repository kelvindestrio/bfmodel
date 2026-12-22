"""Prints the CHANGELOG section of one version (used by the GitHub build for the release notes)."""
import sys
v = sys.argv[1]; out = []; on = False
for line in open("CHANGELOG.md", encoding="utf-8"):
    if line.startswith("## "):
        on = line[3:].startswith(v)
        continue
    if on:
        out.append(line)
print("".join(out).strip() or f"Blast Furnace Model {v}")
