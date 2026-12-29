"""Download OMIA's public list of published cat variants (omia.org) as a tab-separated table.
Usage: omia_table.py OUT.tsv"""
import re, sys, urllib.request
from html.parser import HTMLParser
URL = "https://omia.org/results/?search_type=advanced&gb_species_id=9685&result_type=variant"

class Table(HTMLParser):
    def __init__(self): super().__init__(); self.rows = []; self.row = self.cell = None
    def handle_starttag(self, tag, attrs):
        if tag == "tr": self.row = []
        elif tag in ("td", "th") and self.row is not None: self.cell = ""
    def handle_endtag(self, tag):
        if tag in ("td", "th") and self.cell is not None:
            self.row.append(re.sub(r"\s+", " ", self.cell).strip()); self.cell = None
        elif tag == "tr" and self.row: self.rows.append(self.row); self.row = None
    def handle_data(self, data):
        if self.cell is not None: self.cell += data

req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0 (cat-dna scripts)"})
t = Table(); t.feed(urllib.request.urlopen(req, timeout=60).read().decode())
n = sum(len(r) >= 16 for r in t.rows)
if n < 100 or not any(r[0] == "OMIA Variant ID" for r in t.rows):
    sys.exit("OMIA's page layout seems to have changed; could not read the variant table.")
open(sys.argv[1], "w").write("\n".join("\t".join(r) for r in t.rows) + "\n")
print(n - 1, "variants downloaded from OMIA")
