import json
from pathlib import Path

jp = Path(__file__).resolve().parents[1] / "07_Scientific_Bibliography_and_Clinical_Index/MASTER_SCIENTIFIC_BIBLIOGRAPHY_INDEX.json"
mp = Path(__file__).resolve().parents[1] / "07_Scientific_Bibliography_and_Clinical_Index/MASTER_SCIENTIFIC_BIBLIOGRAPHY_INDEX.md"

with open(jp, "r", encoding="utf-8") as f:
    d = json.load(f)

lines = [
    "# Master Scientific Bibliography & Clinical Trials Index",
    "## Comprehensive Catalog of Peer-Reviewed Literature, Genomic Data Platforms, and Benchmark Studies",
    "",
    "This index contains all external peer-reviewed publications, clinical trials, sequencing platforms, and algorithmic references supporting the TIMO v2 Precision Oncology Dissertation.",
    "",
    "| ID | Disease / Field | Target Gene(s) / Drug | First Author & Journal | Year | DOI / PMID | Clinical Verdict / Role in Thesis |",
    "| :---: | :--- | :--- | :--- | :---: | :--- | :--- |"
]

for e in d["entries"]:
    pmid = e.get("pmid")
    pmid_str = f"<br>PMID: {pmid}" if pmid and pmid != "N/A" else ""
    doi = e.get("doi", "N/A")
    url = e.get("url", "#")
    doi_link = f"[{doi}]({url})" if doi != "N/A" else "N/A"
    lines.append(f"| **{e['id']}** | {e['disease']} | `{e['target_gene']}` ({e['drug']}) | {e['authors']} | {e['year']} | {doi_link}{pmid_str} | {e['role_in_thesis']} |")

with open(mp, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("Successfully synced markdown bibliography index!")
