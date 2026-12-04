# For each hosted PDF, the page on which each table / figure caption starts (first line starting
# "Table N" followed by a capitalised caption). Output: build/pdf_pages.json {key: {"pages": n, "Table 2": 5, ...}}
import json, os, re, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
PDF = os.path.join(HERE, "..", "pdf")
CAP = re.compile(r"^\s*(Table|TABLE|Fig\.|Figure|FIGURE)\s+(S?\d+(?:\.\d+)?)[\s\.:|]+[A-Z(]")
out = {}
for f in sorted(os.listdir(PDF)):
    if not f.endswith(".pdf"):
        continue
    key = f[:-4]
    info = subprocess.run(["pdfinfo", os.path.join(PDF, f)], capture_output=True, text=True).stdout
    n = int(re.search(r"Pages:\s+(\d+)", info).group(1))
    pages = {"pages": n}
    for p in range(1, n + 1):
        t = subprocess.run(["pdftotext", "-f", str(p), "-l", str(p), "-layout", os.path.join(PDF, f), "-"],
                           capture_output=True, text=True).stdout
        for line in t.splitlines():
            m = CAP.match(line)
            if m:
                kind = "Table" if m.group(1).lower() == "table" else "Fig"
                k = f"{kind} {m.group(2)}"
                pages.setdefault(k, p)
    out[key] = pages
    print(key, {k: v for k, v in pages.items()})
json.dump(out, open(os.path.join(HERE, "pdf_pages.json"), "w"), indent=1)
