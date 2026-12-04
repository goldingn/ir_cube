# Supplementary files of each open-access paper, from its Europe PMC full-text XML (JATS), mapped to the
# publisher's own file URLs. Light: one XML request per paper, then one HEAD request per file to check it.
# Output: build/supp_links.json  {key: [{label, title, file, url, status}]}
import json, os, re, subprocess, time, urllib.request, urllib.parse
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
meta = json.load(open(os.path.join(HERE, "epmc_meta.json")))
XL = "{http://www.w3.org/1999/xlink}href"
os.makedirs(os.path.join(HERE, "xml"), exist_ok=True)

def text(el):
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip() if el is not None else ""

def publisher_url(key, doi, fname):
    if doi.startswith("10.1186/") or doi.startswith("10.1038/"):
        return "https://static-content.springer.com/esm/art%3A" + urllib.parse.quote(doi, safe="") + "/MediaObjects/" + fname
    if doi.startswith("10.1371/"):
        m = re.match(r"(.*\.s\d+)\.", fname)
        jr = {"pone": "plosone", "pgph": "globalpublichealth"}[doi.split("journal.")[1].split(".")[0]]
        return f"https://journals.plos.org/{jr}/article/file?type=supplementary&id=10.1371/journal.{m.group(1)}" if m else None
    return None

out = {}
for key, v in meta.items():
    rec = v["rec"] or {}
    pmc = rec.get("pmcid")
    if not pmc:
        continue
    path = os.path.join(HERE, "xml", f"{pmc}.xml")
    if not os.path.exists(path):
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML"
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                open(path, "wb").write(r.read())
        except Exception as e:
            print(key, "no xml", e); continue
        time.sleep(0.3)
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as e:
        print(key, "bad xml", e); continue
    items, seen = [], set()
    parent = {c: p for p in root.iter() for c in p}
    for media in root.iter("media"):
        href = media.get(XL)
        if not href or href in seen:
            continue
        seen.add(href)
        sm = parent.get(media)
        box = sm if sm is not None and sm.tag == "supplementary-material" else media
        label = text(box.find("label")) or text(media.find("label"))
        title = (text(box.find("caption/title")) or text(media.find("caption/title")) or
                 text(box.find("caption/p"))[:200] or text(media.find("caption/p"))[:200])
        items.append({"label": label, "title": title, "file": href,
                      "url": publisher_url(key, v["doi"], href),
                      "pmc_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/bin/{href}"})
    for it in items:
        if it["url"]:
            r = subprocess.run(["curl", "-sL", "-r", "0-100", "-m", "60", "-o", "/dev/null", "-w", "%{http_code}", it["url"]],
                               capture_output=True, text=True)
            it["status"] = r.stdout.strip()
            time.sleep(0.2)
    out[key] = items
    print(key, pmc, len(items), [(i["label"], i.get("status")) for i in items], flush=True)
json.dump(out, open(os.path.join(HERE, "supp_links.json"), "w"), indent=1)
