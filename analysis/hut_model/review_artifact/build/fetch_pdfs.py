# Download open-access PDFs (CC BY or similar) from the publishers' own open-access PDF links, sequentially.
# Local copies already downloaded earlier are copied instead. Output: review_artifact/pdf/<key>.pdf
import json, os, shutil, subprocess, time, urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "pdf")
CK = os.path.expanduser(os.environ.get("HUT_OUT", "~/ir_cube_checks/2026-11-30_epi_impact"))
meta = json.load(open(os.path.join(HERE, "epmc_meta.json")))

SPRINGER = ["asale2014", "corbel2010", "koudou2011", "kweka2017", "malima2013", "malima2008", "ngufor2014a",
            "ngufor2017", "tungu2010", "tungu2021", "bayili2017", "oumbouke2019b", "hughes2020", "kweka2019",
            "ngufor2022", "nounagnon2025", "agbevo2025", "sovegnon2024", "agbevo2024", "kibondo2022",
            "lissenden2025", "syme2023b", "syme2025", "tchouakui2023", "zahouli2023", "mahande2018",
            "yewhalaw2022", "menze2018"]
PLOS = {"ketoh2018": "plosone", "nguessan2016": "plosone", "ngufor2014b": "plosone", "pennetier2013": "plosone",
        "bayili2019": "plosone", "syme2021": "plosone", "oumbouke2019a": "plosone",
        "fagbohoun2026": "globalpublichealth", "martin2024a": "globalpublichealth"}
NATURE = ["syme2023a", "oruni2026"]
DIRECT = {
    "camara2018": "https://www.parasite-journal.org/articles/parasite/pdf/2018/01/parasite180043.pdf",
    "menze2020": "https://www.mdpi.com/2073-4425/11/2/143/pdf?version=1580304785",
    "djokotagne2025": "https://academic.oup.com/genetics/article-pdf/229/1/iyae181/61330263/iyae181.pdf",
    "tungu2021veeralin": "https://pmc.ncbi.nlm.nih.gov/articles/PMC8906063/pdf/main.pdf",
    "sanou2026": "https://www.researchsquare.com/article/rs-9258699/v1.pdf",
}
LOCAL = {
    "nash2021": f"{CK}/churcher_check/papers/nash2021.pdf",
    "churcher2024": f"{CK}/churcher_check/papers/churcher2024.pdf",
    "alou2026": f"{CK}/dual_ai/pbo/lit/alou2026/alou2026.pdf",
    "toe2018": f"{CK}/dual_ai/pbo/lit/toe2018/toe2018_edoc_unibas.pdf",
    "whopes2017": f"{CK}/dual_ai/pbo/lit/whopes_reports/whopes20_2017.pdf",
}

def url_for(k):
    doi = meta[k]["doi"] if k in meta else None
    if k in SPRINGER:
        host = {"1475-2875": "malariajournal", "s12936": "malariajournal", "1756-3305": "parasitesandvectors",
                "s13071": "parasitesandvectors", "s40249": "idpjournal", "s41182": "tropmedhealth"}
        h = next(v for p, v in host.items() if doi.split("/")[1].startswith(p))
        return f"https://{h}.biomedcentral.com/counter/pdf/{doi}"
    if k in PLOS:
        return f"https://journals.plos.org/{PLOS[k]}/article/file?id={doi}&type=printable"
    if k in NATURE:
        return f"https://www.nature.com/articles/{doi.split('/')[-1]}.pdf"
    return DIRECT.get(k)

def is_pdf(path):
    with open(path, "rb") as f:
        return f.read(5) == b"%PDF-"

os.makedirs(OUT, exist_ok=True)
for k, src in LOCAL.items():
    dst = os.path.join(OUT, f"{k}.pdf")
    if not os.path.exists(dst):
        shutil.copy(src, dst)
    print("local", k, os.path.getsize(dst))
for k in SPRINGER + list(PLOS) + NATURE + list(DIRECT):
    dst = os.path.join(OUT, f"{k}.pdf")
    if os.path.exists(dst) and is_pdf(dst):
        print("have", k); continue
    url = url_for(k)
    r = subprocess.run(["curl", "-sL", "-m", "180", "-o", dst,
                        "-w", "%{http_code} %{content_type}", url], capture_output=True, text=True)
    ok = os.path.exists(dst) and is_pdf(dst)
    print("get", k, r.stdout, "PDF" if ok else "NOT PDF", os.path.getsize(dst) if os.path.exists(dst) else 0)
    if not ok and os.path.exists(dst):
        os.remove(dst)
    time.sleep(1)
