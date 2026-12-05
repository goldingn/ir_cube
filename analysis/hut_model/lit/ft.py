# download full text from Europe PMC XML, falling back to PMC HTML; save as plain text
import sys, urllib.request, re, html
pmc = sys.argv[1]
def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120 Safari/537.36"})
    return urllib.request.urlopen(req, timeout=60).read().decode('utf8', 'ignore')
try:
    x = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML")
except Exception as e:
    print("EPMC failed:", e)
    x = get(sys.argv[2] if len(sys.argv) > 2 else f"https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/")
    x = re.sub(r'(?s)<(script|style)[^>]*>.*?</\1>', ' ', x)
t = re.sub(r'<[^>]+>', ' ', x)
t = html.unescape(re.sub(r'\s+', ' ', t))
open(f"{pmc}.txt", "w").write(t)
print(len(t))
