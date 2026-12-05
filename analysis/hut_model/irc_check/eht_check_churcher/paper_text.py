# Plain text of the open full texts (JATS XML) and PDFs the literature agent
# saved, and the sentences on the susceptibility bioassays.
import re, os, glob, subprocess, html
src = "/tmp/claude-1000/-home-nick-Dropbox-github-ir-cube/3758563e-5d26-42fd-a78a-181608595268/scratchpad/churcher_check/orig/"
out = "papers_text/"
for f in sorted(glob.glob(src + "*.xml")):
    t = open(f, encoding="utf-8", errors="ignore").read()
    t = re.sub(r"<(ref-list|back)[\s\S]*", "", t)
    t = re.sub(r"</(p|title|td|th|tr|caption|label)>", "\n", t)
    t = re.sub(r"<[^>]+>", "", t)
    t = html.unescape(re.sub(r"[ \t]+", " ", t))
    open(out + os.path.basename(f).replace(".xml", ".txt"), "w").write(t)
for f in sorted(glob.glob(src + "*.pdf")):
    subprocess.run(["pdftotext", "-layout", f, out + os.path.basename(f).replace(".pdf", ".txt")])
