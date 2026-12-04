# Inject src/data.json into src/page.html -> eht-review.html (the published page).
import json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
page = open(f"{ROOT}/src/page.html", encoding="utf-8").read()
data = json.dumps(json.load(open(f"{ROOT}/src/data.json")), separators=(",", ":"), ensure_ascii=False).replace("<", "\\u003c")
assert page.count("/*DATA*/") == 1
open(f"{ROOT}/eht-review.html", "w", encoding="utf-8").write(page.replace("/*DATA*/", data))
print("eht-review.html", os.path.getsize(f"{ROOT}/eht-review.html"), "bytes")
