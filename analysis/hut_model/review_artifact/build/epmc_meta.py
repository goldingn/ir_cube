# Fetch Europe PMC metadata (PMCID, licence, open-access flag, full-text links) for every source paper.
# Light: one request per DOI, sequential. Output: build/epmc_meta.json
import json, time, urllib.request, urllib.parse, os

DOIS = {
    "asale2014": "10.1186/1756-3305-7-131",
    "corbel2010": "10.1186/1475-2875-9-113",
    "ketoh2018": "10.1371/journal.pone.0192492",
    "koudou2011": "10.1186/1475-2875-10-172",
    "kweka2017": "10.1186/s40249-016-0220-z",
    "malima2013": "10.1186/1756-3305-6-296",
    "malima2008": "10.1186/1475-2875-7-38",
    "mosha2008": "10.1179/136485908X278829",
    "nguessan2016": "10.1371/journal.pone.0165925",
    "ngufor2014a": "10.1186/1475-2875-13-396",
    "ngufor2017": "10.1186/s12936-017-1987-5",
    "ngufor2016stm": "10.1126/scitranslmed.aad3270",
    "ngufor2014b": "10.1371/journal.pone.0083897",
    "pennetier2013": "10.1371/journal.pone.0075134",
    "toe2018": "10.1111/mve.12316",
    "tungu2010": "10.1186/1475-2875-9-21",
    "tungu2021": "10.1186/s12936-021-03716-z",
    "guillet2001": "10.1046/j.1365-2915.2001.00288.x",
    "bayili2017": "10.1186/s12936-017-1846-4",
    "oumbouke2019b": "10.1186/s13071-019-3796-x",
    "bayili2019": "10.1371/journal.pone.0226191",
    "hughes2020": "10.1186/s13071-019-3872-2",
    "kweka2019": "10.1186/s12936-019-2973-x",
    "syme2021": "10.1371/journal.pone.0245804",
    "ngufor2022": "10.1186/s12936-022-04041-9",
    "nounagnon2025": "10.1186/s13071-025-07038-w",
    "agbevo2025": "10.1186/s12936-026-06039-z",
    "camara2018": "10.1051/parasite/2018042",
    "oumbouke2019a": "10.1371/journal.pone.0215074",
    "syme2023a": "10.1038/s41598-023-39140-3",
    "sovegnon2024": "10.1186/s13071-024-06372-9",
    "agbevo2024": "10.1186/s12936-024-05199-0",
    "fagbohoun2026": "10.1371/journal.pgph.0005306",
    "kibondo2022": "10.1186/s13071-022-05207-9",
    "lissenden2025": "10.1186/s12936-025-05264-2",
    "martin2024a": "10.1371/journal.pgph.0002586",
    "oruni2026": "10.1038/s41598-025-34493-3",
    "sanou2026": "10.21203/rs.3.rs-9258699/v1",
    "syme2023b": "10.1186/s12936-023-04648-6",
    "syme2025": "10.1186/s13071-025-06743-w",
    "tchouakui2023": "10.1186/s40249-023-01132-w",
    "zahouli2023": "10.1186/s12936-023-04455-z",
    "alou2026": "10.21203/rs.3.rs-11627205/v1",
    "mahande2018": "10.1186/s41182-018-0118-5",
    "menze2020": "10.3390/genes11020143",
    "nguessan2010": "10.1016/j.trstmh.2010.08.008",
    "yewhalaw2022": "10.1186/s12936-022-04263-x",
    "tungu2021veeralin": "10.1016/j.crpvbd.2021.100030",
    "nash2021": "10.1016/j.crpvbd.2021.100047",
    "churcher2024": "10.1016/S2214-109X(24)00329-2",
    "gleave2021": "10.1002/14651858.CD012776.pub3",
}
EXTRA_PMC = {"menze2018": "PMC6117958", "djokotagne2025": "PMC11708915"}

out = {}
def get(url):
    for attempt in range(2):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            err = e
            time.sleep(2)
    raise err

for key, doi in DOIS.items():
    q = urllib.parse.quote(f'DOI:"{doi}"')
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={q}&format=json&resultType=core"
    d = get(url)
    res = d.get("resultList", {}).get("result", [])
    out[key] = {"doi": doi, "hits": len(res), "rec": res[0] if res else None}
    print(key, len(res), res[0].get("pmcid") if res else None, res[0].get("license") if res else None, res[0].get("isOpenAccess") if res else None)
    time.sleep(0.3)
for key, pmc in EXTRA_PMC.items():
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=PMCID:{pmc}&format=json&resultType=core"
    d = get(url)
    res = d.get("resultList", {}).get("result", [])
    out[key] = {"doi": res[0].get("doi") if res else None, "hits": len(res), "rec": res[0] if res else None}
    print(key, len(res), res[0].get("doi") if res else None, res[0].get("license") if res else None)
json.dump(out, open(os.path.join(os.path.dirname(__file__), "epmc_meta.json"), "w"), indent=1)
