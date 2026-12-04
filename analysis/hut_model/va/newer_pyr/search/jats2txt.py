# Convert JATS full-text XML (Europe PMC) to plain text with tables as pipe-separated rows
import sys, re
import xml.etree.ElementTree as ET
def txt(e):
    return re.sub(r'\s+', ' ', ''.join(e.itertext())).strip()
def table_rows(tw):
    out = []
    lab = tw.find('label'); cap = tw.find('caption')
    out.append('TABLE ' + (txt(lab) if lab is not None else '') + ': ' + (txt(cap) if cap is not None else ''))
    for tr in tw.iter('tr'):
        cells = []
        for c in tr:
            if c.tag in ('td', 'th'):
                span = int(c.get('colspan', '1'))
                cells.extend([txt(c)] + [''] * (span - 1))
        out.append(' | '.join(cells))
    for fn in tw.iter('table-wrap-foot'):
        out.append('FOOT: ' + txt(fn))
    return out
def walk(e, out):
    for ch in e:
        if ch.tag == 'table-wrap':
            out.extend(table_rows(ch)); out.append('')
        elif ch.tag == 'title':
            out.append('## ' + txt(ch))
        elif ch.tag == 'p':
            # paragraph text without nested tables
            s = re.sub(r'\s+', ' ', ''.join(t for t in ch.itertext())).strip()
            out.append(s); out.append('')
            for tw in ch.iter('table-wrap'):
                out.extend(table_rows(tw)); out.append('')
        elif ch.tag == 'fig':
            out.append('FIGURE ' + txt(ch)); out.append('')
        elif ch.tag in ('ref-list',):
            continue
        else:
            walk(ch, out)
root = ET.parse(sys.argv[1]).getroot()
if root.tag == "pmc-articleset": root = root.find("article")
out = []
am = root.find('.//article-meta')
if am is not None:
    t = am.find('.//article-title'); out.append('TITLE: ' + (txt(t) if t is not None else ''))
    for x in am.iter('article-id'): out.append(f"ID {x.get('pub-id-type')}: {x.text}")
    pd = am.find('.//pub-date'); 
    if pd is not None: out.append('PUBDATE: ' + txt(pd))
    auth = [txt(n.find('surname')) + ' ' + txt(n.find('given-names')) for n in am.iter('name') if n.find('surname') is not None]
    out.append('AUTHORS: ' + '; '.join(auth[:8]))
    ab = am.find('abstract')
    if ab is not None: out.append('ABSTRACT: ' + txt(ab))
body = root.find('body')
if body is not None: walk(body, out)
for sm in root.iter('supplementary-material'):
    out.append('SUPP: ' + txt(sm) + ' ' + ' '.join(x.get('{http://www.w3.org/1999/xlink}href', '') for x in sm.iter() if x.get('{http://www.w3.org/1999/xlink}href')))
print('\n'.join(out))
