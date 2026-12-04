import sys, zipfile, re
for f in sys.argv[1:]:
    x = zipfile.ZipFile(f).read('word/document.xml').decode('utf8')
    x = re.sub(r'</w:tc>', ' | ', x)
    x = re.sub(r'</w:p>', '\n', x)
    x = re.sub(r'<[^>]+>', '', x)
    print('=====', f); print(x)
