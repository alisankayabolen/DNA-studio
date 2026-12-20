#!/bin/sh
# Modülleri tek bir index.html içinde birleştirir — Claude artifact gibi
# tek dosya isteyen yerler için. Çıktı: dna-single.html
set -e
out=dna-single.html
python3 - "$out" <<'PY'
import re, sys, glob
out = sys.argv[1]
html = open('index.html', encoding='utf-8').read()
css  = open('style.css', encoding='utf-8').read()
html = html.replace('<link rel="stylesheet" href="style.css">',
                    '<style>' + css + '</style>')
mods = sorted(glob.glob('dna-[0-9][0-9].js'))
js   = ''.join(open(m, encoding='utf-8').read() for m in mods)
html = re.sub(r'(<script src="dna-\d\d\.js"></script>\n?)+',
              lambda m: '<script>' + js + '</script>', html, count=1)
open(out, 'w', encoding='utf-8').write(html)
print(out, len(html), 'bayt,', len(mods), 'modül')
PY
