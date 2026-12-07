"""Parse CDLI ATF Proto-Elamite texts into data/pe.json: per text, ordered entries with surface, line,
non-numeric signs, numerals [(count, N-sign)], damage flags."""
import sys, re, json
src, out = sys.argv[1], sys.argv[2]
texts = []; cur = None; surface = None
num_re = re.compile(r'(\d+)\((N\d+[A-Z]?\d*[a-z]?)\)')
for line in open(src, encoding='utf-8'):
    line = line.rstrip('\n')
    if line.startswith('&P'):
        pid, _, name = line[1:].partition('=')
        cur = {'id': pid.strip(), 'name': name.strip(), 'entries': [], 'lang': None}; texts.append(cur); surface = 'obverse'
        continue
    if cur is None: continue
    if line.startswith('#atf: lang'): cur['lang'] = line.split()[-1]; continue
    if line.startswith('@'):
        tag = line[1:].split()[0]
        if tag in ('obverse', 'reverse', 'top', 'bottom', 'left', 'right', 'edge', 'seal'): surface = tag
        continue
    m = re.match(r"^(\d+'?\.)\s*(.*)$", line)
    if not m: continue
    body = m.group(2)
    if ',' in body:
        sig, _, nums = body.partition(',')
    else:
        sig, nums = ('', body) if num_re.search(body) and not re.search(r'M\d{3}', body) else (body, '')
    signs = re.findall(r'\|[^|]+\||M\d{3}[^\s,]*|x', sig)
    numerals = [(int(c), s) for c, s in num_re.findall(nums)]
    dmg = bool(re.search(r'[#\[\]]|\.\.\.|n\(|\?', nums)) or (not numerals and bool(nums.strip()))
    sdmg = bool(re.search(r'[#\[\]]|\.\.\.|\bx\b', sig))
    cur['entries'].append({'surface': surface, 'line': m.group(1), 'signs': signs, 'numerals': numerals,
                           'damaged': dmg, 'signs_damaged': sdmg, 'raw': body})
json.dump(texts, open(out, 'w'), indent=0)
n_e = sum(len(t['entries']) for t in texts)
print(len(texts), 'texts', n_e, 'entries')
import collections
c = collections.Counter(s for t in texts for e in t['entries'] for _, s in e['numerals'])
print(c.most_common(40))
