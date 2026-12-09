"""First-link crawl of English Wikipedia's ~1000 'vital articles' (level 3).
One light request per article (raw wikitext of the lead section), ~1 request/s, cached.
First link = first wikilink in the lead prose that is not inside a template, a file,
parentheses or italics (the usual 'getting to Philosophy' rule, applied to wikitext)."""
import re, json, time, sys, os, urllib.parse, subprocess
UA = "firstlink-art/0.1 (generic research script)"
CACHE = "data/raw_cache.json"
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
nreq = 0
def norm(t):
    t = t.replace('_', ' ').strip()
    t = re.sub(r'\s+', ' ', t)
    return t[:1].upper() + t[1:] if t else t
def fetch(title, section=True):
    global nreq
    key = title + ('' if section else '|full')
    if key in cache: return cache[key]
    url = "https://en.wikipedia.org/w/index.php?title=" + urllib.parse.quote(title.replace(' ', '_'), safe='') + "&action=raw" + ("&section=0" if section else "")
    for attempt in range(5):
        r = subprocess.run(["curl", "-s", "-m", "30", "-A", UA, "-w", "\n%{http_code}", url], capture_output=True)
        out = r.stdout.decode('utf8', 'replace')
        body, _, code = out.rpartition('\n')
        nreq += 1
        time.sleep(1.0)
        if code == '200': cache[key] = body; break
        if code == '404': cache[key] = None; break
        print('  http', code, title, file=sys.stderr); time.sleep(20 * (attempt + 1))
    else:
        raise SystemExit('blocked')
    if nreq % 25 == 0: json.dump(cache, open(CACHE, 'w'))
    return cache[key]
def strip_nested(s, op, cl):
    out = []; depth = 0; i = 0; n = len(s); lo, lc = len(op), len(cl)
    while i < n:
        if s.startswith(op, i): depth += 1; i += lo; continue
        if depth and s.startswith(cl, i): depth -= 1; i += lc; continue
        if not depth: out.append(s[i])
        i += 1
    return ''.join(out)
def strip_files(s):
    out = []; i = 0; n = len(s)
    while i < n:
        m = re.match(r'\[\[\s*(File|Image|Category)\s*:', s[i:i+20], re.I)
        if m:
            depth = 0
            while i < n:
                if s.startswith('[[', i): depth += 1; i += 2; continue
                if s.startswith(']]', i):
                    depth -= 1; i += 2
                    if depth == 0: break
                    continue
                i += 1
            continue
        out.append(s[i]); i += 1
    return ''.join(out)
def first_link(text):
    s = re.sub(r'<!--.*?-->', '', text, flags=re.S)
    s = re.sub(r'<ref[^>]*/>', '', s)
    s = re.sub(r'<ref[^>]*>.*?</ref>', '', s, flags=re.S)
    # templates that only wrap visible text: keep the text ({{lang|la|[[Imperium]]}} -> [[Imperium]])
    for _ in range(3):
        s = re.sub(r'\{\{\s*(?:lang|langx|transliteration|transl|nowrap|nobr|em)\s*\|(?:[^{}|]*\|)*?([^{}|]*(?:\[\[[^\]]*\]\][^{}|]*)*)\}\}', r'\1', s, flags=re.I)
    s = strip_nested(s, '{{', '}}')
    s = strip_nested(s, '{|', '|}')
    s = strip_files(s)
    s = re.sub(r'<[^>]+>', '', s)
    lines = [l for l in s.split('\n') if l.strip() and l.lstrip()[0] not in '|!:;=_' and not l.lstrip().startswith('[[File')]
    s = '\n'.join(lines)
    i = 0; n = len(s); par = 0; ital = False
    while i < n:
        c = s[i]
        if c == "'":
            j = i
            while j < n and s[j] == "'": j += 1
            k = j - i
            if k in (2, 5): ital = not ital
            i = j; continue
        if c in '(（': par += 1
        elif c in ')）': par = max(0, par - 1)
        elif s.startswith('[[', i):
            j = s.find(']]', i)
            if j < 0: break
            tgt = s[i+2:j].split('|')[0].split('#')[0]
            if par == 0 and not ital and tgt.strip() and ':' not in tgt:
                return norm(tgt)
            i = j + 2; continue
        i += 1
    return None
def resolve(title):
    """follow redirects; return (canonical title, lead wikitext)"""
    seen = []
    while True:
        t = fetch(title)
        if t is None: return title, None
        m = re.match(r'\s*#redirect\s*:?\s*\[\[([^\]|#]+)', t, re.I)
        if not m or title in seen: return title, t
        seen.append(title); title = norm(m.group(1))
if __name__ == '__main__':
    lst = fetch('Wikipedia:Vital articles/Level 3', section=False)
    starts = []
    for m in re.finditer(r'\[\[([^\]|#]+)(?:\|[^\]]*)?\]\]', lst):
        t = norm(m.group(1))
        if ':' in t: continue
        if t not in starts: starts.append(t)
    print(len(starts), 'starts', file=sys.stderr)
    nxt = {}; canon = {}
    def step(t):
        c, txt = resolve(t)
        canon[t] = c
        if c in nxt: return c
        nxt[c] = first_link(txt) if txt else None
        return c
    for k, s0 in enumerate(starts):
        t = s0; hops = 0
        while t is not None and hops < 60:
            fresh = canon.get(t, t) not in nxt
            c = step(t)
            if not fresh: break
            t = nxt[c]; hops += 1
        if k % 20 == 0:
            print(k, s0, len(nxt), nreq, file=sys.stderr, flush=True)
            json.dump(dict(starts=starts, nxt=nxt, canon=canon), open('data/firstlinks.json', 'w'))
    json.dump(cache, open(CACHE, 'w'))
    json.dump(dict(starts=starts, nxt=nxt, canon=canon), open('data/firstlinks.json', 'w'), indent=0)
    print('done', len(nxt), nreq, file=sys.stderr)
