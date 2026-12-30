# Random subsets of FCS files, compensated with the matrix that the FlowJo workspace applies to each file.
# Usage: python3 compensated_subset.py <workspace> <FCS folder> <out folder> <events per file> <file name pattern>
import re, sys, glob, os, urllib.parse
import numpy as np
wsp, src, out, n, pattern = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
text = open(wsp, encoding='utf8', errors='ignore').read()
matrix = {}
for s in re.split(r'<Sample>', text)[1:]:
    name = os.path.basename(urllib.parse.unquote(re.search(r'<DataSet uri="([^"]+)"', s)[1]))
    m = re.search(r'<transforms:spilloverMatrix.*?</transforms:spilloverMatrix>', s, re.S)[0]
    chan = re.findall(r'<data-type:parameter data-type:name="([^"]+)"', m[:m.index('</data-type:parameters>')])
    rows = re.findall(r'<transforms:spillover data-type:parameter="([^"]+)"[^>]*>(.*?)</transforms:spillover>', m, re.S)
    M = np.eye(len(chan))
    for frm, body in rows:
        for to, v in re.findall(r'data-type:parameter="([^"]+)"\s+transforms:value="([^"]+)"', body): M[chan.index(frm), chan.index(to)] = float(v)
    assert len(rows) == len(chan)
    matrix[name] = (chan, M)
for f in sorted(glob.glob(os.path.join(src, '[!.]*.fcs'))):
    b = os.path.basename(f)
    if not re.search(pattern, b): continue
    if b not in matrix: print('no matrix for', b); continue
    h = open(f, 'rb').read(3000000); s, e = int(h[10:18]), int(h[18:26]); t = h[s:e + 1].decode('latin1'); q = t[1:].split(t[0]); k = {a.strip().upper(): v.strip() for a, v in zip(q[::2], q[1::2])}
    p, tot = int(k['$PAR']), int(k['$TOT']); names = [k[f'$P{i}N'] for i in range(1, p + 1)]
    ty = ('<' if k['$BYTEORD'].startswith('1') else '>') + ('f4' if k['$DATATYPE'] == 'F' else 'u4'); assert {k[f'$P{i}B'] for i in range(1, p + 1)} == {'32'}
    x = np.memmap(f, ty, 'r', int(k['$BEGINDATA']), (tot, p)); i = np.sort(np.random.default_rng(1).choice(tot, min(n, tot), replace=False))
    x = np.asarray(x[i], float); large = float(k['$P5R']) > 1e9
    if large: x /= 1e4
    chan, M = matrix[b]; j = [names.index(c) for c in chan]; x[:, j] = x[:, j] @ np.linalg.inv(M)
    keep = [a for a, c in enumerate(names) if re.match(r'(FSC|SSC|FS00|SS02)', c) or c in chan]; x = x[:, keep].astype('<f4')
    kv = [('$BEGINANALYSIS', '0'), ('$ENDANALYSIS', '0'), ('$BEGINSTEXT', '0'), ('$ENDSTEXT', '0'), ('$BYTEORD', '1,2,3,4'), ('$DATATYPE', 'F'), ('$MODE', 'L'), ('$NEXTDATA', '0'), ('$TOT', str(len(x))), ('$PAR', str(len(keep)))]
    for a, c in enumerate(keep, 1): kv += [(f'$P{a}N', names[c]), (f'$P{a}B', '32'), (f'$P{a}E', '0,0'), (f'$P{a}R', '214748' if large else k[f'$P{c+1}R'])] + ([(f'$P{a}S', k[f'$P{c+1}S'])] if k.get(f'$P{c+1}S') else [])
    body = lambda u, v: '|' + '|'.join(z for y in [('$BEGINDATA', f'{u:012d}'), ('$ENDDATA', f'{v:012d}')] + kv for z in y) + '|'
    a = 256 + len(body(0, 0).encode('latin1')); raw = x.tobytes(); z = a + len(raw) - 1
    open(os.path.join(out, b), 'wb').write(f'FCS3.0    {256:8d}{a-1:8d}{a:8d}{z:8d}{0:8d}{0:8d}'.ljust(256).encode() + body(a, z).encode('latin1') + raw)
    print(b, tot, len(x), end='; ')
