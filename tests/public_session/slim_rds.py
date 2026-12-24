# Stream an .rds file (R serialization, XDR v2/v3, gzip or plain) without loading it, print its
# structure with byte sizes, and write a copy in which every vector longer than THRESHOLD is
# replaced by an empty one. Used to read the metadata and reductions of a Seurat object that is
# too large for the available RAM: readRDS() on the copy gives the same object minus the big
# matrices (counts/data/scale.data). Also prints value stats (sampled) for the dropped vectors,
# e.g. to check whether a "counts" slot holds integers.
# Usage: python3 slim_rds.py <in.rds> <print_depth> <out.rds> [threshold=50000000]
import gzip, struct, sys
f = gzip.open(sys.argv[1], 'rb', ) if open(sys.argv[1], 'rb').read(2) == b'\x1f\x8b' else open(sys.argv[1], 'rb')
MAXDEPTH = int(sys.argv[2]) if len(sys.argv) > 2 else 8
pos = 0
import array, math
OUT = gzip.open(sys.argv[3], 'wb', compresslevel=6) if len(sys.argv) > 3 else None
BIG = int(sys.argv[4]) if len(sys.argv) > 4 else 50_000_000; echo = True; STATS = []
def rd(n):
    global pos; b = f.read(n); pos += len(b)
    if len(b) != n: raise EOFError
    if echo and OUT: OUT.write(b)
    return b
def bigvec(t, n):
    # replace a big vector's payload by nothing; sample values for stats
    global echo, pos
    width = {10: 4, 13: 4, 14: 8, 24: 1}[t]
    if OUT: OUT.write(struct.pack('>i', 0))
    echo = False
    zeros = nonint = cnt = 0; mn = math.inf; mx = -math.inf; left = n * width
    while left > 0:
        k = min(left, 1 << 24); b = f.read(k); pos += len(b); left -= len(b)
        m = min(len(b) // width, 100000) * width
        a = array.array('d' if t == 14 else 'i', b[:m]); a.byteswap()
        for v in a:
            cnt += 1
            if v == 0: zeros += 1
            if t == 14 and v != int(v): nonint += 1
            if v < mn: mn = v
            if v > mx: mx = v
    echo = True
    STATS.append((t, n, cnt, zeros, nonint, mn, mx))
def skip(n):
    global pos
    if OUT and echo: rd(n); return
    while n > 0:
        k = min(n, 1 << 24); b = f.read(k); pos += len(b)
        if not b: raise EOFError
        n -= len(b)
def i32(): return struct.unpack('>i', rd(4))[0]
def length():
    n = i32()
    if n == -1: hi = i32(); lo = i32(); return (hi << 32) + (lo & 0xffffffff)
    return n
refs = []
NAMES = {1:'SYM',2:'LIST',3:'CLO',4:'ENV',5:'PROM',6:'LANG',9:'CHAR',10:'LGL',13:'INT',14:'REAL',15:'CPLX',16:'STR',17:'DOT',19:'VEC',20:'EXPR',21:'BCODE',22:'EXTPTR',23:'WEAKREF',24:'RAW',25:'S4',238:'ALTREP'}
class N:
    __slots__ = ('t','n','kids','attr','start','end','val','cls')
    def __init__(s, t): s.t=t; s.n=None; s.kids=[]; s.attr=None; s.start=pos; s.end=None; s.val=None; s.cls=None
def charsxp():
    n = i32()
    return None if n == -1 else rd(n).decode('utf-8', 'replace')
def item(flags=None):
    if flags is None: flags = i32()
    t = flags & 0xff; has_attr = flags & (1 << 9); has_tag = flags & (1 << 10)
    if t == 254: return None                      # NILVALUE
    if t in (242, 241, 253, 252, 251, 247): return N(t)
    if t == 255:                                  # REF
        idx = flags >> 8
        if idx == 0: idx = i32()
        return refs[idx - 1]
    if t in (247,): return N(t)
    if t in (250, 249, 248):                      # PACKAGE / NAMESPACE / PERSIST
        nd = N(t); i32(); k = i32(); nd.val = [ (item() or N(0)).val for _ in range(k)]; refs.append(nd); return nd
    if t == 1:                                    # SYMSXP
        nd = N(1); c = item(); nd.val = c.val if c else None; refs.append(nd); return nd
    if t == 4:                                    # ENVSXP
        nd = N(4); refs.append(nd); i32(); item(); item(); item(); a = item(); nd.attr = a; nd.end = pos; return nd
    if t in (2, 3, 5, 6, 17):                     # pairlist-like: attr, tag, car, cdr (iterate on cdr)
        head = N(t); cur = head
        while True:
            if has_attr: cur.attr = item()
            tag = item() if has_tag else None
            car = item(); cur.kids.append(((tag.val if tag else None), car))
            flags = i32(); t2 = flags & 0xff
            if t2 == 254: break
            if t2 not in (2, 3, 5, 6, 17):        # dotted pair: cdr is another kind of item
                cur.kids.append(('cdr', item(flags))); break
            has_attr = flags & (1 << 9); has_tag = flags & (1 << 10)
        head.end = pos; return head
    if t == 9:
        nd = N(9); nd.val = charsxp(); return nd
    if t == 238:                                  # ALTREP: info, state, attr
        nd = N(238); info = item(); state = item(); a = item(); nd.attr = a; nd.kids = [('state', state)]
        nd.val = info.kids[0][1].val if info and info.kids else None; nd.end = pos; return nd
    if t == 21:
        nd = N(21); i32(); bc1()
        if has_attr: nd.attr = item()
        nd.end = pos; return nd
    nd = N(t)
    if t in (10, 13, 14) and OUT is not None:
        global echo
        echo = False; nd.n = length(); echo = True
        if nd.n > BIG: bigvec(t, nd.n)
        else:
            if OUT: OUT.write(struct.pack('>i', nd.n) if nd.n < 2**31 - 1 else struct.pack('>iii', -1, nd.n >> 32, nd.n & 0xffffffff))
            rd((4 if t != 14 else 8) * nd.n)
    elif t in (10, 13): nd.n = length(); skip(4 * nd.n)
    elif t == 14: nd.n = length(); skip(8 * nd.n)
    elif t == 15: nd.n = length(); skip(16 * nd.n)
    elif t == 24: nd.n = length(); skip(nd.n)
    elif t == 16:
        nd.n = length(); vals = []
        for i in range(nd.n):
            fl = i32(); v = charsxp()
            if i < 50: vals.append(v)
        nd.val = vals
    elif t in (19, 20):
        nd.n = length(); nd.kids = [(None, item()) for _ in range(nd.n)]
    elif t == 25: pass
    elif t in (22, 23):
        refs.append(nd); item(); item()
    else: raise RuntimeError('type %d at %d' % (t, pos))
    if has_attr: nd.attr = item()
    nd.end = pos; return nd
def bclang(t):
    if t == 243: i32(); return
    if t in (244, 6, 2, 240, 239):
        if t == 244: i32(); t = i32()
        if t in (240, 239): item()
        item(); bclang(i32()); bclang(i32()); return
    item()
def bc1():
    item(); n = i32()
    for _ in range(n):
        t = i32()
        if t == 21: bc1()
        elif t in (6, 2, 244, 243, 240, 239): bclang(t)
        else: item()
def attrs(nd):
    d = {}
    if nd is not None and nd.attr is not None and nd.attr.t == 2:
        for tag, v in nd.attr.kids: d[tag] = v
    return d
def show(nd, name, depth, out):
    if nd is None: return
    a = attrs(nd); size = (nd.end or pos) - nd.start
    cls = a.get('class'); cls = (cls.val or [''])[0] if cls is not None and cls.t == 16 else ''
    dim = a.get('dim')
    desc = '%s%s %s%s n=%s %.1f MB%s' % ('  ' * depth, name, NAMES.get(nd.t, nd.t), (' <%s>' % cls) if cls else '', nd.n, size / 1e6,
            (' val=%s' % nd.val[:4]) if nd.t == 16 and nd.val else '')
    if size > 1e5 or depth < 4: out.append(desc)
    if depth >= MAXDEPTH: return
    kids = list(nd.kids)
    if nd.t in (19, 20):
        nm = a.get('names'); 
        if nm is not None and nm.val is not None and nd.n <= 50: kids = [(nm.val[i] if i < len(nm.val) else i, k) for i, (_, k) in enumerate(kids)]
    if nd.t == 25 or nd.t in (19, 20, 14, 13):
        for tag, v in a.items():
            if tag not in ('names', 'class', 'dim', 'dimnames', 'row.names') or (v is not None and (v.end or 0) - v.start > 1e7): kids.append(('@' + str(tag), v))
    for i, (tag, k) in enumerate(kids):
        if isinstance(k, N) and k.t in (1, 4, 248, 249, 250): continue
        show(k, str(tag) if tag is not None else '[%d]' % i, depth + 1, out)
hdr = rd(2); ver = i32(); i32(); i32()
if ver == 3: n = i32(); rd(n)
root = item(); out = []
show(root, 'root', 0, out); print('\n'.join(out)); print('total bytes', pos)
for st in STATS: print('BIG type=%d n=%d sampled=%d zeros=%d nonint=%d min=%g max=%g' % st)
if OUT: OUT.close()
