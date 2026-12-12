"""read_rds.py - read an R .rds file (R serialization, XDR format) into Python objects, without R.

  from read_rds import read_rds
  obj = read_rds('model1_tob.rds')        # lists -> RList (dict-like, keeps order), vectors -> RVector
Supports what saved model fits contain: lists, atomic vectors (logical, integer, double, complex, character, raw),
attributes (names, dim, dimnames, class), pairlists, symbols, environments (read, not evaluated), references and the
compact ALTREP sequences and wrappers. Closures and bytecode are read structurally and not used.
"""
import gzip, bz2, lzma, struct
import numpy as np

NA_INT = -2147483648


class RVector:
    def __init__(self, kind, data, attrs=None):
        self.kind, self.data, self.attrs = kind, data, attrs or {}

    @property
    def names(self):
        n = self.attrs.get('names')
        return list(n.data) if n is not None else None

    @property
    def dim(self):
        d = self.attrs.get('dim')
        return tuple(int(x) for x in d.data) if d is not None else None

    def array(self):
        """Data with R's column-major dim applied."""
        d = self.dim
        return np.asarray(self.data).reshape(d, order='F') if d else np.asarray(self.data)

    def dimnames(self):
        dn = self.attrs.get('dimnames')
        if dn is None:
            return None
        return [None if (v is None or isinstance(v, RNull)) else list(v.data) for v in dn.values]

    def __repr__(self):
        return 'RVector(%s, len=%d, attrs=%s)' % (self.kind, len(self.data), list(self.attrs))


class RNull:
    def __repr__(self):
        return 'NULL'


class RList:
    """A generic vector (R list): values in order, names if present."""
    def __init__(self, values, attrs=None):
        self.values, self.attrs = values, attrs or {}

    @property
    def names(self):
        n = self.attrs.get('names')
        return list(n.data) if n is not None else [None] * len(self.values)

    def __getitem__(self, key):
        if isinstance(key, int):
            return self.values[key]
        return self.values[self.names.index(key)]

    def keys(self):
        return self.names

    def __contains__(self, key):
        return key in self.names

    def __repr__(self):
        return 'RList(%s)' % self.names


class RObj:
    def __init__(self, kind, **kw):
        self.kind = kind; self.__dict__.update(kw)

    def __repr__(self):
        return 'RObj(%s)' % self.kind


class Reader:
    def __init__(self, buf):
        self.b, self.p, self.refs = buf, 0, []

    def int(self):
        v = struct.unpack_from('>i', self.b, self.p)[0]; self.p += 4; return v

    def length(self):
        n = self.int()
        if n == -1:
            hi, lo = self.int(), self.int(); n = (hi << 32) + lo
        return n

    def header(self):
        fmt = self.b[:2]
        if fmt != b'X\n':
            raise ValueError('only the XDR (binary) serialization format is supported, found %r' % fmt)
        self.p = 2
        version = self.int(); self.int(); self.int()
        if version == 3:
            n = self.int(); self.p += n                                  # native encoding
        return version

    def item(self):
        flags = self.int()
        t, has_attr, has_tag = flags & 0xFF, bool(flags & (1 << 9)), bool(flags & (1 << 10))
        if t == 254:                                                   # NILVALUE
            return RNull()
        if t in (253, 252, 251, 250, 242, 241):                        # global, unbound, missing, base ns, empty, base
            return RObj('special%d' % t)
        if t == 255:                                                   # REFSXP
            idx = flags >> 8
            if idx == 0:
                idx = self.int()
            return self.refs[idx - 1]
        if t in (247, 249, 248):                                       # persist, namespace, package
            if t == 247:
                raise ValueError('persistent references are not supported')
            self.int()                                                 # 0
            n = self.int(); info = [self.item() for _ in range(n)]
            o = RObj('namespace', info=info); self.refs.append(o); return o
        if t == 1:                                                     # SYMSXP
            name = self.item(); o = RObj('symbol', name=name); self.refs.append(o); return o
        if t == 4:                                                     # ENVSXP
            o = RObj('environment'); self.refs.append(o)
            self.int(); o.enclos = self.item(); o.frame = self.item(); o.hashtab = self.item(); o.attr = self.item()
            return o
        if t in (2, 6, 3, 5, 17, 239, 240):                            # pairlist-like
            elems = []
            while True:
                attr = self.item() if has_attr else None
                tag = self.item() if has_tag else None
                car = self.item()
                elems.append((tag, car, attr))
                nf = self.int(); nt = nf & 0xFF
                if nt not in (2, 6, 3, 5, 17, 239, 240):
                    self.p -= 4
                    cdr = self.item()
                    break
                has_attr, has_tag = bool(nf & (1 << 9)), bool(nf & (1 << 10))
            return RObj('pairlist', elems=elems, last=cdr)
        if t == 9:                                                     # CHARSXP
            n = self.int()
            if n == -1:
                return None
            s = self.b[self.p:self.p + n].decode('utf-8', 'replace'); self.p += n; return s
        if t in (10, 13):                                              # logical, integer
            n = self.length()
            a = np.frombuffer(self.b, '>i4', n, self.p).astype(np.int64); self.p += 4 * n
            a = np.where(a == NA_INT, np.iinfo(np.int64).min, a)
            return self._attrs(RVector('logical' if t == 10 else 'integer', a), has_attr)
        if t == 14:                                                    # double
            n = self.length()
            a = np.frombuffer(self.b, '>f8', n, self.p).astype(np.float64); self.p += 8 * n
            return self._attrs(RVector('double', a), has_attr)
        if t == 15:                                                    # complex
            n = self.length()
            a = np.frombuffer(self.b, '>f8', 2 * n, self.p).astype(np.float64); self.p += 16 * n
            return self._attrs(RVector('complex', a[0::2] + 1j * a[1::2]), has_attr)
        if t == 16:                                                    # character
            n = self.length()
            return self._attrs(RVector('character', [self.item() for _ in range(n)]), has_attr)
        if t == 24:                                                    # raw
            n = self.length(); a = self.b[self.p:self.p + n]; self.p += n
            return self._attrs(RVector('raw', a), has_attr)
        if t in (19, 20):                                              # list, expression
            n = self.length()
            v = [self.item() for _ in range(n)]
            o = RList(v)
            if has_attr:
                o.attrs = self._attr_dict(self.item())
            return o
        if t == 238:                                                   # ALTREP
            info = self.item(); state = self.item(); attr = self.item()
            o = self._altrep(info, state)
            if not isinstance(attr, RNull) and isinstance(o, (RVector, RList)):
                o.attrs = self._attr_dict(attr)
            return o
        if t == 25:                                                    # S4
            return RObj('S4', attr=self.item() if has_attr else None)
        if t == 21:
            raise ValueError('bytecode objects are not supported')
        raise ValueError('unsupported SEXP type %d at byte %d' % (t, self.p))

    def _attr_dict(self, pl):
        d = {}
        if isinstance(pl, RObj) and pl.kind == 'pairlist':
            for tag, car, _ in pl.elems:
                d[tag.name if isinstance(tag, RObj) else str(tag)] = car
        return d

    def _attrs(self, v, has_attr):
        if has_attr:
            v.attrs = self._attr_dict(self.item())
        return v

    def _altrep(self, info, state):
        cls = info.elems[0][1].name if isinstance(info, RObj) else ''
        if cls == 'compact_intseq':
            n, start, step = state.data[:3]
            return RVector('integer', (start + step * np.arange(int(n))).astype(np.int64))
        if cls == 'compact_realseq':
            n, start, step = state.data[:3]
            return RVector('double', start + step * np.arange(int(n)))
        if cls.startswith('wrap_'):
            return state.values[0] if isinstance(state, RList) else state.elems[0][1]
        if cls == 'deferred_string':
            x = state.elems[0][1]
            return RVector('character', [repr(float(v)) if x.kind == 'double' else str(int(v)) for v in x.data])
        raise ValueError('unsupported ALTREP class %s' % cls)


def read_rds(path):
    raw = open(path, 'rb').read()
    for opener in (gzip.decompress, bz2.decompress, lzma.decompress):
        try:
            raw = opener(raw); break
        except Exception:
            continue
    r = Reader(raw)
    r.header()
    return r.item()


def matrix_frame(v):
    """An R matrix (RVector with dim and dimnames) as a pandas DataFrame."""
    import pandas as pd
    a = v.array()
    dn = v.dimnames() or [None, None]
    return pd.DataFrame(a, index=dn[0], columns=dn[1])
