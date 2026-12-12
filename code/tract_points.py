"""tract_points.py - internal points (INTPTLAT, INTPTLON) of the 2010 tracts from the TIGER/Line 2019 tract file."""
import zipfile, struct
import pandas as pd


def tiger_points(zpath):
    z = zipfile.ZipFile(zpath); nm = {n.rsplit('.', 1)[-1].lower(): n for n in z.namelist()}; dbf = z.read(nm['dbf'])
    nrec, hlen, rlen = struct.unpack('<IHH', dbf[4:12]); fields = []; off = 32
    while dbf[off] != 0x0D:
        d = dbf[off:off + 32]; fields.append((d[:11].split(b'\0')[0].decode(), d[16])); off += 32
    rows = []
    for i in range(nrec):
        r = dbf[hlen + i * rlen: hlen + (i + 1) * rlen]; p = 1; rec = {}
        for name, ln in fields:
            rec[name] = r[p:p + ln].decode('latin-1').strip(); p += ln
        rows.append((rec['GEOID'], float(rec['INTPTLAT']), float(rec['INTPTLON'])))
    return pd.DataFrame(rows, columns=['GEOID', 'lat', 'lon']).set_index('GEOID')
