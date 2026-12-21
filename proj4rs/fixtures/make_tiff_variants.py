"""Derive tiled / big-endian / predictor-2 variants of a stripped float32 GeoTIFF grid."""
import struct, sys, zlib

TYPES = {1: ('B', 1), 2: ('s', 1), 3: ('H', 2), 4: ('I', 4), 11: ('f', 4), 12: ('d', 8), 16: ('Q', 8)}

def read_tiff(path):
    b = open(path, 'rb').read()
    e = '<' if b[:2] == b'II' else '>'
    assert struct.unpack(e + 'H', b[2:4])[0] == 42
    off = struct.unpack(e + 'I', b[4:8])[0]
    n = struct.unpack(e + 'H', b[off:off + 2])[0]
    tags = {}
    for i in range(n):
        p = off + 2 + 12 * i
        t, ty, c = struct.unpack(e + 'HHI', b[p:p + 8])
        f, sz = TYPES[ty]
        data = b[p + 8:p + 12] if sz * c <= 4 else b[struct.unpack(e + 'I', b[p + 8:p + 12])[0]:][:sz * c]
        if ty == 2:
            v = data[:c]
        else:
            v = list(struct.unpack(e + f * c, data[:sz * c]))
        tags[t] = (ty, v)
    return b, e, tags

def decode(path):
    b, e, tags = read_tiff(path)
    w, h = tags[256][1][0], tags[257][1][0]
    spp = tags[277][1][0]
    planar = tags.get(284, (3, [1]))[1][0] == 2
    assert tags[259][1][0] == 8 and tags[317][1][0] == 3 and tags[258][1][0] == 32
    rps = tags.get(278, (4, [h]))[1][0]
    offs, cnts = tags[273][1], tags[279][1]
    bands = spp if planar else 1
    cspp = 1 if planar else spp
    per_band = -(-h // rps)
    # values[s][y][x]
    vals = [[[0.0] * w for _ in range(h)] for _ in range(spp)]
    for k, (o, c) in enumerate(zip(offs, cnts)):
        band, j = divmod(k, per_band)
        raw = bytearray(zlib.decompress(b[o:o + c]))
        stride = w * cspp * 4
        for r in range(len(raw) // stride):
            row = raw[r * stride:(r + 1) * stride]
            for i in range(cspp, len(row)):
                row[i] = (row[i] + row[i - cspp]) & 0xff
            n = len(row) // 4
            fl = [struct.unpack('>f', bytes(row[bb * n + i] for bb in range(4)))[0] for i in range(n)]
            y = j * rps + r
            for x in range(w):
                for s in range(cspp):
                    vals[band + s][y][x] = fl[x * cspp + s]
    return tags, w, h, spp, vals

def encode_chunk(vals, x0, y0, cw, ch, bands, e, pred, comp):
    """Encode one chunk (full encoded size, zero padded) for the given sample bands."""
    spp = len(bands)
    out = bytearray()
    for r in range(ch):
        row = []
        for x in range(cw):
            for s in bands:
                y, xx = y0 + r, x0 + x
                row.append(vals[s][y][xx] if y < len(vals[0]) and xx < len(vals[0][0]) else 0.0)
        if pred == 3:
            bs = [struct.pack('>f', v) for v in row]
            n = len(bs)
            sh = bytearray(bs[i][bb] for bb in range(4) for i in range(n))
            for i in range(len(sh) - 1, spp - 1, -1):
                sh[i] = (sh[i] - sh[i - spp]) & 0xff
            out += sh
        elif pred == 2:
            ints = [struct.unpack('<I', struct.pack('<f', v))[0] for v in row]
            d = ints[:spp] + [(ints[i] - ints[i - spp]) & 0xffffffff for i in range(spp, len(ints))]
            out += b''.join(struct.pack(e + 'I', v) for v in d)
        else:
            out += b''.join(struct.pack(e + 'f', v) for v in row)
    return zlib.compress(bytes(out)) if comp == 8 else bytes(out)

def write(path, src_tags, w, h, spp, vals, e, tiled, planar, pred, comp, csize):
    bands = spp if planar else 1
    chunks = []
    if tiled:
        tw, th = csize
        for band in range(bands):
            for j in range(-(-h // th)):
                for i in range(-(-w // tw)):
                    chunks.append(encode_chunk(vals, i * tw, j * th, tw, th,
                                               [band] if planar else list(range(spp)), e, pred, comp))
    else:
        rps = csize
        for band in range(bands):
            for j in range(-(-h // rps)):
                chunks.append(encode_chunk(vals, 0, j * rps, w, min(rps, h - j * rps),
                                           [band] if planar else list(range(spp)), e, pred, comp))
    drop = {273, 278, 279, 284, 317, 259, 322, 323, 324, 325}
    tags = {t: v for t, v in src_tags.items() if t not in drop}
    tags[259] = (3, [comp])
    tags[284] = (3, [2 if planar else 1])
    if pred != 1:
        tags[317] = (3, [pred])
    if tiled:
        tags[322] = (3, [csize[0]]); tags[323] = (3, [csize[1]])
        tags[324] = (4, [0] * len(chunks)); tags[325] = (4, [len(c) for c in chunks])
    else:
        tags[278] = (3, [csize])
        tags[273] = (4, [0] * len(chunks)); tags[279] = (4, [len(c) for c in chunks])

    def layout(offsets_tag, data_start):
        ifd_size = 2 + 12 * len(tags) + 4
        extra = bytearray()
        entries = []
        base = 8 + ifd_size
        for t in sorted(tags):
            ty, v = tags[t]
            f, sz = TYPES[ty]
            data = bytes(v) if ty == 2 else struct.pack(e + f * len(v), *v)
            c = len(v)
            if len(data) <= 4:
                entries.append(struct.pack(e + 'HHI', t, ty, c) + data.ljust(4, b'\0'))
            else:
                if len(extra) % 2: extra += b'\0'
                entries.append(struct.pack(e + 'HHI', t, ty, c) + struct.pack(e + 'I', base + len(extra)))
                extra += data
        return ifd_size, entries, extra

    # First pass to compute where chunk data starts
    ifd_size, entries, extra = layout(None, 0)
    start = 8 + ifd_size + len(extra)
    offs, o = [], start
    for c in chunks:
        offs.append(o); o += len(c)
    tags[324 if tiled else 273] = (4, offs)
    ifd_size, entries, extra = layout(None, 0)
    assert 8 + ifd_size + len(extra) == start
    out = (b'II' if e == '<' else b'MM') + struct.pack(e + 'HI', 42, 8)
    out += struct.pack(e + 'H', len(tags)) + b''.join(entries) + struct.pack(e + 'I', 0)
    out += extra
    out += b''.join(chunks)
    open(path, 'wb').write(out)

if __name__ == '__main__':
    src, outdir = sys.argv[1], sys.argv[2]
    tags, w, h, spp, vals = decode(src)
    print('source', w, h, spp)
    base = outdir + '/es_cat_icgc_100800401'
    # Tiled, band interleaved, tile size not dividing the image (image-tiff#403 case)
    write(base + '_tiled_planar.tif', tags, w, h, spp, vals, '<', True, True, 3, 8, (16, 16))
    # Tiled, pixel interleaved, big endian, uncompressed
    write(base + '_tiled_be.tif', tags, w, h, spp, vals, '>', True, False, 1, 1, (16, 16))
    # Strips, pixel interleaved, big endian, horizontal predictor, truncated last strip
    write(base + '_strips_pred2_be.tif', tags, w, h, spp, vals, '>', False, False, 2, 8, 5)
