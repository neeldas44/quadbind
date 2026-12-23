"""Extract a PDF page's embedded images as PNG, with the standard library only.

The supplementary figures that hold the binding constants are bitmaps pasted
into Word, so pdftotext returns only the caption. There is no pdftoppm on this
machine and no PDF library, so this pulls the image XObjects straight out of the
file: inflate the stream, then wrap the raw samples in a PNG.

shortcut: handles 8-bit FlateDecode and DCTDecode images only, which is what
these files contain; a CCITT or JPX image would need a real PDF library.

Run: python pdfimg.py <file.pdf> <page> [page ...]
"""
import re
import struct
import sys
import zlib

OBJ = re.compile(rb"(\d+)\s+0\s+obj\b")
PAGE = re.compile(rb"/Type\s*/Page[^s]")


def objects(data):
    """Byte offset of every `N 0 obj`, last definition winning."""
    return {int(m.group(1)): m.start() for m in OBJ.finditer(data)}


def body(data, off):
    end = data.find(b"endobj", off)
    return data[off:end if end != -1 else len(data)]


def stream_of(chunk):
    i = chunk.find(b"stream")
    if i == -1:
        return b""
    i += len(b"stream")
    while chunk[i:i + 1] in (b"\r", b"\n"):
        i += 1
    j = chunk.rfind(b"endstream")
    out = chunk[i:j if j != -1 else len(chunk)]
    # The spec puts an EOL before `endstream`; it is not part of the data.
    if out.endswith(b"\n"):
        out = out[:-1]
    if out.endswith(b"\r"):
        out = out[:-1]
    return out


def png(path, w, h, comps, raw):
    """Write 8-bit grey (1), RGB (3) or RGBA (4) samples as a PNG."""
    ctype = {1: 0, 3: 2, 4: 6}[comps]
    rows = bytearray()
    stride = w * comps
    for y in range(h):
        rows.append(0)
        rows += raw[y * stride:(y + 1) * stride]

    def chunk(tag, payload):
        return (struct.pack(">I", len(payload)) + tag + payload
                + struct.pack(">I", zlib.crc32(tag + payload) & 0xFFFFFFFF))

    with open(path, "wb") as fh:
        fh.write(b"\x89PNG\r\n\x1a\n")
        fh.write(chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, ctype, 0, 0, 0)))
        fh.write(chunk(b"IDAT", zlib.compress(bytes(rows), 6)))
        fh.write(chunk(b"IEND", b""))


def page_offsets(data):
    offs = objects(data)
    out = []
    for num, off in sorted(offs.items(), key=lambda kv: kv[1]):
        if PAGE.search(body(data, off)[:400]):
            out.append(num)
    return out


def images_on(data, page_num):
    """XObject numbers referenced by the Nth page (1-based)."""
    offs = objects(data)
    pages = page_offsets(data)
    if not 1 <= page_num <= len(pages):
        return []
    chunk = body(data, offs[pages[page_num - 1]])
    res = re.search(rb"/Resources\s+(\d+)\s+0\s+R", chunk)
    if res:
        chunk = body(data, offs[int(res.group(1))])
    return [int(n) for n in re.findall(rb"/Im\d+\s+(\d+)\s+0\s+R", chunk)]


def save(data, num, out):
    offs = objects(data)
    if num not in offs:
        return None
    chunk = body(data, offs[num])
    w = int(re.search(rb"/Width\s+(\d+)", chunk).group(1))
    h = int(re.search(rb"/Height\s+(\d+)", chunk).group(1))
    raw = stream_of(chunk)
    if b"/DCTDecode" in chunk:
        open(out + ".jpg", "wb").write(raw)
        return out + ".jpg"
    raw = zlib.decompress(raw)
    comps = len(raw) // (w * h)
    if comps not in (1, 3, 4):
        return None
    png(out + ".png", w, h, comps, raw)
    return out + ".png"


def selftest():
    # A hand-built 2x2 RGB image must come back as a readable PNG.
    png("_t.png", 2, 2, 3, bytes([1, 2, 3] * 4))
    d = open("_t.png", "rb").read()
    assert d[:8] == b"\x89PNG\r\n\x1a\n" and b"IHDR" in d and b"IEND" in d
    import os
    os.remove("_t.png")
    assert stream_of(b"<<>>\nstream\r\nABC\nendstream") == b"ABC"
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    path = sys.argv[1]
    data = open(path, "rb").read()
    print("pages found: %d" % len(page_offsets(data)), file=sys.stderr)
    for p in sys.argv[2:]:
        for k, num in enumerate(images_on(data, int(p))):
            out = "%s_p%s_%d" % (path.rsplit(".", 1)[0], p, k)
            got = save(data, num, out)
            print("page %s obj %d -> %s" % (p, num, got))


if __name__ == "__main__":
    main()
