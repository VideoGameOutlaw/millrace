#!/usr/bin/env python3
"""Decodes PNG files written by millrace with Python's zlib and checks them.

usage: python3 scripts/check-png.py FILE...
Verifies the signature, every chunk CRC, the zlib stream (including its
Adler-32, which zlib.decompress checks) and the scanline layout.
"""
import struct
import sys
import zlib


def check(path):
    data = open(path, "rb").read()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("bad signature")
    at = 8
    header = None
    idat = b""
    kinds = []
    while at < len(data):
        (length,) = struct.unpack(">I", data[at:at + 4])
        kind = data[at + 4:at + 8]
        body = data[at + 8:at + 8 + length]
        (crc,) = struct.unpack(">I", data[at + 8 + length:at + 12 + length])
        if zlib.crc32(kind + body) != crc:
            raise ValueError("bad CRC in %r" % kind)
        if kind == b"IHDR":
            header = struct.unpack(">IIBBBBB", body)
        if kind == b"IDAT":
            idat += body
        kinds.append(kind)
        at += 12 + length
    if kinds[0] != b"IHDR" or kinds[-1] != b"IEND" or header is None:
        raise ValueError("bad chunk order %r" % kinds)
    width, height, depth, colour = header[:4]
    if depth != 8 or colour != 2:
        raise ValueError("expected 8-bit RGB")
    raw = zlib.decompress(idat)
    stride = width * 3 + 1
    if len(raw) != height * stride:
        raise ValueError("scanline data has the wrong size")
    if any(raw[y * stride] != 0 for y in range(height)):
        raise ValueError("unexpected filter type")
    return width, height


def main(paths):
    if not paths:
        print(__doc__)
        return 2
    for path in paths:
        try:
            width, height = check(path)
        except (OSError, ValueError, struct.error, zlib.error) as err:
            print("FAIL %s: %s" % (path, err))
            return 1
        print("ok %s: %d x %d" % (path, width, height))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
