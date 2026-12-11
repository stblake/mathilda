#!/usr/bin/env python3
"""check-pseudo-relocs.py -- can every PE image here load at any address?

USAGE
    python tools/package/check-pseudo-relocs.py <file.exe|file.dll|dir> ...

A directory is searched recursively for *.exe and *.dll.

MinGW's "auto-import" lets an image use a symbol exported by a DLL when the
import library gives it no way in: a variable referenced without
__declspec(dllimport), or a function the import library lists as DATA, with no
jmp thunk to call. The linker then records a *runtime pseudo-relocation*: at
startup the MinGW CRT (pseudo-reloc.c) adds the symbol's real address, read
from the import address table, into the referencing instruction. An x86-64
call or RIP-relative access holds a 32-bit displacement, so that only works
while the DLL lies within 2 GB of the image. Under high-entropy ASLR (the
default for every image GNU ld links) Windows places DLLs tens of GB away, and
the process dies before main with

    Mingw-w64 runtime failure:
    32 bit pseudo relocation at <site> out of range, targeting <symbol>, ...

Data that GCC reaches through a 64-bit ".refptr" slot gets a harmless 64-bit
pseudo-relocation. The release hit the 32-bit kind with a libflint built with
LTO (CMake's INTERPROCEDURAL_OPTIMIZATION): its import library exported every
function as DATA, and Mathilda.exe had 24,063 32-bit relocations into it
(tools/package/windows-flint.sh).

This reads each image's pseudo-relocation table (version 2, the GNU ld format:
a {0, 0, 1} header, then {IAT slot RVA, patched site RVA, bit width} entries),
names the DLL and variable behind each IAT slot from the import directory, and
fails if any entry is narrower than 64 bits. It is a static check: it does not
depend on where ASLR happens to load anything.

Pure Python 3, no dependencies. Exit 0 = clean, 1 = narrow relocations found,
2 = usage/parse error.
"""
import os
import struct
import sys

HEADER = struct.pack("<III", 0, 0, 1)


class PE:
    def __init__(self, path):
        with open(path, "rb") as f:
            self.data = f.read()
        d = self.data
        if d[:2] != b"MZ":
            raise ValueError("not a PE image (no MZ header)")
        pe = struct.unpack_from("<I", d, 0x3C)[0]
        if d[pe:pe + 4] != b"PE\0\0":
            raise ValueError("not a PE image (no PE signature)")
        coff = pe + 4
        nsec, = struct.unpack_from("<H", d, coff + 2)
        optsz, = struct.unpack_from("<H", d, coff + 16)
        opt = coff + 20
        magic, = struct.unpack_from("<H", d, opt)
        if magic != 0x20B:
            raise ValueError("not a PE32+ (x86-64) image")
        self.image_base, = struct.unpack_from("<Q", d, opt + 24)
        self.dll_chars, = struct.unpack_from("<H", d, opt + 70)
        ndirs, = struct.unpack_from("<I", d, opt + 108)
        self.dirs = [struct.unpack_from("<II", d, opt + 112 + 8 * i)
                     for i in range(min(ndirs, 16))]
        self.sections = []
        sec = opt + optsz
        for i in range(nsec):
            name, vsize, va, rawsz, rawptr = struct.unpack_from(
                "<8sIIII", d, sec + 40 * i)
            self.sections.append((name.rstrip(b"\0").decode("latin-1"),
                                  va, max(vsize, rawsz), rawptr, rawsz))

    def section_of(self, rva):
        for name, va, size, _, _ in self.sections:
            if va <= rva < va + size:
                return name
        return None

    def off(self, rva):
        for _, va, size, rawptr, rawsz in self.sections:
            if va <= rva < va + min(size, rawsz):
                return rawptr + rva - va
        return None

    def u32(self, rva):
        o = self.off(rva)
        return None if o is None else struct.unpack_from("<I", self.data, o)[0]

    def u64(self, rva):
        o = self.off(rva)
        return None if o is None else struct.unpack_from("<Q", self.data, o)[0]

    def cstr(self, rva):
        o = self.off(rva)
        if o is None:
            return "?"
        e = self.data.index(b"\0", o)
        return self.data[o:e].decode("latin-1")

    def iat_names(self):
        """{IAT slot RVA: 'dll!symbol'} from the import directory."""
        names = {}
        if len(self.dirs) < 2 or not self.dirs[1][0]:
            return names
        desc = self.dirs[1][0]
        while True:
            oft, _, _, name_rva, ft = (self.u32(desc + 4 * k) for k in range(5))
            if not (oft or name_rva or ft):
                break
            dll = self.cstr(name_rva)
            lookup = oft or ft
            i = 0
            while True:
                th = self.u64(lookup + 8 * i)
                if not th:
                    break
                if th >> 63:
                    sym = "#%d" % (th & 0xFFFF)
                else:
                    sym = self.cstr((th & 0x7FFFFFFF) + 2)
                names[ft + 8 * i] = "%s!%s" % (dll, sym)
                i += 1
            desc += 20
        return names

    def pseudo_relocs(self):
        """[(iat_rva, site_rva, bits)] of the version-2 pseudo-reloc table."""
        iat = self.iat_names()
        if not iat:
            return []
        lo, hi = min(iat), max(iat) + 8
        best = []
        d = self.data
        for _, va, _, rawptr, rawsz in self.sections:
            start = rawptr
            end = rawptr + rawsz
            pos = d.find(HEADER, start, end)
            while pos >= 0:
                ents = []
                p = pos + 12
                while p + 12 <= end:
                    sym, site, flags = struct.unpack_from("<III", d, p)
                    if not (lo <= sym < hi) or (flags & 0xFF) not in (8, 16, 32, 64):
                        break
                    ents.append((sym, site, flags & 0xFF))
                    p += 12
                if len(ents) > len(best):
                    best = ents
                pos = d.find(HEADER, pos + 4, end)
        return best


def images(args):
    for a in args:
        if os.path.isdir(a):
            for root, _, files in os.walk(a):
                for f in sorted(files):
                    if f.lower().endswith((".exe", ".dll")):
                        yield os.path.join(root, f)
        else:
            yield a


def main(argv):
    if len(argv) < 2:
        sys.stderr.write(__doc__)
        return 2
    bad = 0
    for path in images(argv[1:]):
        try:
            pe = PE(path)
            relocs = pe.pseudo_relocs()
            names = pe.iat_names()
        except (ValueError, struct.error, OSError) as e:
            print("check-pseudo-relocs: %s: %s" % (path, e))
            return 2
        narrow = [r for r in relocs if r[2] < 64]
        heva = "high-entropy-va" if pe.dll_chars & 0x20 else "no high-entropy-va"
        print("%s: %d pseudo-relocation(s), %d narrower than 64 bits (%s)"
              % (path, len(relocs), len(narrow), heva))
        seen = {}
        for sym, site, bits in narrow:
            key = (names.get(sym, "?"), bits)
            seen.setdefault(key, []).append(site)
        for (name, bits), sites in sorted(seen.items()):
            first = sites[0]
            print("    %2d-bit -> %-50s %d site(s), first at RVA 0x%x (%s)"
                  % (bits, name, len(sites), first, pe.section_of(first)))
        bad += len(narrow)
    if bad:
        print("check-pseudo-relocs: FAIL: %d relocation(s) narrower than 64 bits "
              "-- the image dies at startup when ASLR loads the DLL more than "
              "2 GB away" % bad)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
