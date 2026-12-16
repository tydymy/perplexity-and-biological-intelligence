"""Minimal random-access reader for an uncompressed FASTA (hg38), with its own index.

Avoids a pysam/pyfaidx dependency: the index is the standard .fai layout
(name, length, offset of first base, bases per line, bytes per line).
"""
from __future__ import annotations

import os
from pathlib import Path


def build_index(fasta: str | Path) -> Path:
    fasta = Path(fasta)
    fai = fasta.with_suffix(fasta.suffix + ".fai")
    if fai.exists():
        return fai
    rows = []
    with open(fasta, "rb") as fh:
        name = None
        offset = seqlen = linebases = linewidth = 0
        while True:
            pos = fh.tell()
            line = fh.readline()
            if not line:
                break
            if line.startswith(b">"):
                if name is not None:
                    rows.append((name, seqlen, offset, linebases, linewidth))
                name = line[1:].split()[0].decode()
                offset = fh.tell()
                seqlen = linebases = linewidth = 0
            else:
                n = len(line.rstrip(b"\r\n"))
                if linebases == 0:
                    linebases, linewidth = n, len(line)
                seqlen += n
            del pos
        if name is not None:
            rows.append((name, seqlen, offset, linebases, linewidth))
    with open(fai, "w") as out:
        for r in rows:
            out.write("\t".join(str(x) for x in r) + "\n")
    return fai


class Fasta:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        build_index(self.path)
        self.index: dict[str, tuple[int, int, int, int]] = {}
        with open(str(self.path) + ".fai") as fh:
            for line in fh:
                name, length, offset, linebases, linewidth = line.split("\t")
                self.index[name] = (int(length), int(offset), int(linebases), int(linewidth))
        self._fh = open(self.path, "rb")

    def chrom_length(self, chrom: str) -> int:
        return self.index[self._key(chrom)][0]

    def _key(self, chrom: str) -> str:
        if chrom in self.index:
            return chrom
        alt = f"chr{chrom}"
        if alt in self.index:
            return alt
        raise KeyError(chrom)

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """0-based, half-open. Out-of-range is padded with N."""
        length, offset, linebases, linewidth = self.index[self._key(chrom)]
        lpad = max(0, -start)
        rpad = max(0, end - length)
        s, e = max(0, start), min(length, end)
        if e <= s:
            return "N" * (end - start)
        byte_start = offset + s // linebases * linewidth + s % linebases
        byte_end = offset + (e - 1) // linebases * linewidth + (e - 1) % linebases + 1
        self._fh.seek(byte_start)
        raw = self._fh.read(byte_end - byte_start)
        seq = raw.replace(b"\n", b"").replace(b"\r", b"").decode().upper()
        return "N" * lpad + seq + "N" * rpad
