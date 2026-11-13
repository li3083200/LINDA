"""Random access to an indexed FASTA file (samtools faidx .fai)."""
import os
from .util import run


class Fasta:
    def __init__(self, path):
        self.path = path
        fai = path + ".fai"
        if not os.path.exists(fai):
            run(f"samtools faidx '{path}'")
        self.idx = {}
        with open(fai) as f:
            for line in f:
                name, length, offset, lb, lw = line.split("\t")[:5]
                self.idx[name] = (int(length), int(offset), int(lb), int(lw))
        self.fh = open(path, "rb")

    def length(self, chrom):
        return self.idx[chrom][0]

    def fetch(self, chrom, start, end):
        """0-based, half-open [start, end); clipped to the sequence."""
        length, offset, lb, lw = self.idx[chrom]
        start, end = max(0, start), min(length, end)
        if end <= start:
            return ""
        s = offset + (start // lb) * lw + start % lb
        e = offset + ((end - 1) // lb) * lw + (end - 1) % lb + 1
        self.fh.seek(s)
        return self.fh.read(e - s).decode().replace("\n", "").replace("\r", "").upper()
