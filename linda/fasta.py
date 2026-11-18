"""Random access to an indexed FASTA file (samtools faidx .fai).

インデックス（samtools faidx の .fai）を使って、FASTA ファイルの任意の区間を読み出す。
Used in Step 3 to cut out the reference segment around each indel.
段階3で、各インデルの周辺のリファレンス配列を切り出すのに使う。
"""
import os
from .util import run


class Fasta:
    """Indexed FASTA file. / インデックス付きの FASTA ファイル。

    path : FASTA file / FASTA ファイル
    idx  : {sequence name: (length, byte offset, bases per line, bytes per line)}
           {配列名: (長さ, 先頭のバイト位置, 1行の塩基数, 1行のバイト数)}（.fai の内容）
    fh   : open file handle (binary) / 開いたファイル（バイナリ）
    """
    def __init__(self, path):
        self.path = path
        fai = path + ".fai"
        if not os.path.exists(fai):                    # make the index if missing / 索引がなければ作る
            run(f"samtools faidx '{path}'")
        self.idx = {}
        with open(fai) as f:
            for line in f:
                name, length, offset, lb, lw = line.split("\t")[:5]
                self.idx[name] = (int(length), int(offset), int(lb), int(lw))
        self.fh = open(path, "rb")

    def length(self, chrom):
        """Length of a sequence (bp). / 配列の長さ（bp）。"""
        return self.idx[chrom][0]

    def fetch(self, chrom, start, end):
        """Return the sequence of [start, end) in upper case; 0-based, half-open, clipped to the sequence.

        区間 [start, end) の配列を大文字で返す（0 始まり、終点を含まない。配列の端で切り詰める）。
        """
        length, offset, lb, lw = self.idx[chrom]
        start, end = max(0, start), min(length, end)
        if end <= start:
            return ""
        # byte positions of the first and last bases (line breaks are skipped)
        # 最初と最後の塩基のバイト位置（改行を考慮）
        s = offset + (start // lb) * lw + start % lb
        e = offset + ((end - 1) // lb) * lw + (end - 1) % lb + 1
        self.fh.seek(s)
        return self.fh.read(e - s).decode().replace("\n", "").replace("\r", "").upper()
