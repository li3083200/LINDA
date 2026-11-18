#!/usr/bin/env python3
"""Make a small synthetic dataset for testing LINDA.

A random 'reference' genome (3 chromosomes) is created, together with a diploid
'sample' whose two haplotypes carry known insertions/deletions (150-350 bp),
SNPs and a few duplicated segments (to exercise the specificity filter).
HiFi-like reads (10-20 kb, 0.1% errors) are simulated from the two haplotypes.
A second 'cultivar' genome is created for primer evaluation.

Outputs (in the output directory):
  ref.fa, sample.hap1.fa, cultivar2.fa, reads.fq.gz, truth.tsv

LINDA の動作確認用の小さな模擬データを作る。ランダムな「リファレンス」（3染色体）と、
既知の挿入・欠失（150–350 bp）、SNP、重複領域（特異性の判定を試すため）をもつ二倍体の
「試料」を作り、その2つのハプロタイプから HiFi 相当のリード（10–20 kb、誤り0.1%）を作る。
評価用に2つ目の「品種」ゲノムも作る。truth.tsv は正解のインデルの一覧。
"""
import argparse, gzip, os, random

# random sequence of length n / 長さ n のランダム配列
def rnd(n, r): return "".join(r.choice("ACGT") for _ in range(n))

def mutate_snps(seq, rate, r):
    """Introduce SNPs at the given rate. / 指定した頻度で SNP を入れる。"""
    s = list(seq)
    for i in range(len(s)):
        if r.random() < rate:
            s[i] = r.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)

def apply(seq, events):
    """events: list of (pos, type, length, insseq); applied right to left.
    挿入・欠失を右から順に配列に加える。"""
    for pos, t, L, ins in sorted(events, reverse=True):
        seq = seq[:pos] + seq[pos + L:] if t == "DEL" else seq[:pos] + ins + seq[pos:]
    return seq

def wfa(path, recs):
    with open(path, "w") as f:
        for n, s in recs:
            f.write(f">{n}\n")
            for i in range(0, len(s), 80): f.write(s[i:i + 80] + "\n")

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--outdir", default="test_data")
    ap.add_argument("--chrom-len", type=int, default=300000)
    ap.add_argument("--n-indels", type=int, default=12, help="indels per chromosome")
    ap.add_argument("--depth", type=int, default=15, help="read depth per haplotype")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    r = random.Random(a.seed)
    os.makedirs(a.outdir, exist_ok=True)
    ref, h1, h2, c2, truth = [], [], [], [], []
    for c in range(1, 4):
        name = f"chr{c}"
        seq = rnd(a.chrom_len, r)
        # two duplicated 3-kb segments per chromosome (paralog-like)
        for _ in range(2):
            src = r.randrange(5000, a.chrom_len - 10000); dst = r.randrange(5000, a.chrom_len - 10000)
            seg = seq[src:src + 3000]
            seq = seq[:dst] + seg + seq[dst + 3000:]
        ref.append((name, seq))
        slots = sorted(r.sample(range(20, a.chrom_len // 1000 - 20), a.n_indels))
        ev1, ev2, evc = [], [], []
        for k, sl in enumerate(slots):
            pos = sl * 1000 + r.randrange(100, 400)
            L = r.randrange(150, 351)
            t = "DEL" if k % 3 != 2 else "INS"   # two thirds are deletions in the sample
            ins = rnd(L, r) if t == "INS" else ""
            zyg = r.choice(["HOM", "HET"])
            e = (pos, t, L, ins)
            ev1.append(e)
            if zyg == "HOM": ev2.append(e)
            if r.random() < 0.5: evc.append(e)
            truth.append((name, pos, t, L, zyg))
        hap1 = mutate_snps(apply(seq, ev1), 0.002, r)
        hap2 = mutate_snps(apply(seq, ev2), 0.002, r)
        cul = mutate_snps(apply(seq, evc), 0.004, r)
        h1.append((name, hap1)); h2.append((name, hap2)); c2.append((name, cul))
    wfa(os.path.join(a.outdir, "ref.fa"), ref)
    wfa(os.path.join(a.outdir, "sample.hap1.fa"), h1)
    wfa(os.path.join(a.outdir, "cultivar2.fa"), c2)
    with open(os.path.join(a.outdir, "truth.tsv"), "w") as f:
        f.write("chrom\tpos0\ttype_in_sample\tlength\tzygosity\n")
        for t in truth: f.write("\t".join(map(str, t)) + "\n")
    # HiFi-like reads
    n = 0
    with gzip.open(os.path.join(a.outdir, "reads.fq.gz"), "wt") as f:
        for hap in (h1, h2):
            for name, s in hap:
                total = 0
                while total < a.depth * len(s):
                    L = r.randrange(10000, 20001); st = r.randrange(0, max(1, len(s) - L))
                    read = s[st:st + L]
                    read = "".join(b if r.random() > 0.001 else r.choice("ACGT") for b in read)
                    if r.random() < 0.5:
                        read = read.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                    n += 1; total += len(read)
                    f.write(f"@read{n}\n{read}\n+\n{'~' * len(read)}\n")
    print(f"wrote {a.outdir}: {len(truth)} indels, {n} reads")

if __name__ == "__main__":
    main()
