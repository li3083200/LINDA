"""In silico co-dominant PCR by primer-site search (independent of MFEprimer).
プライマー結合部位の探索による in silico 共優性 PCR（MFEprimer とは独立）。

For each primer pair and each genome (e.g. the two Satsuma haplotypes):
  1. find every site where a primer matches with <= MAXMM mismatches (ungapped; 12-nt exact seeds)
     各プライマーが MAXMM 以下のミスマッチで一致する部位をすべて探す（ギャップなし、12 塩基の完全一致シード）
  2. take F/R sites on the same sequence, facing each other, product <= 3 kb
     同じ配列上で向かい合い、産物が 3 kb 以下になる F/R の組を作る
  3. keep the product with the fewest mismatches; allele = nearest expected size (A or B)
     ミスマッチの合計が最少の産物を採り、近い予想サイズで A/B を決める
Usage: primer_site_genotype.py <genome.fa> <pairs.tsv> [MAXMM=3] > out.tsv
"""
import sys, csv
def rc(s): return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
def load(fa):
    seqs, name, buf = {}, None, []
    for l in open(fa):
        if l.startswith(">"):
            if name: seqs[name] = "".join(buf).upper()
            name, buf = l[1:].split()[0], []
        else:
            buf.append(l.strip())
    seqs[name] = "".join(buf).upper()
    return seqs
G = load(sys.argv[1]); P = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
MAXMM = int(sys.argv[3]) if len(sys.argv) > 3 else 3
def sites(p):
    L, out = len(p), {}
    for strand, q in (("+", p), ("-", rc(p))):
        seeds = [(i, q[i:i + 12]) for i in range(0, L - 11, 6)] + [(L - 12, q[L - 12:])]
        for chrom, s in G.items():
            for off, sd in seeds:
                st = s.find(sd)
                while st != -1:
                    b = st - off
                    if 0 <= b and b + L <= len(s):
                        m = sum(1 for x, y in zip(q, s[b:b + L]) if x != y)
                        if m <= MAXMM: out[(chrom, b, strand)] = m
                    st = s.find(sd, st + 1)
    return out
print("marker\tcall\tsize\tchrom\tstart\tmm_F\tmm_R\tn_best")
for r in P:
    F, R = r["forward"].upper(), r["reverse"].upper()
    A, B = int(r["expected_A_bp"]), int(r["expected_B_bp"])
    hf, hr = sites(F), sites(R); prods = []
    for (c1, b1, s1), m1 in hf.items():
        for (c2, b2, s2), m2 in hr.items():
            if c1 != c2 or s1 == s2: continue
            if s1 == "+" and 0 < b2 - b1 <= 3000: prods.append((m1 + m2, b2 + len(R) - b1, c1, b1, m1, m2))
            if s1 == "-" and 0 < b1 - b2 <= 3000: prods.append((m1 + m2, b1 + len(F) - b2, c1, b2, m1, m2))
    if not prods:
        print(f"{r['marker']}\t-\t\t\t\t\t\t0"); continue
    prods.sort(); best = prods[0]; n = sum(1 for x in prods if x[0] == best[0])
    al = "A" if abs(best[1] - A) < abs(best[1] - B) else "B"
    print(f"{r['marker']}\t{al}\t{best[1]}\t{best[2]}\t{best[3]}\t{best[4]}\t{best[5]}\t{n}")
