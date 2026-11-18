"""Step 4: evaluate primer pairs with MFEprimer against the evaluation genomes.

Primer pairs are checked in batches (one MFEprimer run per batch, all genomes
at once) because MFEprimer loads the genome indexes at every run. Within a
batch each primer is named <n>_F / <n>_R, and only amplicons, dimers and
hairpins formed by the primers of the same pair are attributed to that pair.

段階4：MFEprimer で、プライマー対をリファレンスと評価ゲノムに対して評価する。

MFEprimer は実行のたびにゲノムの索引を読み込むので、プライマー対を -mfe-batch 対（既定 50）
ずつまとめ、全ゲノムを1回の実行で調べる。まとめた中では各プライマーを <番号>_F / <番号>_R と
名付け、同じ対のプライマーどうしでできた増幅産物・ダイマー・ヘアピンだけをその対に数える
（別の対のプライマーどうしの産物は、実際の PCR では一緒に使わないので無視する）。

For each pair the result is (hairpins, dimers, {genome: [(chrom, size, primers), ...]}).
各対の結果は（ヘアピン数, ダイマー数, {ゲノム: [(配列名, 増幅長, プライマー), ...]}）。
The criteria are applied in Step 5 (report.py). / 判定は段階5（report.py）で行う。
"""
import hashlib, json, os
from concurrent.futures import ThreadPoolExecutor
from .util import log, run, done


def index_genomes(a, genomes):
    """Build MFEprimer indexes of all genomes (MFEprimer skips genomes already indexed).

    全ゲノムの MFEprimer 索引を作る（作成済みなら MFEprimer が省略する）。索引は FASTA と同じ場所に置かれる。
    """
    for g in genomes:
        log.info("evaluate: indexing %s for MFEprimer (skipped if already indexed)", os.path.basename(g))
        run(f"mfeprimer index -i '{g}' -c {a.threads} > /dev/null 2>&1")


def _ids(obj):
    """Collect primer IDs ('<n>_F' / '<n>_R') found anywhere in a JSON object.

    MFEprimer の JSON 出力の中から、プライマー名（'<番号>_F' / '<番号>_R'）を集める。
    """
    out = []
    if isinstance(obj, dict):
        if "ID" in obj and isinstance(obj["ID"], str) and obj["ID"][-2:] in ("_F", "_R"):
            out.append(obj["ID"])
        for v in obj.values():
            out += _ids(v)
    elif isinstance(obj, list):
        for v in obj:
            out += _ids(v)
    return out


def _pair_of(pid):
    """Pair number of a primer ID ('12_F' -> '12'). / プライマー名から対の番号を得る。"""
    return pid.rsplit("_", 1)[0]


def _batch(job):
    """Run MFEprimer on one batch of primer pairs and summarize the result per pair.

    1つのまとまりのプライマー対に MFEprimer をかけ、対ごとに結果をまとめる。

    job = (bid, pairs, genomes, odir, a)
      bid     : batch name (number + hash of its content) / まとまりの名前（番号＋内容のハッシュ）
      pairs   : [(SV_ID, F primer, R primer), ...] / プライマー対
      genomes : FASTA paths; the reference first / ゲノム（先頭がリファレンス）
      odir    : <outdir>/mfeprimer
    Returns {SV_ID: (hairpins, dimers, {genome file name: [(chrom, size, primers), ...]})}.
    The batch is skipped if its JSON already exists (resumable). / JSON が既にあれば実行を省略する。
    """
    bid, pairs, genomes, odir, a = job
    base = os.path.join(odir, bid)
    jf = base + ".mfe.json"
    if not done(jf, a.force):
        with open(base + ".fa", "w") as f:                    # primers of the batch / まとまりのプライマー
            for i, (sid, fp, rp) in enumerate(pairs):
                f.write(f">{i}_F\n{fp}\n>{i}_R\n{rp}\n")
        dbs = " ".join(f"-d '{g}'" for g in genomes)
        # -k k-mer size, --misMatch allowed mismatches, -S maximum amplicon size, -t Tm cut-off, -j JSON output
        # -k：k-mer の長さ、--misMatch：許すミスマッチ数、-S：最大増幅長、-t：Tm の下限、-j：JSON 出力
        run(f"mfeprimer -i '{base}.fa' {dbs} -c 1 -k {a.mfe_kvalue} --misMatch {a.mfe_mismatch} "
            f"-S {a.mfe_max_size} -t {a.mfe_tm} -j -o '{base}.mfe' > /dev/null 2>&1")
    with open(jf) as f:
        d = json.load(f)
    # res: {pair number: [hairpins, dimers, {genome: [amplicons]}]} / 対ごとの集計
    res = {str(i): [0, 0, {}] for i in range(len(pairs))}
    for h in d.get("HairpinList") or []:
        ids = _ids(h)
        if ids:
            res[_pair_of(ids[0])][0] += 1
    for dm in d.get("DimerList") or []:
        ids = {_pair_of(x) for x in _ids(dm)}
        if len(ids) == 1:                       # dimer between primers of the same pair (or self-dimer)
                                                # 同じ対のプライマー間（または同じプライマーどうし）のダイマー
            res[ids.pop()][1] += 1
    for amp in d.get("AmpList") or []:
        f_id, r_id = amp["F"]["Seq"]["ID"], amp["R"]["Seq"]["ID"]
        if _pair_of(f_id) != _pair_of(r_id):
            continue                            # product of primers from different pairs: ignored
                                                # 別の対のプライマーどうしの産物は無視する
        db = os.path.basename(amp.get("DB", ""))     # genome file name / ゲノムのファイル名
        res[_pair_of(f_id)][2].setdefault(db, []).append((amp.get("Chr", ""), int(amp.get("Size", 0)), f_id + "+" + r_id))
    return {pairs[int(k)][0]: tuple(v) for k, v in res.items()}


def evaluate(a, out, designed, genomes):
    """Evaluate all primer pairs with DESIGN_STATUS 'ok' and return {SV_ID: result of _batch}.

    設計に成功した全プライマー対を評価し、{SV_ID: 結果} を返す。

    a        : options; uses a.mfe_* , a.threads, a.force / 使うオプション
    out      : output directory; MFEprimer files go to <out>/mfeprimer / 出力先
    designed : rows from design_primers() / 段階3の結果
    genomes  : FASTA paths, the reference first / ゲノム（先頭がリファレンス）
    """
    odir = os.path.join(out, "mfeprimer")
    os.makedirs(odir, exist_ok=True)
    index_genomes(a, genomes)
    pairs = [(r["SV_ID"], r["F_PRIMER"], r["R_PRIMER"]) for r in designed if r["DESIGN_STATUS"] == "ok"]
    # The batch name includes a hash of the settings, genomes and primers, so a batch is
    # reused only when all of them are unchanged.
    # まとまりの名前に設定・ゲノム・プライマーのハッシュを含め、すべて同じときだけ前の結果を再利用する。
    key = f"{a.mfe_kvalue}|{a.mfe_mismatch}|{a.mfe_max_size}|{a.mfe_tm}|" + "|".join(genomes)
    jobs = []
    for i in range(0, len(pairs), a.mfe_batch):
        chunk = pairs[i:i + a.mfe_batch]
        h = hashlib.md5((key + repr(chunk)).encode()).hexdigest()[:12]
        jobs.append((f"batch{i // a.mfe_batch:05d}_{h}", chunk, genomes, odir, a))
    log.info("evaluate: MFEprimer on %d primer pairs x %d genomes (%d batches, %d threads)",
             len(pairs), len(genomes), len(jobs), a.threads)
    res = {}
    with ThreadPoolExecutor(max_workers=a.threads) as ex:     # batches in parallel / まとまりを並列に実行
        for i, r in enumerate(ex.map(_batch, jobs), 1):
            res.update(r)
            if i % 10 == 0:
                log.info("evaluate: %d / %d batches", i, len(jobs))
    return res
