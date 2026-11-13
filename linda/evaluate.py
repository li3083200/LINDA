"""Step 4: evaluate primer pairs with MFEprimer against the evaluation genomes.

Primer pairs are checked in batches (one MFEprimer run per batch, all genomes
at once) because MFEprimer loads the genome indexes at every run. Within a
batch each primer is named <n>_F / <n>_R, and only amplicons, dimers and
hairpins formed by the primers of the same pair are attributed to that pair.
"""
import hashlib, json, os
from concurrent.futures import ThreadPoolExecutor
from .util import log, run, done


def index_genomes(a, genomes):
    for g in genomes:
        log.info("evaluate: indexing %s for MFEprimer (skipped if already indexed)", os.path.basename(g))
        run(f"mfeprimer index -i '{g}' -c {a.threads} > /dev/null 2>&1")


def _ids(obj):
    """Collect primer IDs ('<n>_F' / '<n>_R') found anywhere in a JSON object."""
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
    return pid.rsplit("_", 1)[0]


def _batch(job):
    bid, pairs, genomes, odir, a = job
    base = os.path.join(odir, bid)
    jf = base + ".mfe.json"
    if not done(jf, a.force):
        with open(base + ".fa", "w") as f:
            for i, (sid, fp, rp) in enumerate(pairs):
                f.write(f">{i}_F\n{fp}\n>{i}_R\n{rp}\n")
        dbs = " ".join(f"-d '{g}'" for g in genomes)
        run(f"mfeprimer -i '{base}.fa' {dbs} -c 1 -k {a.mfe_kvalue} --misMatch {a.mfe_mismatch} "
            f"-S {a.mfe_max_size} -t {a.mfe_tm} -j -o '{base}.mfe' > /dev/null 2>&1")
    with open(jf) as f:
        d = json.load(f)
    res = {str(i): [0, 0, {}] for i in range(len(pairs))}
    for h in d.get("HairpinList") or []:
        ids = _ids(h)
        if ids:
            res[_pair_of(ids[0])][0] += 1
    for dm in d.get("DimerList") or []:
        ids = {_pair_of(x) for x in _ids(dm)}
        if len(ids) == 1:                       # dimer between primers of the same pair (or self-dimer)
            res[ids.pop()][1] += 1
    for amp in d.get("AmpList") or []:
        f_id, r_id = amp["F"]["Seq"]["ID"], amp["R"]["Seq"]["ID"]
        if _pair_of(f_id) != _pair_of(r_id):
            continue                            # product of primers from different pairs: ignored
        db = os.path.basename(amp.get("DB", ""))
        res[_pair_of(f_id)][2].setdefault(db, []).append((amp.get("Chr", ""), int(amp.get("Size", 0)), f_id + "+" + r_id))
    return {pairs[int(k)][0]: tuple(v) for k, v in res.items()}


def evaluate(a, out, designed, genomes):
    odir = os.path.join(out, "mfeprimer")
    os.makedirs(odir, exist_ok=True)
    index_genomes(a, genomes)
    pairs = [(r["SV_ID"], r["F_PRIMER"], r["R_PRIMER"]) for r in designed if r["DESIGN_STATUS"] == "ok"]
    key = f"{a.mfe_kvalue}|{a.mfe_mismatch}|{a.mfe_max_size}|{a.mfe_tm}|" + "|".join(genomes)
    jobs = []
    for i in range(0, len(pairs), a.mfe_batch):
        chunk = pairs[i:i + a.mfe_batch]
        h = hashlib.md5((key + repr(chunk)).encode()).hexdigest()[:12]
        jobs.append((f"batch{i // a.mfe_batch:05d}_{h}", chunk, genomes, odir, a))
    log.info("evaluate: MFEprimer on %d primer pairs x %d genomes (%d batches, %d threads)",
             len(pairs), len(genomes), len(jobs), a.threads)
    res = {}
    with ThreadPoolExecutor(max_workers=a.threads) as ex:
        for i, r in enumerate(ex.map(_batch, jobs), 1):
            res.update(r)
            if i % 10 == 0:
                log.info("evaluate: %d / %d batches", i, len(jobs))
    return res
