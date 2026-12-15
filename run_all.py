#!/usr/bin/env python3
"""
Run the checks of every page natively and print a report.

    python run_all.py                          # every check except the 928-dimensional E8 node-4 fusion
    python run_all.py --model e7               # one page: e8 (Ising, E8), e7 (tricritical Ising, E7) or outlook (§8)
    python run_all.py --node4                  # including E8 node 4 (about 8 minutes)
    python run_all.py --model e8 --only c7,t5  # selected checks
    python run_all.py --record [--node4]       # also store the outputs in recorded/<model>/results.json for the pages
"""
import argparse, datetime, importlib, json, os, subprocess, sys, time
from pathlib import Path
from hashlib import sha256

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
PACKAGES = {"e8": "e8defects", "e7": "e7defects", "outlook": "outlook"}

def source_sha256(model):
    """Fingerprint the Python sources executed by one model, including nested packages."""
    base = Path(ROOT)
    files = [base / "run_all.py", *sorted((base / PACKAGES[model]).rglob("*.py"))]
    digest = sha256()
    for path in files:
        digest.update(path.relative_to(base).as_posix().encode() + b"\0")
        digest.update(sha256(path.read_bytes()).digest())
    return digest.hexdigest()


def merge_records(old, results, claims, stamp):
    """Preserve each retained result's own metadata, including legacy recordings."""
    legacy = {k: old.get(k) for k in ("date", "environment", "commit", "source_sha256")}
    prior = old.get("results", {})
    merged = {}
    for cid in claims:
        if cid in results:
            merged[cid] = dict(results[cid], provenance=dict(stamp, parameters=claims[cid].params))
        elif cid in prior:
            merged[cid] = dict(prior[cid], provenance=prior[cid].get("provenance", legacy))
    return {"results": merged, "partial": len(results) != len(claims),
            **{key: value for key, value in stamp.items()
               if all(item["provenance"].get(key) == value for item in merged.values())}}


def main():
    if not __debug__:
        raise RuntimeError("Certificates require assertions. Run without -O or -OO.")
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=list(PACKAGES) + ["all"], default="all")
    ap.add_argument("--node4", action="store_true", help="include the heavy E8 node-4 check")
    ap.add_argument("--only", default=None, help="comma-separated claim ids (with a single --model)")
    ap.add_argument("--record", action="store_true", help="store the results in recorded/<model>/results.json")
    args = ap.parse_args()
    models = list(PACKAGES) if args.model == "all" else [args.model]
    if args.only and len(models) > 1: ap.error("--only needs a single --model")
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip() or None
        dirty = bool(subprocess.run(["git", "status", "--porcelain"], capture_output=True,
                                    text=True, cwd=ROOT, check=True).stdout) if commit else None
    except Exception:
        commit = dirty = None
    failed = []
    t0 = time.time()
    for m in models:
        digest = source_sha256(m)
        claims = importlib.import_module(PACKAGES[m] + ".claims").CLAIMS
        runner = importlib.import_module(PACKAGES[m] + ".runner")
        ids = args.only.split(",") if args.only else [cid for cid, c in claims.items()
                                                      if c.live or c.cost != "heavy" or args.node4]
        env = runner.environment()
        print("=" * 78)
        bits = env["modulus_bits"]
        print("%s checks  (python %s, numpy %s, python-flint %s, %s)" %
              (PACKAGES[m], env["python"], env["numpy"], env["python_flint"],
               f"{bits}-bit primes" if isinstance(bits, int) else "exact arithmetic"))
        t1 = time.time()
        results = {cid: runner.run_claim(cid, echo=True, ctx=runner.context()) for cid in ids}
        bad = [cid for cid, r in results.items() if not r["ok"]]
        failed += [f"{m}:{cid}" for cid in bad]
        print(f"-- {m}: {len(results)} claims, "
              f"{sum(len([i for i in r['items'] if i['kind'] == 'check']) for r in results.values())} checks, "
              f"{len(bad)} failed {bad if bad else ''}, {time.time() - t1:.1f}s")
        if args.record:
            path = os.path.join(ROOT, "recorded", m, "results.json")
            old = {}
            if os.path.exists(path):
                with open(path) as f:
                    old = json.load(f)
            if digest != source_sha256(m):
                raise RuntimeError("Sources changed during the run. Repeat before recording.")
            stamp = {"date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                     "environment": env, "commit": commit, "dirty": dirty, "source_sha256": digest,
                     "node4": args.node4, "selected": args.only}
            rec = merge_records(old, results, claims, stamp)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "w") as f: json.dump(rec, f)
            print(f"   recorded in {os.path.relpath(path, ROOT)}")
    print("=" * 78)
    print(f"total {time.time() - t0:.1f}s; " + (f"FAILED: {failed}" if failed else "all pass"))
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
