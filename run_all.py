#!/usr/bin/env python3
"""
Run every check of e8defects and print a report.

    python run_all.py                       # all checks except the 928-dimensional node-4 fusion (about 2 min)
    python run_all.py --node4               # including node 4 (about 8 minutes)
    python run_all.py --only c7,t5          # selected checks
    python run_all.py --record recorded/results.json [--node4]
                                            # also store the structured results for the web page
"""
import argparse, json, sys, time, datetime, subprocess, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e8defects.claims import CLAIMS
from e8defects.runner import run_claim, context, environment

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--node4", action="store_true", help="include the heavy node-4 check")
    ap.add_argument("--only", default=None, help="comma-separated claim ids")
    ap.add_argument("--record", default=None, help="write structured results to this JSON file")
    args = ap.parse_args()
    ids = args.only.split(",") if args.only else [cid for cid, c in CLAIMS.items()
                                                  if c.live or c.cost != "heavy" or args.node4]
    t0 = time.time()
    env = environment()
    print("e8defects checks  (python %s, numpy %s, python-flint %s, %d-bit primes)" %
          (env["python"], env["numpy"], env["python_flint"], env["modulus_bits"]))
    results = {}
    for cid in ids:
        results[cid] = run_claim(cid)
    nfail = [cid for cid, r in results.items() if not r["ok"]]
    total = time.time() - t0
    print("\n" + "=" * 78)
    print(f"{len(results)} claims, {sum(len([i for i in r['items'] if i['kind'] == 'check']) for r in results.values())} checks, "
          f"{len(nfail)} failed {nfail if nfail else ''}, total time {total:.1f}s")
    if args.record:
        old = {}
        if os.path.exists(args.record):
            with open(args.record) as f:
                old = json.load(f).get("results", {})
        old.update(results)
        try:
            commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                                    cwd=os.path.dirname(os.path.abspath(__file__))).stdout.strip() or None
        except Exception:
            commit = None
        rec = {"date": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
               "environment": env, "commit": commit, "results": old}
        os.makedirs(os.path.dirname(os.path.abspath(args.record)), exist_ok=True)
        with open(args.record, "w") as f:
            json.dump(rec, f)
        print(f"results recorded in {args.record}")
    sys.exit(1 if nfail else 0)

if __name__ == "__main__":
    main()
