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
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
PACKAGES = {"e8": "e8defects", "e7": "e7defects", "outlook": "outlook"}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=list(PACKAGES) + ["all"], default="all")
    ap.add_argument("--node4", action="store_true", help="include the heavy E8 node-4 check")
    ap.add_argument("--only", default=None, help="comma-separated claim ids (with a single --model)")
    ap.add_argument("--record", action="store_true", help="store the results in recorded/<model>/results.json")
    args = ap.parse_args()
    models = list(PACKAGES) if args.model == "all" else [args.model]
    if args.only and len(models) > 1: ap.error("--only needs a single --model")
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip() or None
    except Exception:
        commit = None
    failed = []
    t0 = time.time()
    for m in models:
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
                with open(path) as f: old = json.load(f).get("results", {})
            old.update(results)
            old = {cid: old[cid] for cid in claims if cid in old}          # drop checks that no longer exist
            rec = {"date": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
                   "environment": env, "commit": commit, "results": old}
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "w") as f: json.dump(rec, f)
            print(f"   recorded in {os.path.relpath(path, ROOT)}")
    print("=" * 78)
    print(f"total {time.time() - t0:.1f}s; " + (f"FAILED: {failed}" if failed else "all pass"))
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
