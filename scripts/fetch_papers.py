#!/usr/bin/env python3
"""Download the official STEP question papers (PDF and LaTeX source) from the
STEP Support Programme question database into papers/<year>/.

The papers are not stored in this repository (they are Cambridge Assessment's
copyright); run this script on your own machine to get local copies.

Usage:
    python3 scripts/fetch_papers.py 1987            # STEP II and III for 1987
    python3 scripts/fetch_papers.py 1987 1988 1989
    python3 scripts/fetch_papers.py 1987-1995 --papers S2 S3
    python3 scripts/fetch_papers.py 1987 --dry-run  # just print the URLs

Database naming: https://step.maths.org/sites/default/files/stepdbquestions/YY/YY-S2.pdf
(YY = last two digits of the year). Check a later year's naming on
https://step.maths.org/questions if a download returns 404.
"""
import argparse
import pathlib
import sys
import urllib.error
import urllib.request

BASE = "https://step.maths.org/sites/default/files/stepdbquestions"
ROOT = pathlib.Path(__file__).resolve().parent.parent / "papers"


def years(spec):
    out = []
    for item in spec:
        if "-" in item:
            lo, hi = (int(x) for x in item.split("-"))
            out.extend(range(lo, hi + 1))
        else:
            out.append(int(item))
    return out


def urls(year, paper):
    yy = f"{year % 100:02d}"
    for ext in ("pdf", "tex"):
        yield f"{BASE}/{yy}/{yy}-{paper}.{ext}", f"{year}-{paper}.{ext}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("years", nargs="+", help="years or ranges, e.g. 1987 or 1987-1990")
    ap.add_argument("--papers", nargs="+", default=["S2", "S3"], help="paper codes (default: S2 S3)")
    ap.add_argument("--dry-run", action="store_true", help="print URLs without downloading")
    args = ap.parse_args()

    failures = 0
    for year in years(args.years):
        for paper in args.papers:
            for url, name in urls(year, paper):
                dest = ROOT / str(year) / name
                if args.dry_run:
                    print(url, "->", dest)
                    continue
                dest.parent.mkdir(parents=True, exist_ok=True)
                try:
                    req = urllib.request.Request(url, headers={"User-Agent": "step-ms-fetch/1.0"})
                    with urllib.request.urlopen(req, timeout=60) as r:
                        dest.write_bytes(r.read())
                    print("saved", dest)
                except urllib.error.URLError as e:
                    failures += 1
                    print("FAILED", url, e, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
