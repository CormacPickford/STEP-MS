#!/usr/bin/env python3
"""Download the official STEP question papers (PDF and LaTeX source) from the
STEP Support Programme question database into papers/<year>/, and optionally
join each paper to this repository's mark scheme as a single PDF.

The papers are not stored in this repository (they are Cambridge Assessment's
copyright); run this script on your own machine to get local copies. The
papers/ folder is git-ignored, so nothing it writes is committed.

Usage:
    python3 scripts/fetch_papers.py 1987              # STEP II and III for 1987
    python3 scripts/fetch_papers.py 1988                # 1988 (the database covers 1987-2018)
    python3 scripts/fetch_papers.py 1987 1988 1989
    python3 scripts/fetch_papers.py 1987-1995 --papers S2 S3
    python3 scripts/fetch_papers.py 1987 --combine    # also write paper + mark scheme PDFs
    python3 scripts/fetch_papers.py 1987 --dry-run    # just print the URLs

--combine writes papers/<year>/<year>-S2-paper-and-MS.pdf (questions first, then
the mark scheme from <year>/<year>-S2-MS.pdf). It needs the pypdf package:
    pip install pypdf

Database naming: https://step.maths.org/sites/default/files/stepdbquestions/YY/YY-S2.pdf
(YY = last two digits of the year). The database covers 1987 to 2018; 2019
onwards is not in it. If step.maths.org cannot be reached, each file is tried
again on the maths.org/step mirror of the same database
(https://maths.org/step/sites/maths.org.step/files/stepdbquestions/YY/YY-S2.pdf).
"""
import argparse
import pathlib
import sys
import urllib.error
import urllib.request

BASE = "https://step.maths.org/sites/default/files/stepdbquestions"
MIRROR = "https://maths.org/step/sites/maths.org.step/files/stepdbquestions"
FIRST_YEAR, LAST_YEAR = 1987, 2018      # years held in the question database
REPO = pathlib.Path(__file__).resolve().parent.parent
ROOT = REPO / "papers"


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
    """Yield (list of candidate URLs, local file name) for the paper's PDF and LaTeX source."""
    yy = f"{year % 100:02d}"
    for ext in ("pdf", "tex"):
        name = f"{yy}/{yy}-{paper}.{ext}"
        yield [f"{BASE}/{name}", f"{MIRROR}/{name}"], f"{year}-{paper}.{ext}"


def download(url, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "step-ms-fetch/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        dest.write_bytes(r.read())


def combine(paper_pdf, ms_pdf, out_pdf):
    """Write out_pdf = paper_pdf followed by ms_pdf, with bookmarks for each part."""
    from pypdf import PdfReader, PdfWriter

    writer = PdfWriter()
    start = 0
    for label, path in (("Question paper", paper_pdf), ("Mark scheme", ms_pdf)):
        reader = PdfReader(str(path))
        for page in reader.pages:
            writer.add_page(page)
        writer.add_outline_item(label, start)
        start += len(reader.pages)
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    with open(out_pdf, "wb") as f:
        writer.write(f)
    return start


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("years", nargs="+", help="years or ranges, e.g. 1987 or 1987-1990")
    ap.add_argument("--papers", nargs="+", default=["S2", "S3"], help="paper codes (default: S2 S3)")
    ap.add_argument("--combine", action="store_true",
                    help="also write <year>-<paper>-paper-and-MS.pdf (paper followed by mark scheme)")
    ap.add_argument("--dry-run", action="store_true", help="print URLs without downloading")
    args = ap.parse_args(argv)

    if args.combine and not args.dry_run:
        try:
            import pypdf  # noqa: F401
        except ImportError:
            print("--combine needs the pypdf package: pip install pypdf", file=sys.stderr)
            return 2

    failures = 0
    for year in years(args.years):
        if not FIRST_YEAR <= year <= LAST_YEAR:
            print(f"SKIPPED {year}: the question database covers {FIRST_YEAR}-{LAST_YEAR} only; "
                  "get later papers from the OCR / Cambridge STEP pages", file=sys.stderr)
            failures += 1
            continue
        for paper in args.papers:
            for candidates, name in urls(year, paper):
                dest = ROOT / str(year) / name
                if args.dry_run:
                    print(" or ".join(candidates), "->", dest)
                    continue
                for url in candidates:
                    try:
                        download(url, dest)
                        print("saved", dest, "from", url)
                        break
                    except (urllib.error.URLError, OSError) as e:
                        print("failed", url, e, file=sys.stderr)
                else:
                    failures += 1
                    print("FAILED", name, "(no source reachable)", file=sys.stderr)

            if not args.combine:
                continue
            paper_pdf = ROOT / str(year) / f"{year}-{paper}.pdf"
            ms_pdf = REPO / str(year) / f"{year}-{paper}-MS.pdf"
            out_pdf = ROOT / str(year) / f"{year}-{paper}-paper-and-MS.pdf"
            if args.dry_run:
                print("combine", paper_pdf, "+", ms_pdf, "->", out_pdf)
                continue
            if not paper_pdf.exists():
                print("SKIPPED combine: no question paper", paper_pdf, file=sys.stderr)
                failures += 1
            elif not ms_pdf.exists():
                print("SKIPPED combine: no mark scheme yet", ms_pdf, file=sys.stderr)
            else:
                n = combine(paper_pdf, ms_pdf, out_pdf)
                print(f"combined {out_pdf} ({n} pages)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
