"""paper-number-check FILE.xml | PMC1234567 ... [--all] [--json]"""
import argparse
import json
import pathlib
import sys
import urllib.error
import xml.etree.ElementTree as ET

from .checks import run_checks
from .jats import fetch_pmc, read_file


def main(argv=None):
    parser = argparse.ArgumentParser(prog="paper-number-check", description="Finds numbers in a paper that contradict each other.")
    parser.add_argument("papers", nargs="+", metavar="PAPER", help="a JATS XML file or a PMC number of an open-access article")
    parser.add_argument("--all", action="store_true", help="also show small deviations")
    parser.add_argument("--json", action="store_true", help="machine-readable output")
    args = parser.parse_args(argv)
    report, failed = [], False
    for name in args.papers:
        try:
            paper = read_file(name) if pathlib.Path(name).exists() else fetch_pmc(name)
        except (ValueError, OSError, ET.ParseError, urllib.error.URLError) as error:
            print(f"{name}: {error}", file=sys.stderr)
            failed = True
            continue
        found = [f for f in run_checks(paper) if args.all or f["major"]]
        report.append({"paper": name, "title": paper["title"], "findings": found})
        if args.json:
            continue
        print(f"{name}  {paper['title']}")
        print(f"  {len(paper['paras'])} paragraphs, {len(paper['tables'])} tables, to look at: {len(found)}")
        for f in found:
            print(f"\n  [{f['check']}{'' if f['major'] else ', small'}]")
            for line in f["quote"].splitlines():
                print("    " + line)
            print("    -> " + f["implied"])
        print()
    if args.json:
        json.dump(report, sys.stdout, ensure_ascii=False, indent=2)
        print()
    return 2 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
