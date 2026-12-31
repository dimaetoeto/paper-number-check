"""Reads JATS XML, the format of open-access articles in PubMed Central."""
import pathlib
import re
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&rettype=xml&id="
PLAIN = {0x2212: "-", 0x2013: "-", 0x2009: " ", 0xA0: " "}  # minus, en dash, thin and no-break spaces


def flat(element, sep=""):
    """All text inside an element on one line, with typographic minus signs made plain."""
    return re.sub(r"\s+", " ", sep.join(element.itertext())).strip().translate(PLAIN)


def parse_article(article):
    """Turns one <article> element into plain paragraphs and tables."""
    body = article.find("body")
    if body is None:
        raise ValueError("the article has no full text (only an abstract, or the publisher does not allow XML)")
    wraps = list(article.iter("table-wrap"))
    title = article.find(".//article-title")
    return {
        "title": flat(title) if title is not None else "",
        "paras": [flat(p) for p in body.iter("p")],
        "tables": [[[flat(c) for c in row if c.tag in ("td", "th")] for row in w.iter("tr")] for w in wraps],
        "caps": [" ".join(flat(x) for x in w if x.tag in ("label", "caption", "table-wrap-foot"))[:900] for w in wraps],
    }


def _first_article(root):
    article = root if root.tag == "article" else next(root.iter("article"), None)
    if article is None:
        raise ValueError("no <article> element: this is not a JATS file")
    return article


def read_file(path):
    return parse_article(_first_article(ET.fromstring(pathlib.Path(path).read_bytes())))


def fetch_pmc(pmcid, timeout=40):
    """Downloads an open-access article by its PMC number."""
    number = re.fullmatch(r"(?:PMC)?(\d+)", pmcid.strip(), re.I)
    if not number:
        raise ValueError(f"not a PMC number: {pmcid}")
    request = urllib.request.Request(EFETCH + number[1], headers={"User-Agent": "paper-number-check/0.1"})
    for wait in (2, 6, None):
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return parse_article(_first_article(ET.fromstring(response.read())))
        except urllib.error.HTTPError as error:
            if error.code not in (429, 500, 502, 503) or wait is None:
                raise
        except (urllib.error.URLError, TimeoutError):
            if wait is None:
                raise
        time.sleep(wait)
