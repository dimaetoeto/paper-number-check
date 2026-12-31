"""Finds numbers in a paper that contradict each other."""
from .checks import run_checks
from .jats import parse_article, read_file, fetch_pmc

__all__ = ["run_checks", "parse_article", "read_file", "fetch_pmc"]
__version__ = "0.1.0"
