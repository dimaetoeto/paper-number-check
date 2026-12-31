# paper-number-check

Finds numbers in a scientific paper that contradict each other.

A paper often gives the same fact twice: a test statistic and its p-value, or three solar cell parameters and the efficiency they multiply to. This tool recomputes one from the other and shows the places where they do not agree.

```text
$ paper-number-check examples/invented_paper.xml
examples/invented_paper.xml  Invented paper with planted contradictions
  4 paragraphs, 2 tables, to look at: 4

  [p-value]
    t(28) = 1.20, p = 0.03
    -> recomputed p = 0.238..0.242

  [solar-cell]
    Cell | Voc (V) | Jsc (mA/cm2) | FF | PCE (%)
    B | 1.05 | 21.00 | 0.760 | 19.90
    -> Voc x Jsc x FF vs reported efficiency: 16.8% vs 19.9%
```

(two of the four findings are shown)

## Quick start

You need [uv](https://docs.astral.sh/uv/).

```bash
uv run paper-number-check examples/invented_paper.xml
uv run paper-number-check PMC3258128
```

The second command downloads an open-access article from PubMed Central by its number. `--all` also shows small deviations, `--json` gives machine-readable output.

## What it checks

| Check | Compared numbers |
|---|---|
| p-value | t, F or chi-square with degrees of freedom, and the reported p |
| drug loading | loading, encapsulation efficiency and the feeding ratio they imply |
| solar cell | Voc x Jsc x FF and the efficiency |
| coulombic efficiency | charge and discharge capacity |
| Bragg | angle and d-spacing across the rows of one table |
| Scherrer | peak width and crystallite size |

## How it works

The input is JATS XML, the format PubMed Central uses. The tool reads paragraphs and tables, recomputes one number from the others and reports only differences larger than rounding or a small tolerance can explain.

## Limits

- **A finding is a reason to look, not proof of an error.** One-sided tests, corrections, other definitions of loading and averaged devices give honest mismatches.
- No findings does not mean that a paper is correct.
- It does not read PDF files, pictures or supplementary files.

## Tests

`uv run pytest`. All examples in this repository are invented.

## Licence

[MIT](LICENSE). Much of the code was written by AI coding agents (Claude Code and Codex) under my direction.
