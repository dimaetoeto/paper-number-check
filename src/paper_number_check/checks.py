"""Consistency checks for numbers printed in a paper. No language models, no network.

Each check is a generator over a parsed paper: {"paras": [str], "tables": [[[str]]], "caps": [str]}.
It yields (check name, is_major, quoted text, what the numbers imply, context).
"""
import math
import re

from scipy import stats

NUM, P = r"(-?\d*\.?\d+)", r"\s*[,;]\s*p\s*([=<>])\s*(0?\.\d+)"
RX = {"t": re.compile(r"\bt\s*\(\s*(\d+\.?\d*)\s*\)\s*=\s*" + NUM + P, re.I),
      "F": re.compile(r"\bF\s*\(\s*(\d+\.?\d*)\s*,\s*(\d+\.?\d*)\s*\)\s*=\s*" + NUM + P, re.I),
      "chi2": re.compile(r"(?:χ|Χ|chi)\s*-?\s*2?\s*\(\s*(\d+)\s*(?:,\s*N\s*=\s*\d+\s*)?\)\s*=\s*" + NUM + P, re.I)}
def pval(k, df, x): return float(2 * stats.t.sf(x, df[0]) if k == "t" else stats.f.sf(x, *df) if k == "F" else stats.chi2.sf(x, df[0]))

def d_pvalue(t):
    hint = [s for p in t["paras"] for s in re.split(r"(?<=\.)\s", p) if re.search(r"bonferroni|one-tailed|one-sided|greenhouse|corrected p|adjusted p|welch", s, re.I)]
    for para in t["paras"]:
        for k, rx in RX.items():
            for m in rx.finditer(para):
                n = 2 if k == "F" else 1; df = [float(v) for v in m.groups()[:n]]; xs, op, ps = m.groups()[n:]
                if min(df) <= 0: continue
                h = .5 * 10 ** -(len(xs.split(".")[1]) if "." in xs else 0); x = abs(float(xs)); p = float(ps); e = .5 * 10 ** -len(ps.split(".")[1])
                hi, lo = pval(k, df, max(x - h, 0)), pval(k, df, x + h)
                ok = lambda f: (lo*f <= p+e and hi*f >= p-e) if op == "=" else lo*f < p+e if op == "<" else hi*f > p-e
                if ok(1) or (k == "t" and ok(.5)): continue
                major = (hi < .05 and op != "<" and p >= .05) or (lo > .05 and op != ">" and p <= .05)
                yield "p-value", major, m.group(0), f"recomputed p = {lo:.3g}..{hi:.3g}", para[max(0, m.start()-500):m.end()+300] + "\n---\n" + "\n".join(hint[:4])

def feed_lines(t):
    """Sentences on drug:carrier feed; computed only once something is flagged."""
    ss = (x for p in t["paras"] for x in re.split(r"(?<=\.)\s", p))
    return "\n".join([x for x in ss if re.search(r"\b(?:ratio|feed|w/w|mg)\b", x, re.I) and re.search(r"\b(?:drug|loaded|polymer|carrier|lipid)", x, re.I)][:6])[:1800]

def mass(E, L):
    """Implied feed drug:carrier for DL=drug/total and DL=drug/carrier; None when plausible."""
    if not (0 < E <= 100 and 0 < L < 100): return None
    a, b = (L/100) / ((E/100) * (1 - L/100)), L / E
    return (a, b) if b > .8 else None

def d_loading(t):
    msg = lambda E, L, r: f"EE={E}% and loading={L}% together require feeding {r[0]:.1f} g drug per g carrier (if loading=drug/total) or {r[1]:.1f} g/g (if drug/carrier), assuming the carrier is fully recovered"
    for para in t["paras"]:
        for s in re.split(r"(?<=[.;])\s+(?=[A-Z(])", para):
            e = re.search(r"(?:[Ee]ncapsulation|[Ee]ntrapment) efficienc\w*|\bEE\b", s); l = re.search(r"drug[- ]loading|loading (?:content|capacity)|\b(?:DL|LC|DLC)\b", s)
            v = re.findall(r"(\d+(?:\.\d+)?)\s*(?:±\s*\d+(?:\.\d+)?)?\s*(?:\(?w/w\)?)?\s*%(?!\s*(?:RH|relative))", s)
            if e and l and len(v) == 2:
                pre = s[:re.search(r"\d+(?:\.\d+)?\s*(?:±[^%]*)?%", s).start()]
                if re.search(r"\d\s*(?:and|or|,|/)\s*\d+(?:\.\d+)?\s*%", s): continue  # "8.7 and 95%": more numbers than percent signs
                gap = re.search(r"%(.*?)\d+(?:\.\d+)?\s*(?:±[^%]*)?%", s[len(pre):]); gap = gap[1] if gap else ""
                ee, dl = r"(?:(?:[Ee]ncapsulation|[Ee]ntrapment) efficienc\w*|\bEE\b)", r"(?:loading|\b(?:DL|LC|LE|DLC)\b)"
                has = lambda rx, x: bool(re.search(rx, x))
                link = r"(?: (?:content|capacity|efficiency|rate|values?))?\s*(?:\([^)]*\))?\s*(?:,|and|&|/|as well as)+\s*(?:the )?(?:drug[- ])?"
                if has(ee, pre) and has(dl, gap) and not has(ee, gap): e_first = True  # "EE reached 84% at a loading of 6%"
                elif has(dl, pre) and has(ee, gap) and not has(dl, gap): e_first = False
                elif has(ee, gap) or has(dl, gap): continue
                elif has(ee + link + dl, pre): e_first = True  # "EE and loading were 84% and 6%"
                elif has(dl + link + ee, pre): e_first = False
                else: continue  # both numbers may belong to one label
                E, L = map(float, v if e_first else v[::-1])
                if r := mass(E, L): yield "drug-loading", True, s[:600], msg(E, L, r), para[:1500] + "\n---\n" + feed_lines(t)
    for tb in t["tables"]:
        head = next((r for r in tb if any(re.search(r"\bEE\b|encapsulation|entrapment", c, re.I) for c in r)), None)
        if not head: continue
        ei = [i for i, c in enumerate(head) if re.search(r"\bEE\b|encapsulation|entrapment", c, re.I) and "%" in c]
        li = [i for i, c in enumerate(head) if re.search(r"\b(?:DL|LC|DLC)\b|loading", c, re.I) and "%" in c]
        if len(ei) != 1 or len(li) != 1 or ei == li: continue
        for r in tb:
            if len(r) != len(head) or r is head or re.search(r"\b(?:RSD|CV|SD|p[- ]?value)\b", r[0], re.I): continue
            g = [re.match(r"\s*(\d+(?:\.\d+)?)", r[i]) for i in (ei[0], li[0])]
            yi = [i for i, c in enumerate(head) if re.search(r"yield|recovery", c, re.I) and "%" in c]
            y = re.match(r"\s*(\d+(?:\.\d+)?)", r[yi[0]]) if len(yi) == 1 else None
            if all(g) and y:  # loading = EE * drug_fraction_in_feed / yield, so the fraction is known and must stay below 1
                E, L, Y = float(g[0][1]), float(g[1][1]), float(y[1])
                if E and L * Y / E > 105: yield "drug-loading", True, " | ".join(head) + "\n" + " | ".join(r), f"loading x yield / EE = {L*Y/E:.0f}% of the feed would have to be drug, which exceeds 100%", feed_lines(t)
                continue
            if all(g) and (x := mass(*(float(y[1]) for y in g))):
                yield "drug-loading", True, " | ".join(head) + "\n" + " | ".join(r), msg(float(g[0][1]), float(g[1][1]), x), "TABLE:\n" + "\n".join(" | ".join(q) for q in tb)[:1500] + "\n---\n" + feed_lines(t)

def first(c):
    m = re.match(r"\s*[~≈]?\s*(-?\d+(?:\.\d+)?)(?!\s*[-/]\s*\d)", c)
    return float(m[1]) if m else None

def columns(t, pats):
    """Tables whose header names every pattern exactly once: yields (table index, column map, header, rows)."""
    for k, tb in enumerate(t["tables"]):
        for h, head in enumerate(tb[:3]):
            idx = [[i for i, c in enumerate(head) if re.search(p, c, re.I)] for p in pats]
            if all(len(i) == 1 for i in idx) and len({i[0] for i in idx}) == len(pats):
                yield k, [i[0] for i in idx], head, [x for x in tb[h+1:] if len(x) == len(head)]
                break

def table_ctx(t, k): return (t.get("caps") or [""] * 99)[k] + "\nTABLE:\n" + "\n".join(" | ".join(q) for q in t["tables"][k])[:2200]

def ulp(c):
    """One unit of the last printed digit of the first number in a cell."""
    m = re.match(r"\s*[~≈]?\s*-?\d+(?:\.(\d+))?", c)
    return 10.0 ** -len(m[1] or "")

def spread(c):
    """Relative device-to-device scatter printed in a cell: "mean ± sd", or the gap in "mean (best)" / "best/mean". None if absent."""
    m = re.match(r"\s*[~≈]?\s*(\d+(?:\.\d+)?)\s*(±|\+/-|[/(])\s*(\d+(?:\.\d+)?)", c)
    if not m or not float(m[1]): return None
    return float(m[3]) / float(m[1]) if m[2] in ("±", "+/-") else abs(float(m[3]) / float(m[1]) - 1)

def solar_slack(cells):
    """Largest innocent relative gap between Voc*Jsc*FF and the efficiency, for cells ordered V, J, F, E.
    Rounding: half a digit on each factor, a whole digit on the efficiency (it may be truncated).
    Scatter: the mean of a product differs from the product of means by at most the sum of pairwise sd products."""
    v, j, f, e = (ulp(c) / first(c) for c in cells)
    sv, sj, sf = (spread(c) or 0 for c in cells[:3])
    return (v + j + f) / 2 + e, sv * sj + sv * sf + sj * sf

def d_solar(t):
    """PCE = Voc * Jsc * FF at one sun (100 mW/cm2): all four values sit in one row. A drift in 3+ rows is one major finding."""
    off, seen = [], set()
    for k, (v, j, f, p), head, rows in columns(t, [r"V\s*_?\s*oc", r"J\s*_?\s*sc", r"\bFF\b|fill factor", r"\bPCE\b|efficiency|\bη\b"]):
        ctx = table_ctx(t, k)
        if re.search(r"\blux\b|indoor|\bLED\b|concentrat|\bsuns\b|low.?light", ctx, re.I): continue
        for r in rows:
            cells = [re.sub(r"(?<![\d.])([1-9]\d{0,2}),(\d{3})(?!\d)", r"\1\2", r[i]) for i in (v, j, f, p)]  # "1,109" mV is 1109
            V, J, F, E = map(first, cells)
            if None in (V, J, F, E) or min(V, J, F, E) <= 0: continue
            if V > 20 or "mV" in head[v] and V > 3: V /= 1000  # "1.05" under an mV header is volts with a wrong label
            if F > 1.2: F /= 100
            if re.search(r"(?<![mµμ])A\s*[./·⋅∙*]?\s*m", head[j]): J /= 10  # A/m2, A m-2, A.m-2; not mA/cm2
            calc = V * J * F
            # "max/avg" cells hold two efficiencies: compare with the one that fits the row, not blindly with the first
            pair = re.match(r"\s*(\d+(?:\.\d+)?)\s*(?:±\s*[\d.]+\s*)?[/(]\s*(\d+(?:\.\d+)?)", cells[3])
            if pair: E = min((float(x) for x in pair.groups() if float(x) > 0), key=lambda x: abs(calc / x - 1))
            key = (V, J, F, E)
            rounding, scatter = solar_slack(cells)
            slack = max(.05, rounding + scatter)
            if any(abs(calc / E / 10.0 ** n - 1) <= slack for n in (-3, -2, -1, 1, 2, 3)): continue  # a clean power of ten is a unit label, not physics
            if abs(calc / E - 1) > slack and key not in seen:
                seen.add(key); off.append((calc / E - 1, " | ".join(head), " | ".join(r), f"{calc:.3g}% vs {E}%", ctx, scatter if any(spread(r[i]) is not None for i in (v, j, f)) else None))
    same = max((g := [o for o in off if o[0] > 0]), [o for o in off if o[0] < 0], key=len)
    if len(same) >= 3:
        yield "solar-cell", True, same[0][1] + "\n" + "\n".join(o[2] for o in same[:12]), "Voc x Jsc x FF vs reported efficiency, row by row: " + "; ".join(o[3] for o in same[:12]) + (f". The printed scatter between devices can explain at most {100 * max(o[5] for o in same):.1f}%" if all(o[5] is not None for o in same) else ""), "\n".join(dict.fromkeys(o[4] for o in same))
        off = [o for o in off if o not in same]
    for d, head, row, c, ctx, _ in off: yield "solar-cell", abs(d) > .1, head + "\n" + row, f"Voc x Jsc x FF vs reported efficiency: {c}", ctx

def d_coulombic(t):
    """Coulombic efficiency is the ratio of charge and discharge capacity, in either order."""
    for k, (c, d, e), head, rows in columns(t, [r"(?<!dis)charge.*(?:capacity|mAh)", r"discharge.*(?:capacity|mAh)", r"coulombic|\bI?CE\b"]):
        for r in rows:
            C, D, E = (first(r[i]) for i in (c, d, e))
            if C and D and E and 1.2 < E <= 105 and min(C, D) > 0:
                q = min(C / D, D / C) * 100
                if abs(q - E) > 3: yield "coulombic", abs(q - E) > 5, " | ".join(head) + "\n" + " | ".join(r), f"ratio of the two capacities is {q:.1f}%, reported coulombic efficiency {E}%", table_ctx(t, k)

def d_bragg(t):
    """2 d sin(theta) is the wavelength, so it must be the same in every row of a table."""
    for k, (a, d), head, rows in columns(t, [r"2\s*[θϴΘ]|2\s*theta", r"^\s*d\b(?!.*(?:size|diam))|d-?\s?spacing|interplanar"]):
        L = []
        for r in rows:
            x, y = first(r[a]), first(r[d])
            if x and y and 5 < x < 150 and y > 0: L.append((2 * y * math.sin(math.radians(x / 2)), r))
        if len(L) < 3: continue
        mid = sorted(l for l, _ in L)[len(L) // 2]; bad = [(l, r) for l, r in L if abs(l / mid - 1) > .03]
        if bad and len(bad) <= len(L) // 3:
            for l, r in bad: yield "bragg", abs(l / mid - 1) > .05, " | ".join(head) + "\n" + " | ".join(r), f"2d*sin(theta) = {l:.4f} here but {mid:.4f} in the other rows (Bragg's law needs one wavelength)", table_ctx(t, k)

def d_scherrer(t):
    """D = K*lambda/(beta*cos(theta)); with Cu K-alpha K*lambda is 0.137-0.154 nm."""
    for k, (a, b, s), head, rows in columns(t, [r"2\s*[θϴΘ]|2\s*theta", r"FWHM|\bβ\b", r"crystallite|grain size|particle size|\bD\b.*nm"]):
        ctx = table_ctx(t, k)
        if re.search(r"\bμm|µm|Å", head[s]) or re.search(r"rad", head[b], re.I): continue
        for r in rows:
            x, w, D = (first(r[i]) for i in (a, b, s))
            if not (x and w and D and 5 < x < 150 and 0 < w < 10): continue
            K = D * math.radians(w) * math.cos(math.radians(x / 2))
            if not .1 < K < .21: yield "scherrer", not .07 < K < .3, " | ".join(head) + "\n" + " | ".join(r), f"Scherrer gives {.9*.15406/(math.radians(w)*math.cos(math.radians(x/2))):.1f} nm for Cu K-alpha, table says {D}", ctx


CHECKS = (d_pvalue, d_loading, d_solar, d_coulombic, d_bragg, d_scherrer)


def run_checks(paper):
    """All findings of all checks for one parsed paper, without repeats."""
    seen = set()
    for check in CHECKS:
        for name, major, quote, implied, context in check(paper):
            if (name, quote) not in seen:
                seen.add((name, quote))
                yield {"check": name, "major": bool(major), "quote": quote, "implied": implied, "context": context}
