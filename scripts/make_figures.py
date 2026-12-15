"""README figures as plain SVG, drawn from the result files so the numbers cannot drift from the analysis.

usage: make_figures.py LOW_STATE.json URCHINS.json YOUNG.json OUT_DIR
"""
import os, sys, json

BLUE, ORANGE, INK, SOFT, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e7e7e7"


def text(x, y, s, anchor="start", size=13, fill=INK, weight=400):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-size="{size}" fill="{fill}" font-weight="{weight}">{s}</text>'


def page(w, h, label, body):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" aria-label="{label}" font-family="system-ui, -apple-system, Segoe UI, sans-serif">'
            f'<rect width="{w}" height="{h}" fill="#ffffff"/>' + "".join(body) + "</svg>\n")


def recovery(low):
    """Share of low stretches that came back each year, with what the pre-2014 rule expects from 2014 on."""
    years, seen, rule = low["years"], low["rates"]["All regions"]["came_back"], low["back"]["expected_by_year"]["All regions"]
    w, h, l, r, t, b = 860, 400, 50, 24, 76, 36
    top = .1 * (int(max(v for v in seen + rule if v is not None) * 10) + 1)
    X = lambda y: l + (y - years[0]) / (years[-1] - years[0]) * (w - l - r)
    Y = lambda v: h - b - v / top * (h - t - b)
    out = [text(l, 26, "Low kelp stretches that came back each year", size=17, weight=650)]
    for x, col, name in ((l, BLUE, "What happened"), (l + 130, ORANGE, "What a rule fitted before 2014 expects")):
        out += [f'<rect x="{x}" y="42" width="12" height="12" rx="3" fill="{col}"/>', text(x + 18, 53, name, fill=SOFT)]
    for k in range(round(top * 10) + 1):
        out += [f'<line x1="{l}" x2="{w - r}" y1="{Y(k / 10):.1f}" y2="{Y(k / 10):.1f}" stroke="{GRID}"/>', text(l - 8, Y(k / 10) + 4, f"{k * 10}%", "end", 12, SOFT)]
    out += [text(X(y), h - 12, y, "middle", 12, SOFT) for y in range(1990, years[-1] + 1, 5)]
    out.append(f'<line x1="{X(2013.5):.1f}" x2="{X(2013.5):.1f}" y1="{t}" y2="{h - b}" stroke="#999999" stroke-dasharray="4 3"/>')
    for vals, col in ((rule, ORANGE), (seen, BLUE)):
        pts = [(X(y), Y(v)) for y, v in zip(years, vals) if v is not None]
        out.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.5" stroke-linejoin="round" points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in pts)}"/>')
        out += [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{col}"/>' for x, y in pts]
    return page(w, h, "Yearly share of low kelp stretches that came back, observed and expected", out)


def zones(urch):
    """Observed and expected recovery by zone since 2014, with urchin density on the low stretches."""
    Z = urch["zones"]
    w, l, r, t, rh = 860, 240, 190, 96, 40
    h = t + rh * len(Z) + 34
    top = .5
    X = lambda v: l + v / top * (w - l - r)
    out = [text(20, 26, "Recovery by zone since 2014, against urchins on the low stretches", size=17, weight=650)]
    for x, col, name in ((20, BLUE, "Came back each year"), (180, ORANGE, "Expected by the pre-2014 rule")):
        out += [f'<circle cx="{x + 6}" cy="48" r="6" fill="{col}"/>', text(x + 18, 53, name, fill=SOFT)]
    out.append(text(w - 20, t - 12, "Urchins per m²", "end", 12, SOFT))
    for k in range(6):
        out += [f'<line x1="{X(k / 10):.1f}" x2="{X(k / 10):.1f}" y1="{t}" y2="{h - 34}" stroke="{GRID}"/>', text(X(k / 10), h - 14, f"{k * 10}%", "middle", 12, SOFT)]
    for i, z in enumerate(Z):
        y, u = t + rh * (i + .5), z["urchins_on_low"]
        out += [text(l - 14, y + 4, z["zone"], "end"), f'<line x1="{X(z["observed"]):.1f}" x2="{X(z["expected"]):.1f}" y1="{y}" y2="{y}" stroke="#b9b9b9" stroke-width="2"/>',
                f'<circle cx="{X(z["expected"]):.1f}" cy="{y}" r="6" fill="{ORANGE}"/>', f'<circle cx="{X(z["observed"]):.1f}" cy="{y}" r="6" fill="{BLUE}"/>',
                text(w - 20, y + 4, "too few counts" if u is None else f"{u:.2f}" if u < 1 else f"{u:.1f}", "end", fill=SOFT if u is None else INK)]
    return page(w, h, "Observed and expected yearly recovery by zone, with urchin density", out)


def depth(young):
    """Full plants at the same mainland dive sites by depth, before 2014 and since 2019, with 95% intervals on the change."""
    rows = [r for r in young["depth"] if r["what"] == "All three depths"]
    w, l, r, t, rh, top = 860, 240, 220, 96, 56, 12
    h = t + rh * len(rows) + 40
    X = lambda v: l + v / top * (w - l - r)
    out = [text(20, 26, f"Full-grown kelp at the same {rows[0]['sites']} Southern California mainland sites", size=17, weight=650)]
    for x, col, name in ((20, ORANGE, "2004–13"), (110, BLUE, f"{young['late']}")):
        out += [f'<circle cx="{x + 6}" cy="48" r="6" fill="{col}"/>', text(x + 18, 53, name, fill=SOFT)]
    out.append(text(w - 20, t - 12, "Change (95% interval)", "end", 12, SOFT))
    for k in range(0, top + 1, 2):
        out += [f'<line x1="{X(k):.1f}" x2="{X(k):.1f}" y1="{t}" y2="{h - 40}" stroke="{GRID}"/>', text(X(k), h - 22, k, "middle", 12, SOFT)]
    out.append(text(X(top / 2), h - 5, "Plants per 100 m²", "middle", 12, SOFT))
    for i, z in enumerate(rows):
        y, f = t + rh * (i + .5), z["full"]
        out += [text(l - 14, y + 4, {"under 8": "Under 8 m", "8 to 14": "8 to 14 m", "over 14": "Over 14 m"}[z["band"]], "end"),
                f'<line x1="{X(f["before"]):.1f}" x2="{X(f["after"]):.1f}" y1="{y}" y2="{y}" stroke="#b9b9b9" stroke-width="2"/>',
                f'<circle cx="{X(f["before"]):.1f}" cy="{y}" r="6" fill="{ORANGE}"/>', f'<circle cx="{X(f["after"]):.1f}" cy="{y}" r="6" fill="{BLUE}"/>',
                text(w - 20, y + 4, f"×{f['x']:.2f} ({f['ci'][0]:.2f} to {f['ci'][1]:.2f})", "end")]
    return page(w, h, "Full-grown kelp plants by depth, before 2014 and since 2019", out)


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        low = json.load(f)
    with open(sys.argv[2]) as f:
        urch = json.load(f)
    with open(sys.argv[3]) as f:
        young = json.load(f)
    os.makedirs(sys.argv[4], exist_ok=True)
    for name, svg in (("recovery.svg", recovery(low)), ("zones.svg", zones(urch)), ("depth.svg", depth(young))):
        with open(os.path.join(sys.argv[4], name), "w") as f:
            f.write(svg)
        print("wrote", os.path.join(sys.argv[4], name))
