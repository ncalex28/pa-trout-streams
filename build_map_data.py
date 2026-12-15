"""Build the map's data files from the PFBC GeoJSON exports.

  map/data.json   one record per trout-stream section (attributes + marker point)
  map/lines.json  each section's course, simplified, index-aligned with data.json rows
  map/lands.json  State Parks, State Game Lands, State Forests and the Local Parks that
                  a trout section passes through, simplified for display
  map/zips.json   ZIP code centroids (Census ZCTA gazetteer) around PA      [needs dl dir]
  map/base.json   county outlines, rivers, towns                            [needs dl dir]

usage: python build_map_data.py [download_dir]
  download_dir holds counties.json, rivers*.json, places.json (Natural Earth / plotly)
  and zcta/2023_Gaz_zcta_national.txt. Without it, zips.json and base.json are left as they are.
"""
import json, math, os, re, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "PA ArcGIS Map Layers GeoJSON")
OUT = os.path.join(HERE, "map")
os.makedirs(OUT, exist_ok=True)

DESIG = ["Keystone Select", "Special Regulation", "Stocked Year-Round", "Stocked",
         "Class A", "Wilderness", "Natural Reproduction"]
# PA State Water Plan subbasins (the Subbasin / SecSubbasi columns)
SUBBASIN = {1: "Upper Delaware", 2: "Central Delaware (Lehigh)", 3: "Lower Delaware (Schuylkill)",
            4: "Upper Susquehanna", 5: "Upper Central Susquehanna", 6: "Lower Central Susquehanna",
            7: "Lower Susquehanna", 8: "Upper West Branch Susquehanna", 9: "Central West Branch Susquehanna",
            10: "Lower West Branch Susquehanna", 11: "Upper Juniata", 12: "Lower Juniata", 13: "Potomac",
            14: "Genesee", 15: "Lake Erie", 16: "Upper Allegheny", 17: "Central Allegheny",
            18: "Lower Allegheny (Kiski-Conemaugh)", 19: "Monongahela (incl. Youghiogheny)", 20: "Ohio (Beaver)"}
BASIN = lambda n: ("Delaware" if n <= 3 else "Susquehanna" if n <= 12 else "Potomac" if n == 13
                   else "Genesee" if n == 14 else "Lake Erie" if n == 15 else "Ohio")
LINE_TOL = 0.0001    # degrees, about 10 m: line simplification
LAND_TOL = 0.0003    # about 30 m: public-land outlines for display


# ---------------- helpers ----------------
def num(s):
    try:
        return float(str(s).replace(",", "").strip())
    except (ValueError, TypeError):
        return None


def wid(s):
    v = num(s)
    return str(int(v)) if v is not None else ""


def load(fn):
    with open(os.path.join(SRC, fn), encoding="utf-8-sig") as f:
        return json.load(f)["features"]


def lines_of(g):
    if not g:
        return []
    return [g["coordinates"]] if g["type"] == "LineString" else g["coordinates"]


def polys_of(g):
    if not g:
        return []
    return [g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]


def simplify(pts, tol):
    """Douglas-Peucker, iterative."""
    if len(pts) < 3:
        return pts
    keep = [False] * len(pts)
    keep[0] = keep[-1] = True
    stack = [(0, len(pts) - 1)]
    t2 = tol * tol
    while stack:
        a, b = stack.pop()
        (x1, y1), (x2, y2) = pts[a][:2], pts[b][:2]
        dx, dy = x2 - x1, y2 - y1
        L = dx * dx + dy * dy
        best, bi = -1, -1
        for i in range(a + 1, b):
            px, py = pts[i][0] - x1, pts[i][1] - y1
            if L:
                t = max(0, min(1, (px * dx + py * dy) / L))
                ex, ey = px - t * dx, py - t * dy
            else:
                ex, ey = px, py
            d = ex * ex + ey * ey
            if d > best:
                best, bi = d, i
        if best > t2:
            keep[bi] = True
            stack += [(a, bi), (bi, b)]
    return [p for p, k in zip(pts, keep) if k]


def seg_len_mi(a, b):
    dx = (b[0] - a[0]) * 69.17 * math.cos(math.radians((a[1] + b[1]) / 2))
    dy = (b[1] - a[1]) * 69.05
    return math.hypot(dx, dy)


def midpoint(lines):
    segs = [(a, b, seg_len_mi(a, b)) for ln in lines for a, b in zip(ln, ln[1:])]
    total = sum(s[2] for s in segs)
    if not total:
        p = lines[0][0]
        return p[1], p[0]
    half = total / 2
    for a, b, l in segs:
        if half <= l:
            t = half / l if l else 0
            return a[1] + (b[1] - a[1]) * t, a[0] + (b[0] - a[0]) * t
        half -= l
    p = lines[-1][-1]
    return p[1], p[0]


# State Forests are in a Lambert Conformal Conic, US survey feet (GRS80): central meridian
# 78 W, origin 39 N, standard parallels 40.5 / 41.5 N. Parameters fitted against the
# file's own LATITUDE/LONGITUDE fields and boundaries shared with the State Game Lands
# and State Parks layers (agreement to roughly 10-20 m).
_A, _F = 6378137.0, 1 / 298.257222101
_E2 = 2 * _F - _F * _F
_E = math.sqrt(_E2)


def _m(ph):
    return math.cos(ph) / math.sqrt(1 - _E2 * math.sin(ph) ** 2)


def _t(ph):
    s = math.sin(ph)
    return math.tan(math.pi / 4 - ph / 2) / ((1 - _E * s) / (1 + _E * s)) ** (_E / 2)


_p1, _p2, _l0, _f0 = map(math.radians, (40.5, 41.5, -78.0, 39.0))
_N = (math.log(_m(_p1)) - math.log(_m(_p2))) / (math.log(_t(_p1)) - math.log(_t(_p2)))
_FF = _m(_p1) / (_N * _t(_p1) ** _N)
_RHO0 = _A * _FF * _t(_f0) ** _N
_FT = 0.3048006096012192
_FE, _FN = 1.0, -15.0   # metres, from the boundary fit


def lcc_inverse(x, y):
    x, y = x * _FT - _FE, y * _FT - _FN
    rho = math.copysign(math.hypot(x, _RHO0 - y), _N)
    t = (rho / (_A * _FF)) ** (1 / _N)
    th = math.atan2(x, _RHO0 - y)
    lon = th / _N + _l0
    ph = math.pi / 2 - 2 * math.atan(t)
    for _ in range(8):
        s = math.sin(ph)
        ph = math.pi / 2 - 2 * math.atan(t * ((1 - _E * s) / (1 + _E * s)) ** (_E / 2))
    return [math.degrees(lon), math.degrees(ph)]


# ---------------- stream sections ----------------
def species(txt):
    t = (txt or "").lower()
    return (1 if "brook" in t else 0) | (2 if "rainbow" in t else 0) | (4 if "brown" in t else 0)


def lim(p):
    u, l = (p.get("SecUpper_1") or "").strip(), (p.get("SecLower_1") or "").strip()
    return f"{u} down to {l}" if u and l else (u or l)


secs = {}
water_info = defaultdict(dict)


def add(layer, f, length, limits, reg, county, name, sp=0, pub=None):
    p = f["properties"]
    w = wid(p.get("RFP_WaterID"))
    key = (p.get("GIS_Key") or "").strip() or f"{layer}:{w}:{p.get('OBJECTID')}"
    lines = [simplify([pt[:2] for pt in ln], LINE_TOL) for ln in lines_of(f["geometry"]) if len(ln) > 1]
    if not lines:
        return
    s = secs.get(key)
    if not s:
        s = secs[key] = dict(w=w, n=(name or "").strip(), c=set(), len=length, lim=(limits or "").strip(),
                             d=set(), reg=set(), sp=0, pub=None, lines=lines,
                             raw=[[pt[:2] for pt in ln] for ln in lines_of(f["geometry"])])
    s["d"].add(layer)
    if reg:
        s["reg"].add(reg.strip())
    for c in re.split(r"[;,]", county or ""):
        if c.strip():
            s["c"].add(c.strip().title())
    s["sp"] |= sp
    if pub is not None:
        s["pub"] = pub
    if not s["len"] and length:
        s["len"] = length


print("reading stream layers…")
for f in load("Keystone Select Stocked Trout Streams.geojson"):
    p = f["properties"]
    add("Keystone Select", f, num(p["Length_MI_"]), lim(p), p["Reg_Name"], p["County"], p["WtrName"])
for f in load("Special Regulation Trout Streams.geojson"):
    p = f["properties"]
    regs = [x.strip() for x in (p.get("Spec_Reg_1") or "", p.get("Spec_Reg_2") or "") if x.strip()]
    add("Special Regulation", f, num(p["Length_MI_"]), lim(p), "; ".join(regs), p.get("CountyString"), p["WtrName"])
for fn, L in (("Stocked Trout Year-Round Streams.geojson", "Stocked Year-Round"),
              ("Stocked Trout Streams.geojson", "Stocked")):
    for f in load(fn):
        p = f["properties"]
        add(L, f, num(p["Length_MI_"]), p["Limits"], p["Reg_Name"], p["County"], p["GNIS_Name"])
for f in load("Class A Trout Streams.geojson"):
    p = f["properties"]
    sp = species(p.get("Fishery"))
    w = wid(p["RFP_WaterID"])
    water_info[w]["sp"] = water_info[w].get("sp", 0) | sp
    sb = num(p.get("SecSubbasi"))
    if sb:
        water_info[w].setdefault("sb", int(sb))
    add("Class A", f, num(p["Length_MI_GIS"]), lim(p), "", p["COUNTY_NAM"], p["WtrName"], sp,
        num(p["Percent_PublicLand"]))
for f in load("Wilderness Trout Streams.geojson"):
    p = f["properties"]
    add("Wilderness", f, num(p["Length_MI_"]), lim(p), "", p["CTNAME"], p["WtrName"], 0, num(p["Percent_PublicLand"]))

by_water = defaultdict(list)
for s in secs.values():
    by_water[s["w"]].append(s)
for f in load("Natural Reproduction Trout Streams.geojson"):
    p = f["properties"]
    w = wid(p["RFP_WaterID"])
    sb = num(p.get("Subbasin"))
    if sb:
        water_info[w].setdefault("sb", int(sb))
    trib = (p.get("Trib") or "").strip()
    if trib and "missing" not in trib.lower():
        water_info[w].setdefault("trib", trib)
    if by_water.get(w):   # fold into the water's other sections
        for s in by_water[w]:
            s["d"].add("Natural Reproduction")
            if s["pub"] is None and not s["d"] & {"Stocked", "Stocked Year-Round", "Keystone Select", "Special Regulation"}:
                s["pub"] = num(p["Percent_PublicLand"])
        continue
    add("Natural Reproduction", f, num(p["Tot_Length_MI"]), p["Limits"], "", p["County"], p["WtrName"], 0,
        num(p["Percent_PublicLand"]))
print(len(secs), "sections")

# ---------------- public lands ----------------
print("reading public lands…")
lands = []   # dict(t=type, n=name, rings=[...], bb=(minx,miny,maxx,maxy))


def add_land(t, name, g, transform=None):
    polys = []
    for poly in polys_of(g):
        rings = []
        for r in poly:
            r = [transform(*pt[:2]) for pt in r] if transform else [pt[:2] for pt in r]
            if len(r) >= 4:
                rings.append(r)
        if rings:
            polys.append(rings)
    if not polys:
        return
    xs = [p[0] for poly in polys for p in poly[0]]
    ys = [p[1] for poly in polys for p in poly[0]]
    lands.append(dict(t=t, n=name, polys=polys, bb=(min(xs), min(ys), max(xs), max(ys))))


for f in load("State Parks.geojson"):
    add_land("park", (f["properties"].get("PARK_NAME") or "State Park").strip(), f["geometry"])
for f in load("State Gamelands.geojson"):
    n = wid(f["properties"].get("SGL"))
    add_land("sgl", f"State Game Lands {n}" if n else "State Game Lands", f["geometry"])
for f in load("State Forests.geojson"):
    p = f["properties"]
    n = (p.get("SF_Name") or "").strip()
    add_land("forest", f"{n} State Forest" if n else "State Forest", f["geometry"], lcc_inverse)
for f in load("Local Parks.geojson"):
    p = f["properties"]
    add_land("local", (p.get("PARK_NAME") or "Local park").strip().title(), f["geometry"])
print(len(lands), "public-land polygons")

CELL = 0.05
grid = defaultdict(list)
for i, L in enumerate(lands):
    x0, y0, x1, y1 = L["bb"]
    for gx in range(int(math.floor(x0 / CELL)), int(math.floor(x1 / CELL)) + 1):
        for gy in range(int(math.floor(y0 / CELL)), int(math.floor(y1 / CELL)) + 1):
            grid[(gx, gy)].append(i)


def in_ring(x, y, r):
    inside = False
    j = len(r) - 1
    for i in range(len(r)):
        xi, yi = r[i]
        xj, yj = r[j]
        if (yi > y) != (yj > y) and x < (xj - xi) * (y - yi) / (yj - yi) + xi:
            inside = not inside
        j = i
    return inside


def lands_at(x, y):
    out = []
    for i in grid.get((int(math.floor(x / CELL)), int(math.floor(y / CELL))), ()):
        L = lands[i]
        x0, y0, x1, y1 = L["bb"]
        if not (x0 <= x <= x1 and y0 <= y <= y1):
            continue
        for poly in L["polys"]:
            if in_ring(x, y, poly[0]) and not any(in_ring(x, y, h) for h in poly[1:]):
                out.append(i)
                break
    return out


print("matching sections to public land…")
used_lands = set()
for k, s in enumerate(secs.values()):
    hit_len, total, names = 0.0, 0.0, defaultdict(float)
    for ln in s["raw"]:
        for a, b in zip(ln, ln[1:]):
            l = seg_len_mi(a, b)
            total += l
            hits = lands_at((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
            if hits:
                hit_len += l
                for i in hits:
                    names[i] += l
    s["landMi"] = round(hit_len, 2) if total else None
    s["landFrac"] = hit_len / total if total else None
    s["lands"] = [i for i, l in sorted(names.items(), key=lambda kv: -kv[1]) if l >= 0.02]
    used_lands.update(s["lands"])
    if k % 1000 == 0:
        print(" ", k)

# ---------------- write data ----------------
regs = []


def ri(x):
    if x not in regs:
        regs.append(x)
    return regs.index(x)


land_ids = {}   # lands index -> output index
land_out = []
for i, L in enumerate(lands):
    if L["t"] != "local" or i in used_lands:
        land_ids[i] = len(land_out)
        land_out.append(L)

rows, line_rows = [], []
for s in secs.values():
    wi = water_info.get(s["w"], {})
    sp = s["sp"] or wi.get("sp", 0)
    sp_src = 1 if s["sp"] else (2 if sp else 0)
    special = set()
    for x in s["reg"]:
        for p in x.split(";"):
            p = re.sub(r"\s+", " ", p.strip().replace("Atificial", "Artificial").replace("Commonweatlh", "Commonwealth"))
            p = re.sub(r"(?i)^catch[ -]and[ -]release", "Catch-and-Release", p)
            p = p.replace("Catch-and-Release, ", "Catch-and-Release ")
            if p and p.lower() not in ("stocked trout water", "stocked trout waters open year-round",
                                       "commonwealth inland waters"):
                special.add(p[0].upper() + p[1:])
    reg = "; ".join(sorted(special)) or ("Stocked trout water rules" if s["d"] & {"Stocked", "Stocked Year-Round"}
                                         else "General inland rules")
    if "Stocked Year-Round" in s["d"]:
        reg += " (open year-round)"
    lat, lon = midpoint(s["lines"])
    stocked = bool(s["d"] & {"Stocked", "Stocked Year-Round", "Keystone Select"})
    length = s["len"] or round(sum(seg_len_mi(a, b) for ln in s["raw"] for a, b in zip(ln, ln[1:])), 2)
    if s["pub"] is not None and length:
        pub_mi, pub_src = round(s["pub"] / 100 * length, 2), 1        # PFBC figure
    elif s["landMi"] is not None:
        pub_mi, pub_src = s["landMi"], 2                              # mapped estimate
    else:
        pub_mi, pub_src = None, 0
    pub_pct = s["pub"] if s["pub"] is not None else (round(s["landFrac"] * 100, 1) if s["landFrac"] is not None else None)
    rows.append([
        s["n"], "; ".join(sorted(s["c"])), round(length or 0, 2), s["lim"],
        sum(1 << DESIG.index(d) for d in s["d"]), ri(reg), round(lat, 5), round(lon, 5),
        sp, sp_src, pub_pct, pub_mi, pub_src, wi.get("sb", 0), wi.get("trib", ""), 1 if stocked else 0,
        [land_ids[i] for i in s["lands"] if i in land_ids], s["w"],
    ])
    # delta-encoded integer coordinates (1e-5 degrees)
    enc = []
    for ln in s["lines"]:
        out, px, py = [], 0, 0
        for x, y in ln:
            ix, iy = round(x * 1e5), round(y * 1e5)
            out += [ix - px, iy - py]
            px, py = ix, iy
        enc.append(out)
    line_rows.append(enc)

order = sorted(range(len(rows)), key=lambda i: (rows[i][0].lower(), rows[i][1]))
rows = [rows[i] for i in order]
line_rows = [line_rows[i] for i in order]
FIELDS = ["name", "county", "len", "limits", "desig", "reg", "lat", "lon", "sp", "spSrc", "pubPct", "pubMi",
          "pubSrc", "subbasin", "trib", "stocked", "lands", "waterId"]
with open(os.path.join(OUT, "data.json"), "w", encoding="utf-8") as f:
    f.write('{"fields":' + json.dumps(FIELDS) + ',"desig":' + json.dumps(DESIG) + ',"regs":' + json.dumps(regs)
            + ',"subbasins":' + json.dumps({k: [v, BASIN(k)] for k, v in SUBBASIN.items()})
            + ',"lands":' + json.dumps([[L["t"], L["n"]] for L in land_out]) + ',"rows":[\n'
            + ",\n".join(json.dumps(r, separators=(",", ":")) for r in rows) + "\n]}")
with open(os.path.join(OUT, "lines.json"), "w", encoding="utf-8") as f:
    f.write("[\n" + ",\n".join(json.dumps(r, separators=(",", ":")) for r in line_rows) + "\n]")
land_json = []
for L in land_out:
    polys = []
    for poly in L["polys"]:
        rings = [[[round(x, 4), round(y, 4)] for x, y in simplify(r, LAND_TOL)] for r in poly]
        rings = [r for r in rings if len(r) >= 4]
        if rings:
            polys.append(rings)
    land_json.append(polys)
with open(os.path.join(OUT, "lands.json"), "w", encoding="utf-8") as f:
    f.write("[\n" + ",\n".join(json.dumps(p, separators=(",", ":")) for p in land_json) + "\n]")
print(len(rows), "map sections;", len(regs), "regulation labels;", len(land_out), "public-land areas kept")

# ---------------- ZIP codes and base map (need download dir) ----------------
if len(sys.argv) > 1:
    dl = sys.argv[1]
    BB = (-81.6, 39.0, -73.8, 42.8)
    inside = lambda x, y: BB[0] <= x <= BB[2] and BB[1] <= y <= BB[3]
    zips = {}
    with open(os.path.join(dl, "zcta", "2023_Gaz_zcta_national.txt"), encoding="utf-8") as f:
        next(f)
        for line in f:
            c = [x.strip() for x in line.split("\t")]
            lat, lon = float(c[5]), float(c[6])
            if inside(lon, lat):
                zips[c[0]] = [round(lat, 4), round(lon, 4)]
    with open(os.path.join(OUT, "zips.json"), "w", encoding="utf-8") as f:
        json.dump(zips, f, separators=(",", ":"))
    print(len(zips), "ZIP codes")

    rnd = lambda ring: [[round(x, 3), round(y, 3)] for x, y in ring]
    BBb = (-81.2, 39.4, -74.3, 42.6)
    inb = lambda x, y: BBb[0] <= x <= BBb[2] and BBb[1] <= y <= BBb[3]
    feats = []
    for f in json.load(open(os.path.join(dl, "counties.json"), encoding="utf-8"))["features"]:
        if f["id"].startswith("42"):
            feats.append(dict(t="c", n=f["properties"]["NAME"], p=[[rnd(r) for r in p] for p in polys_of(f["geometry"])]))
    seen = set()
    for fn in ("rivers.json", "rivers_na.json"):
        for f in json.load(open(os.path.join(dl, fn), encoding="utf-8"))["features"]:
            g = f["geometry"]
            if not g:
                continue
            for ln in (g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]):
                pts = [[round(x, 3), round(y, 3)] for x, y in ln if inb(x, y)]
                k = (f["properties"].get("name"), len(pts), tuple(pts[0]) if pts else None)
                if len(pts) > 1 and k not in seen:
                    seen.add(k)
                    feats.append(dict(t="r", n=f["properties"].get("name") or "", l=pts))
    for f in json.load(open(os.path.join(dl, "places.json"), encoding="utf-8"))["features"]:
        p = f["properties"]
        x, y = f["geometry"]["coordinates"]
        if inb(x, y) and p.get("adm1name") == "Pennsylvania" and (p.get("pop_max") or 0) >= 8000:
            feats.append(dict(t="p", n=p["name"], x=round(x, 3), y=round(y, 3), pop=p.get("pop_max")))
    with open(os.path.join(OUT, "base.json"), "w", encoding="utf-8") as f:
        json.dump(feats, f, separators=(",", ":"))
    print("base map written")
