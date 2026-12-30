#!/usr/bin/env python3
"""Build Iris measured-material tables from refractiveindex.info (CC0).

Usage: build_measured.py <rii-database/data dir> <output dir>
Parses YAML *text* only (no YAML loader, no code from the dataset).
Selects one default dataset per coating-relevant material, resamples
n,k onto a geometric wavelength grid, emits core/src/measured_data.rs
content plus a JSON selection report for audit.

Dataset: Polyanskiy, M. N. Refractiveindex.info database of optical
constants, Scientific Data 11, 94 (2024). CC0 1.0.
"""
import json, math, os, re, sys

DATA = sys.argv[1]
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)

# Existing Iris Material enum -> (rii main dir, anchor n at 550 for sanity)
MAPPED = {
    "BK7": ("__schott_N-BK7", 1.519), "Fused silica": ("SiO2", 1.460),
    "MgF2": ("MgF2", 1.378), "SiO2": ("SiO2", 1.460), "Al2O3": ("Al2O3", 1.768),
    "Ta2O5": ("Ta2O5", 2.15), "TiO2": ("TiO2", 2.35), "ZnS": ("ZnS", 2.35),
    "Silicon": ("Si", 4.08), "Silver": ("Ag", 0.13), "Aluminium": ("Al", 0.96),
    "HfO2": ("HfO2", 1.98), "Nb2O5": ("Nb2O5", 2.35), "ZrO2": ("ZrO2", 2.15),
    "CaF2": ("CaF2", 1.434), "Gold": ("Au", 0.42), "Chromium": ("Cr", 2.60),
    "BaF2": ("BaF2", 1.474), "SrF2": ("SrF2", 1.438), "LiF": ("LiF", 1.392),
    "NaCl": ("NaCl", 1.544), "KCl": ("KCl", 1.490), "ZnSe": ("ZnSe", 2.67),
    "CdTe": ("CdTe", 2.85), "GaAs": ("GaAs", 3.68), "InP": ("InP", 3.42),
    "Germanium": ("Ge", 4.05), "Diamond": ("C", 2.418), "Sapphire": ("Al2O3", 1.768),
    "Y2O3": ("Y2O3", 1.80), "Sc2O3": ("Sc2O3", 1.96), "WO3": ("WO3", 2.10),
    "MoO3": ("MoO3", 2.05), "ZnO": ("ZnO", 1.99), "TiN": ("TiN", 1.85),
    "Si3N4": ("Si3N4", 2.02), "SiC": ("SiC", 2.65), "BN": ("BN", 1.90),
    "Water": ("H2O", 1.333), "Copper": ("Cu", 0.35), "Nickel": ("Ni", 2.05),
    "Titanium": ("Ti", 2.35), "Platinum": ("Pt", 2.05), "Palladium": ("Pd", 1.85),
    "Cobalt": ("Co", 2.25), "Iron": ("Fe", 2.70), "Tin": ("Sn", 1.95),
    "Quartz": ("SiO2", 1.458),
}
# Deposition materials: prefer thin-film datasets when available.
FILM_PREF = {"TiO2","Ta2O5","HfO2","Nb2O5","ZrO2","SiO2","MgF2","Al2O3","ZnS",
             "Si3N4","TiN","ZnO","WO3","MoO3","Y2O3","Sc2O3"}
# Not coating-relevant / gases / cryogenic / alkali metals etc.
EXCLUDE_MAIN = {"Ar","He","Ne","Kr","Xe","N2","O2","H2","D2","CO1","CO2","N2O",
    "NH3","SF6","CS2","Hg","Na","K","Li","Rb","Cs","Ca","Sr","Ba","Eu","Er","Ho",
    "Tm","Yb","Lu","Dy","Tb","Gd","Ce","La","Sc","Y","In","Ga","Pb","Bi","Sb",
    "Te","Se","S","P","B","Be","Mg","Mn","Re","Os","Ir","Ru","Rh","W","Mo","Nb",
    "Ta","V","Hf","Zr","ThF4","D2O"}
BAD_NAME = re.compile(r"(DFT|GW|BSE|-e\.yml|extraordinary|400K|500K|600K|700K|800K|1000K|1500K|2000K|0K|10K|77K)", re.I)

def clean_html(s):
    s = re.sub(r"<[^>]+>", "", s)
    return re.sub(r"\s+", " ", s).strip()

def parse_file(path):
    """Return dict with references, comments, blocks [(type, range, coeffs, rows)]"""
    text = open(path, encoding="utf-8", errors="replace").read()
    refs = ""
    m = re.search(r"REFERENCES: \|\n((?:    .*\n)+)", text)
    if m: refs = clean_html(m.group(1))
    comments = ""
    m = re.search(r"COMMENTS: \|\n((?:    .*\n)+)", text)
    if m: comments = clean_html(m.group(1))
    blocks = []
    # split DATA section entries
    dm = re.search(r"\nDATA:\n(.*?)(?:\nCONDITIONS:|\nPROPERTIES:|\Z)", text, re.S)
    if not dm: return None
    body = dm.group(1)
    for entry in re.split(r"\n  - type: ", body):
        entry = entry.strip()
        if not entry: continue
        if entry.startswith("- type: "): entry = entry[8:]
        lines = entry.splitlines()
        typ = lines[0].strip()
        rng = None; coeffs = None; rows = []
        for ln in lines[1:]:
            s = ln.strip()
            if s.startswith("wavelength_range:"):
                p = s.split(":",1)[1].split()
                if len(p) >= 2:
                    try: rng = (float(p[0]), float(p[1]))
                    except ValueError: pass
            elif s.startswith("coefficients:"):
                try: coeffs = [float(x) for x in s.split(":",1)[1].split()]
                except ValueError: coeffs = None
            else:
                p = s.split()
                if len(p) in (2,3):
                    try: rows.append(tuple(float(x) for x in p))
                    except ValueError: pass
        blocks.append((typ, rng, coeffs, rows))
    return {"refs": refs, "comments": comments, "blocks": blocks}

def formula_n(kind, c, lam):
    """refractiveindex.info dispersion formulas; lam in microns."""
    l2 = lam*lam
    try:
        if kind == 1:
            v = 1.0 + c[0]
            for i in range(1, len(c)-1, 2): v += c[i]*l2/(l2 - c[i+1]**2)
            return math.sqrt(v)
        if kind == 2:
            v = 1.0 + c[0]
            for i in range(1, len(c)-1, 2): v += c[i]*l2/(l2 - c[i+1])
            return math.sqrt(v)
        if kind == 3:
            v = c[0]
            for i in range(1, len(c)-1, 2): v += c[i]*(lam**c[i+1])
            return math.sqrt(v)
        if kind == 4:
            v = c[0]
            for i in range(1, len(c)-3, 4):
                v += c[i]*l2/(l2 - c[i+1]**2) + c[i+2]*l2/(l2 - c[i+3]**2) if False else 0
            # formula 4: n2=c0 + c1 l^c2/(l2-c3^2) + c4 l^c5/(l2-c6^2)+...
            v = c[0]
            for i in range(1, len(c)-3, 4):
                v += c[i]*(lam**c[i+1])/(l2 - c[i+2]**2)
                if i+4 < len(c): pass
            return math.sqrt(v)
        if kind == 5:
            v = c[0]
            for i in range(1, len(c)-1, 2): v += c[i]*(lam**c[i+1])
            return v
        if kind == 6:
            v = 1.0 + c[0]
            for i in range(1, len(c)-1, 2): v += c[i]/(c[i+1] - 1.0/l2)
            return v
        if kind == 7:
            return c[0] + c[1]/(l2-0.028) + c[2]/(l2-0.028)**2 + c[3]*l2 + c[4]*l2**2 + c[5]*l2**3
        if kind == 8:
            v = c[0] + c[1]*l2/(l2-c[2]) + c[3]*l2
            return math.sqrt(v)
        if kind == 9:
            v = c[0] + c[1]/(l2-c[2]) + c[3]*(lam-c[4])/((lam-c[4])**2 + c[5])
            return math.sqrt(v)
    except (ValueError, ZeroDivisionError, IndexError, OverflowError):
        return None
    return None

def interp(rows, x, col):
    if x < rows[0][0] or x > rows[-1][0]: return None
    lo, hi = 0, len(rows)-1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if rows[mid][0] <= x: lo = mid
        else: hi = mid
    a, b = rows[lo], rows[hi]
    if b[0] == a[0]: return a[col]
    f = (x-a[0])/(b[0]-a[0])
    return a[col] + f*(b[col]-a[col])

def dataset_sampler(parsed):
    """Return (lo_um, hi_um, fn(lam_um)->(n,k)|None, kind_str) or None."""
    n_fn = None; k_rows = None; lo = hi = None; kind = ""
    for typ, rng, coeffs, rows in parsed["blocks"]:
        rows = sorted(rows)
        if typ == "tabulated nk" and len(rows) >= 5:
            lo, hi = rows[0][0], rows[-1][0]
            n_fn = lambda lam, r=rows: (interp(r, lam, 1), interp(r, lam, 2))
            kind = "tabulated nk"
        elif typ == "tabulated n" and len(rows) >= 5 and n_fn is None:
            lo, hi = rows[0][0], rows[-1][0]
            n_fn = lambda lam, r=rows: (interp(r, lam, 1), 0.0)
            kind = "tabulated n"
        elif typ == "tabulated k" and len(rows) >= 3:
            k_rows = rows
        elif typ.startswith("formula") and coeffs and rng:
            try: fk = int(typ.split()[1])
            except Exception: continue
            if fk not in (1,2,3,5,6,7,8,9): continue
            lo, hi = rng
            n_fn = lambda lam, fk=fk, c=coeffs: (formula_n(fk, c, lam), 0.0)
            kind = f"formula {fk}"
    if n_fn is None or lo is None: return None
    def fn(lam):
        if lam < lo or lam > hi: return None
        r = n_fn(lam)
        if r is None or r[0] is None: return None
        n, k = r
        if k_rows is not None:
            kk = interp(k_rows, lam, 1)
            if kk is not None: k = kk
        if not (0.05 < n < 8.0) or not (0.0 <= k < 30.0): return None
        return (n, k)
    return lo, hi, fn, kind

def score_dataset(name, fname, parsed, samp, anchor_n550):
    lo, hi, fn, kind = samp
    # must overlap coating band meaningfully
    if hi < 0.35 or lo > 1.6: return None
    cov = min(hi, 2.5) - max(lo, 0.25)          # coverage 250-2500 nm
    if cov < 0.25: return None
    vis = fn(0.55)
    s = cov*10.0
    if vis: s += 6.0
    if lo <= 0.4: s += 2.0
    if hi >= 1.1: s += 2.0
    if kind == "tabulated nk": s += 2.0
    if BAD_NAME.search(fname): s -= 25.0
    if re.search(r"thin film", parsed["comments"], re.I):
        s += 8.0 if name in FILM_PREF else -2.0
    if lo > 0.40: s -= 8.0
    if lo > 0.55: s -= 16.0
    if re.search(r"Rakic", fname): s -= 6.0  # oscillator-model fit, not raw data
    if re.search(r"(Johnson|Malitson|Querry|Palik)", fname): s += 3.0
    if re.search(r"(Werner|Rodriguez|Zhukovsky)", fname): s -= 8.0  # computed/DFT-leaning sets
    if re.search(r"\d+nm", fname) and name not in FILM_PREF: s -= 6.0
    if "film" in fname.lower() and name not in FILM_PREF: s -= 14.0
    if re.search(r"amorphous", fname, re.I) and name in FILM_PREF: s += 3.0
    if anchor_n550 and vis:
        s -= min(40.0, abs(vis[0]-anchor_n550)*20.0)
    return s

def resample(samp, points=160):
    lo, hi, fn, kind = samp
    lo_nm = max(lo*1000.0, 180.0); hi_nm = min(hi*1000.0, 10000.0)
    if hi_nm <= lo_nm*1.2: return None
    out = []
    for i in range(points):
        w = lo_nm * (hi_nm/lo_nm)**(i/(points-1))
        r = fn(w/1000.0)
        if r is None: continue
        out.append((round(w), r[0], r[1]))
    # dedupe wavelengths, keep monotonic
    ded = []
    for p in out:
        if ded and p[0] <= ded[-1][0]: continue
        ded.append(p)
    return ded if len(ded) >= 20 else None

def short_source(fname, refs):
    stem = os.path.splitext(fname)[0]
    year = re.search(r"\((1[89]\d\d|20\d\d)\)", refs)
    return f"{stem} {year.group(1)}" if year else stem

def pick(candidates):
    """candidates: list of (score, display_name, fname, parsed, samp)"""
    cand = [c for c in candidates if c[0] is not None]
    if not cand: return None
    cand.sort(key=lambda c: -c[0])
    return cand[0]

materials = []   # dicts for emission
report = []

def add_material(key, display, category, chosen, mapped_to=None):
    score, fname, parsed, samp = chosen
    pts = resample(samp)
    if not pts: return False
    materials.append({
        "key": key, "name": display, "category": category,
        "source": short_source(fname, parsed["refs"]),
        "reference": parsed["refs"][:220],
        "kind": samp[3], "range_nm": [pts[0][0], pts[-1][0]],
        "points": pts, "mapped_to": mapped_to,
    })
    report.append({"key": key, "name": display, "file": fname,
                   "source": materials[-1]["source"], "kind": samp[3],
                   "range_nm": materials[-1]["range_nm"],
                   "n550": (lambda r: round(r[0],4) if r else None)(samp[2](0.55)),
                   "k550": (lambda r: round(r[1],5) if r else None)(samp[2](0.55)),
                   "mapped_to": mapped_to})
    return True

def candidates_in(dirpath, anchor=None, matname=""):
    out = []
    if not os.path.isdir(dirpath): return out
    for sub in ("nk", "n2"):
        d = os.path.join(dirpath, sub)
        if not os.path.isdir(d): continue
        for fname in sorted(os.listdir(d)):
            if not fname.endswith(".yml"): continue
            parsed = parse_file(os.path.join(d, fname))
            if not parsed: continue
            samp = dataset_sampler(parsed)
            if not samp: continue
            s = score_dataset(matname, fname, parsed, samp, anchor)
            if s is not None: out.append((s, fname, parsed, samp))
    return out

# --- main/ materials ---
main_dir = os.path.join(DATA, "main")
anchor_by_dir = {}
for disp, (d, anchor) in MAPPED.items(): anchor_by_dir.setdefault(d, anchor)
mapped_dirs = {}
for disp, (d, anchor) in MAPPED.items():
    if disp in ("Sapphire", "Quartz"): continue  # crystal overrides below
    mapped_dirs.setdefault(d, []).append(disp)

for name in sorted(os.listdir(main_dir)):
    if name in EXCLUDE_MAIN: continue
    dirpath = os.path.join(main_dir, name)
    if not os.path.isdir(dirpath): continue
    anchor = anchor_by_dir.get(name)
    chosen = pick(candidates_in(dirpath, anchor, name))
    if not chosen: continue
    # display name from about.yml first NAMES entry
    display = name
    about = os.path.join(dirpath, "about.yml")
    if os.path.exists(about):
        t = open(about, encoding="utf-8", errors="replace").read()
        m = re.search(r"NAMES:\n  - (.+)", t)
        if m: display = clean_html(m.group(1))
    add_material(name, display, "main", chosen,
                 mapped_to=mapped_dirs.get(name))

# --- crystal overrides: sapphire != Al2O3 film, quartz != fused silica ---
for key, dirn, want, anchor in [("Sapphire","Al2O3","Malitson-o",1.768),
                                ("Quartz","SiO2","Ghosh-o",1.544)]:
    cands = [c for c in candidates_in(os.path.join(main_dir, dirn), anchor, dirn)
             if want in c[1]]
    chosen = pick(cands)
    if chosen: add_material(key, key, "crystal", chosen, mapped_to=[key])

# --- Schott optical glasses (substrates) ---
schott_dir = os.path.join(DATA, "specs", "schott", "optical")
SCHOTT_WANT = re.compile(r"^(N-)?(BK7|BAK4|SK|SSK|LAK|LAF|LASF|SF|F2|F5|LF5|LLF1|FK|K7|K10|BAF|BASF|PK|PSK|ZKN7)")
if os.path.isdir(schott_dir):
    taken = 0
    for fname in sorted(os.listdir(schott_dir)):
        if not fname.endswith(".yml") or taken >= 80: continue
        glass = fname[:-4]
        if not SCHOTT_WANT.match(glass): continue
        if glass in ("N-BK7",): continue  # mapped separately below
        parsed = parse_file(os.path.join(schott_dir, fname))
        if not parsed: continue
        samp = dataset_sampler(parsed)
        if not samp: continue
        s = score_dataset(glass, fname, parsed, samp, None)
        if s is None: continue
        if add_material(f"Schott {glass}", f"Schott {glass}", "glass",
                        (s, fname, parsed, samp)):
            taken += 1
    # N-BK7 as the BK7 measured source
    p = os.path.join(schott_dir, "N-BK7.yml")
    if os.path.exists(p):
        parsed = parse_file(p); samp = dataset_sampler(parsed)
        if samp:
            add_material("N-BK7", "Schott N-BK7", "glass",
                         (99.0, "N-BK7.yml", parsed, samp), mapped_to=["BK7"])

# --- misc glasses: Zerodur, D263, soda-lime ---
for key, disp, path in [
    ("Zerodur", "Schott Zerodur", "specs/schott/misc/ZERODUR.yml"),
    ("D263", "Schott D263", "specs/schott/misc/D263TECO.yml")]:
    fp = os.path.join(DATA, path)
    if os.path.exists(fp):
        parsed = parse_file(fp); samp = dataset_sampler(parsed) if parsed else None
        if samp: add_material(key, disp, "glass",
                              (99.0, os.path.basename(fp), parsed, samp),
                              mapped_to=[key])
soda = os.path.join(DATA, "glass", "misc", "soda-lime")
chosen = pick(candidates_in(soda, 1.519, "soda-lime"))
if chosen: add_material("Soda-lime", "Soda-lime glass", "glass", chosen,
                        mapped_to=["Soda-lime"])

# --- organic polymers / liquids of coating interest ---
organic_dir = os.path.join(DATA, "organic")
ORG_WANT = {"polycarbonate": "Polycarbonate", "poly(methyl methacrylate)": "PMMA",
            "polystyrene": "Polystyrene", "polyethylene terephthalate": "PET",
            "polydimethylsiloxane": "PDMS", "ethanol": "Ethanol",
            "glycerol": "Glycerol", "polyvinyl alcohol": "PVA"}
if os.path.isdir(organic_dir):
    for name in sorted(os.listdir(organic_dir)):
        hit = [v for k, v in ORG_WANT.items() if name.lower().endswith("- " + k)]
        if not hit: continue
        dirpath = os.path.join(organic_dir, name)
        chosen = pick(candidates_in(dirpath, None, hit[0]))
        if chosen:
            mapped = [hit[0]] if hit[0] in ("Polycarbonate","PMMA","Polystyrene","Ethanol","Glycerol") else None
            add_material(hit[0], hit[0], "organic", chosen, mapped_to=mapped)

# Dedupe by key (keep first)
seen = set(); uniq = []
for m in materials:
    if m["key"] in seen: continue
    seen.add(m["key"]); uniq.append(m)
materials = uniq
materials.sort(key=lambda m: m["key"].lower())

# --- emit Rust ---
def rs_str(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'
lines = []
lines.append("// Measured optical constants from refractiveindex.info (CC0 1.0).")
lines.append("// Generated by tools/build_measured.py - do not edit by hand.")
lines.append("// Citation: Polyanskiy, M. N. Refractiveindex.info database of")
lines.append("// optical constants, Scientific Data 11, 94 (2024).")
lines.append("// One default dataset per material, resampled onto a geometric")
lines.append("// wavelength grid; source + measured range kept per entry.")
lines.append("")
for i, m in enumerate(materials):
    def flt(v):
        t = f"{v:.5g}"
        return t if ("." in t or "e" in t) else t + ".0"
    pts = ",".join(f"({w}.0,{flt(n)},{flt(k)})" for w, n, k in m["points"])
    lines.append(f"static M{i}: &[(f64, f64, f64)] = &[{pts}];")
lines.append("")
lines.append("pub static MEASURED: &[MeasuredMaterial] = &[")
for i, m in enumerate(materials):
    lines.append("    MeasuredMaterial { key: %s, name: %s, category: %s, source: %s, reference: %s, kind: %s, data: M%d }," % (
        rs_str(m["key"]), rs_str(m["name"]), rs_str(m["category"]),
        rs_str(m["source"]), rs_str(m["reference"]), rs_str(m["kind"]), i))
lines.append("];")
open(os.path.join(OUT, "measured_data.rs"), "w").write("\n".join(lines) + "\n")
json.dump({"count": len(materials), "materials": report},
          open(os.path.join(OUT, "measured-report.json"), "w"), indent=1)
print(f"materials={len(materials)}")
for r in report:
    if r["mapped_to"]:
        print(f"MAPPED {r['mapped_to']} <- {r['key']} {r['file']} {r['kind']} "
              f"{r['range_nm']} n550={r['n550']} k550={r['k550']}")
