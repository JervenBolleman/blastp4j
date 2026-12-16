"""Draw the paired-round wall-time ratios of two systems as an SVG violin plot,
one row per CPU model, for a single commit across every run the fleet has done.

Usage:
    violin.py <reports dir> <commit> <num> <den> <title> <out.svg>

<reports dir> holds one <run_id>.json per run, copied out of the `reports`
branch, where they live as runs/<run_id>/summary.json:

    git fetch origin reports
    mkdir -p /tmp/reports
    for d in $(git ls-tree --name-only origin/reports runs/); do
      r=$(basename "$d")
      git show "origin/reports:runs/$r/summary.json" > "/tmp/reports/$r.json"
    done

<num> and <den> name two of: jvm, fast, blast, blastfast, almost, almostfast, tuned, tunedfast.
tuned and tunedfast are BLAST+ built with -O3 for the runner's own CPU model (.github/scripts/build-tuned-blastp.sh)
rather than for the baseline NCBI ships, so "jvm tuned" is the comparison that holds the build flags fixed and
"tuned blast" is what those flags alone are worth. Like the other baselines they run BASE rounds, so the pairing
arithmetic below needs no change for them.
Example, blastp4j against the BLAST+ binary NCBI ships:

    violin.py /tmp/reports 931fad7 jvm blast \\
        "blastp4j against NCBI's BLAST+ 2.17.0 — 750 human proteins against the human proteome" \\
        blastp4j-vs-blast.svg

Pairing. A summary row pools every job that ran on that (architecture, CPU
model) cell, and `merged_rounds` concatenates the jobs end to end. The workflow
gives the code 14 rounds per job and each baseline 3, and only rounds 1-3 of a
job are genuinely interleaved against each other, so the valid comparison is
blast[3j+i] against jvm[14j+i] for i in 0..2 -- three pairs per job. Taking
a[i]/b[i] over the concatenated arrays, as report.py's own violin does, silently
pairs job 1's code rounds against jobs 1..3's baseline rounds whenever a cell
pooled more than one job. Rows whose round counts do not fit the 14/3 shape are
skipped rather than guessed at.

The SVG carries its own dark-mode rule, so it stays readable through <img>.
"""
import json, os, sys, glob, math
from collections import defaultdict
import numpy as np

REPORTS, TARGET, NUM, DEN, TITLE, OUT = sys.argv[1:7]
BASE, CODE = 3, 14
LONG = {"jvm": "blastp4j", "blast": "BLAST+ blastp", "almost": "almostblastp",
        "fast": "fastblastp", "blastfast": "BLAST+ blastp -task blastp-fast",
        "almostfast": "almostfastblastp", "tuned": "BLAST+ blastp built for this CPU",
        "tunedfast": "BLAST+ blastp -task blastp-fast built for this CPU"}

def commit_of(row, s):
    c = row.get("jvm_commit") or ""
    if not c:
        for line in s.get("code", []):
            if "`" in line:
                c = line.split("`")[1]
                break
    return c[:7]

cells = defaultdict(list)
meta = defaultdict(lambda: {"runs": set(), "jobs": 0})
for p in sorted(glob.glob(os.path.join(REPORTS, "*.json"))):
    s = json.load(open(p))
    rid = os.path.basename(p)[:-5]
    for r in s.get("rows") or []:
        if commit_of(r, s) != TARGET:
            continue
        rnd = r.get("rounds") or {}
        pick = lambda k: [x for x in (rnd.get(k) or []) if x is not None]
        blast, jvm = pick("blast"), pick("jvm")
        if not blast or len(blast) % BASE or len(jvm) != CODE * (len(blast) // BASE):
            continue
        njobs = len(blast) // BASE
        a, b = pick(NUM), pick(DEN)
        an = CODE if NUM in ("jvm", "fast") else BASE
        bn = CODE if DEN in ("jvm", "fast") else BASE
        if len(a) != an * njobs or len(b) != bn * njobs:
            continue
        key = (r["architecture"], r.get("cpu", "?"), bool(r.get("wide512")))
        meta[key]["runs"].add(rid)
        meta[key]["jobs"] += njobs
        for j in range(njobs):
            for i in range(BASE):
                x, y = a[j * an + i], b[j * bn + i]
                if x and y:
                    cells[key].append(x / y)

SHORT = {"AMD EPYC 7763 64-Core Processor": "AMD EPYC 7763 (Zen 3)",
         "AMD EPYC 9V45 96-Core Processor": "AMD EPYC 9V45 (Zen 5)",
         "AMD EPYC 9V74 80-Core Processor": "AMD EPYC 9V74 (Zen 4)",
         "INTEL(R) XEON(R) PLATINUM 8573C": "Intel Xeon Platinum 8573C",
         "Intel(R) Xeon(R) 6975P-C": "Intel Xeon 6975P-C (Granite Rapids)",
         "Intel(R) Xeon(R) Platinum 8370C CPU @ 2.80GHz": "Intel Xeon Platinum 8370C",
         "Neoverse-N2": "Arm Neoverse-N2", "Neoverse-V3": "Arm Neoverse-V3"}

rows = []
for key, v in cells.items():
    arch, cpu, wide = key
    a = np.array(v)
    n = len(a)
    m, sd = a.mean(), a.std(ddof=1)
    h = 2.576 * sd / math.sqrt(n)
    fam = "arm" if arch == "aarch64" else ("x86w" if wide else "x86")
    rows.append({"label": SHORT.get(cpu, cpu) + (" · AVX-512" if wide else ""),
                 "fam": fam, "v": a, "n": n, "mean": m, "lo": m - h, "hi": m + h,
                 "runs": len(meta[key]["runs"]), "jobs": meta[key]["jobs"]})
rows.sort(key=lambda r: r["mean"])

# --- geometry -------------------------------------------------------------
L, R, T, B = 344, 152, 72, 76
ROW, W = 46, 1060
H = T + ROW * len(rows) + B
lo = min(float(r["v"].min()) for r in rows)
hi = max(float(r["v"].max()) for r in rows)
lo, hi = min(lo, 1.0), max(hi, 1.0)
pad = (hi - lo) * 0.06
x0, x1 = lo - pad, hi + pad
def X(t): return L + (t - x0) / (x1 - x0) * (W - L - R)

def kde(a, grid):
    n = len(a)
    sd = a.std(ddof=1)
    q = np.percentile(a, [25, 75])
    spread = min(sd, (q[1] - q[0]) / 1.349) or sd
    h = 0.9 * spread * n ** (-0.2) or 1e-4
    z = (grid[:, None] - a[None, :]) / h
    return np.exp(-0.5 * z * z).sum(axis=1) / (n * h * math.sqrt(2 * math.pi))

COL = {"arm": "#1f7a8c", "x86": "#b8860b", "x86w": "#9a3b8f"}
FAM = {"arm": "AArch64", "x86": "x86-64, 256-bit vectors", "x86w": "x86-64, AVX-512"}

out = []
out.append(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
           f'font-family="system-ui, -apple-system, Segoe UI, Helvetica, Arial, sans-serif" role="img" '
           f'aria-label="{TITLE}">')
out.append("""<style>
  :root { color-scheme: light dark; }
  .bg { fill: #ffffff; }
  .ink { fill: #111111; }
  .muted { fill: #555555; }
  .grid { stroke: #cccccc; }
  .axis { stroke: #111111; }
  .par  { stroke: #c0392b; }
  .parT { fill: #c0392b; }
  @media (prefers-color-scheme: dark) {
    .bg { fill: #121212; }
    .ink { fill: #f0f0f0; }
    .muted { fill: #b0b0b0; }
    .grid { stroke: #3a3a3a; }
    .axis { stroke: #f0f0f0; }
    .par  { stroke: #ff7a6b; }
    .parT { fill: #ff7a6b; }
  }
  text { font-size: 13px; }
  .t   { font-size: 17px; font-weight: 600; }
  .s   { font-size: 12px; }
  .n   { font-size: 11px; }
</style>""")
out.append(f'<rect class="bg" x="0" y="0" width="{W}" height="{H}"/>')
out.append(f'<text class="t ink" x="16" y="26">{TITLE}</text>')
out.append(f'<text class="s muted" x="16" y="46">Each point is one interleaved round-pair on one machine; '
           f'violins are the kernel density. Commit {TARGET}.</text>')

# ticks
step = 0.05 if (x1 - x0) < 0.8 else 0.1
t = math.floor(x0 / step) * step
while t <= x1 + 1e-9:
    if t >= x0:
        out.append(f'<line class="grid" x1="{X(t):.1f}" y1="{T-10}" x2="{X(t):.1f}" y2="{T + ROW*len(rows) + 6}" '
                   f'stroke-dasharray="2 3"/>')
        out.append(f'<text class="s muted" x="{X(t):.1f}" y="{T + ROW*len(rows) + 24}" text-anchor="middle">'
                   f'{t:.2f}</text>')
    t += step
out.append(f'<text class="s muted" x="{(L + W - R)/2:.1f}" y="{T + ROW*len(rows) + 48}" text-anchor="middle">'
           f'wall time of {LONG.get(NUM, NUM)} over wall time of {LONG.get(DEN, DEN)}, same machine, same round</text>')
out.append(f'<text class="n muted" x="{W-16}" y="{T-26}" text-anchor="end">less wall time</text>')
out.append(f'<text class="n muted" x="{W-16}" y="{T-13}" text-anchor="end">than {LONG.get(DEN, DEN)}</text>')

# parity
out.append(f'<line class="par" x1="{X(1):.1f}" y1="{T-16}" x2="{X(1):.1f}" y2="{T + ROW*len(rows) + 6}" '
           f'stroke-width="1.6"/>')
out.append(f'<text class="s parT" x="{X(1):.1f}" y="{T-22}" text-anchor="middle">parity</text>')

rng = np.random.default_rng(7)
for i, r in enumerate(rows):
    cy = T + ROW * i + ROW / 2
    c = COL[r["fam"]]
    out.append(f'<text class="ink" x="{L-16}" y="{cy+1}" text-anchor="end">{r["label"]}</text>')
    out.append(f'<text class="n muted" x="{L-16}" y="{cy+15}" text-anchor="end">'
               f'N={r["n"]} round-pairs, {r["runs"]} run{"s" if r["runs"] != 1 else ""}, {r["jobs"]} job{"s" if r["jobs"] != 1 else ""}</text>')
    a = r["v"]
    half = ROW * 0.34
    if r["n"] >= 9 and a.std(ddof=1) > 0:
        g = np.linspace(a.min() - 3e-3, a.max() + 3e-3, 240)
        d = kde(a, g)
        d = d / d.max() * half
        up = " ".join(f"{X(g[k]):.1f},{cy - d[k]:.1f}" for k in range(len(g)))
        dn = " ".join(f"{X(g[k]):.1f},{cy + d[k]:.1f}" for k in reversed(range(len(g))))
        out.append(f'<polygon points="{up} {dn}" fill="{c}" fill-opacity="0.18" stroke="{c}" stroke-width="1.3"/>')
    jit = (rng.random(r["n"]) - 0.5) * half * 1.05
    for v, dy in zip(a, jit):
        out.append(f'<circle cx="{X(v):.1f}" cy="{cy + dy:.1f}" r="2.1" fill="{c}" fill-opacity="0.55"/>')
    out.append(f'<line x1="{X(r["lo"]):.1f}" y1="{cy:.1f}" x2="{X(r["hi"]):.1f}" y2="{cy:.1f}" '
               f'stroke="{c}" stroke-width="2.4"/>')
    for e in ("lo", "hi"):
        out.append(f'<line x1="{X(r[e]):.1f}" y1="{cy-5:.1f}" x2="{X(r[e]):.1f}" y2="{cy+5:.1f}" '
                   f'stroke="{c}" stroke-width="2.4"/>')
    out.append(f'<circle cx="{X(r["mean"]):.1f}" cy="{cy:.1f}" r="4.4" fill="{c}" stroke="#ffffff" stroke-width="1.4"/>')
    pct = (1 - r["mean"]) * 100
    sign = "−" if pct > 0 else "+"
    out.append(f'<text class="ink" x="{W-16}" y="{cy+5}" text-anchor="end">{sign}{abs(pct):.1f}%</text>')

# legend
lx = 16
ly = H - 16
for fam in ("arm", "x86", "x86w"):
    if not any(r["fam"] == fam for r in rows):
        continue
    out.append(f'<circle cx="{lx+5}" cy="{ly-4}" r="5" fill="{COL[fam]}" fill-opacity="0.7"/>')
    out.append(f'<text class="s muted" x="{lx+16}" y="{ly}">{FAM[fam]}</text>')
    lx += 16 + 7.3 * len(FAM[fam]) + 26
out.append(f'<text class="s muted" x="{W-16}" y="{ly}" text-anchor="end">'
           f'mean and 99% confidence interval</text>')
out.append("</svg>")
open(OUT, "w").write("\n".join(out) + "\n")
print(f"wrote {OUT}: {len(rows)} cells, {sum(r['n'] for r in rows)} round-pairs")
for r in rows:
    print(f"  {r['label']:42s} N={r['n']:3d} mean={r['mean']:.4f} "
          f"[{r['lo']:.4f},{r['hi']:.4f}]  {100*(1-r['mean']):+.2f}%")
