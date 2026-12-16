"""
Supplementary Tables S17 and S18 from the outputs of test_retest_analysis.py.

S17: the main test-retest results under each white-matter rule (--wm fast,
fast90, fast-keep, fa), unprocessed and after PreQual.
S18: voxel counts of every scan under the main rule (--wm fast).

Run test_retest_analysis.py for the four rules and both sources first.
Output (repository root): test_retest_supplementary_tables.md
"""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RULES = [("fast", "FAST white matter, PVE ≥ 0.5, inadmissible removed (main analysis)"),
         ("fast90", "FAST white matter, PVE ≥ 0.9, inadmissible removed"),
         ("fast-keep", "FAST white matter, PVE ≥ 0.5, no voxel removed"),
         ("fa", "FA > 0.2 and admissible in all five arms (first revision)")]
M = "−"


def name(kind, source, rule):
    return ROOT / f"test_retest_{kind}b1000{'' if source == 'raw' else '_prequal'}{'' if rule == 'fast' else '_wm-' + rule}"


def grab(txt, pattern, flags=0):
    m = re.search(pattern, txt, flags)
    if not m:
        raise SystemExit(f"pattern not found: {pattern}")
    return m.groups() if m.lastindex and m.lastindex > 1 else m.group(1)


def summary(source, rule):
    t = Path(str(name("", source, rule)) + ".txt").read_text()
    md = t[t.index("=== MD: estimator offset"):t.index("=== The offset is not constant")]
    mean, lo, hi = grab(md, r"DIPY WLS \(predicted\)\s+\+?(-?[\d.]+)\s+\+?(-?[\d.]+)\s+\+?(-?[\d.]+)")
    dflt = max(abs(float(v)) for v in re.findall(r"mean ([+-][\d.]+)%", md))
    meas, d0, d1, ratio = grab(t, r"MD: between-scanner CoV ([\d.]+)% with measured-signal weighting against ([\d.]+)-([\d.]+)% "
                                  r"with the three defaults \(ratio ([\d.]+)\)")
    spread = grab(t, r"MD, weighting schemes:.*largest difference between scanners [\d.]+ \(([\d.]+)%\)")
    rho = grab(t, r"MD \(FSL --wls minus DIPY WLS\): Spearman rho with b = 0 SNR = \+?(-?[\d.]+)")
    vox = grab(t, r"WM voxels per scan: median ([\d,]+)")
    excl, e0, e1 = grab(t, r"inadmissible in at least one arm: mean ([\d.]+)% \(range ([\d.]+)-([\d.]+)\)")
    return (f"{vox} | {excl} ({e0}–{e1}) | {float(mean):.1f} ({float(lo):.1f}–{float(hi):.1f}) | {dflt:.2f} | "
            f"{d0 if d0 == d1 else d0 + '–' + d1} | {meas} | {ratio} | {spread} | {float(rho):+.2f}").replace("-", M).replace(f"{M}keep", "-keep")


def main():
    out = ["| Data | White matter rule | Voxels per scan (median) | Candidates inadmissible in any arm, % (range) | "
           "MD offset, measured vs. predicted, % (range) | Largest MD difference between defaults, % | "
           "Between-scanner MD CoV, defaults, % | Between-scanner MD CoV, measured, % | Ratio | "
           "Spread of the offset between scanners, % of MD | Spearman ρ, offset vs. SNR |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for source, lab in (("raw", "Unprocessed"), ("prequal", "Preprocessed")):
        for i, (rule, desc) in enumerate(RULES):
            row = summary(source, rule)
            out.append(f"| {lab if i == 0 else ''} | {desc} | {row} |")
    out.append("")
    out.append("| Subject | Session | Scan | Scanner | Voxel (mm) | b = 0 SNR | Brain mask | FAST WM, raw | Removed, raw | "
               "Analysed, raw | Brain mask, preprocessed | FAST WM, preprocessed | Removed, preprocessed | Analysed, preprocessed |")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    raw = list(csv.DictReader(open(str(name("scans_", "raw", "fast")) + ".tsv"), delimiter="\t"))
    pre = {(r["sub"], r["ses"], r["run"]): r for r in
           csv.DictReader(open(str(name("scans_", "prequal", "fast")) + ".tsv"), delimiter="\t")}
    order = ["1A", "1B", "2", "3"]
    tot = [0] * 8
    for r in sorted(raw, key=lambda r: (r["cohort"], r["sub"], order.index(r["scanner"]), r["ses"], r["run"])):
        q = pre[(r["sub"], r["ses"], r["run"])]
        snr = "n/a" if r["snr_b0"] == "nan" else f"{float(r['snr_b0']):.1f}"
        vals = [int(r["brain"]), int(r["wm_candidate"]), int(r["wm_inadm"]), int(r["wm"]),
                int(q["brain"]), int(q["wm_candidate"]), int(q["wm_inadm"]), int(q["wm"])]
        tot = [a + b for a, b in zip(tot, vals)]
        out.append(f"| {r['sub'][4:]} | {r['ses'][4:]} | {r['run'][4:]} | {r['scanner']} | "
                   f"{r['voxel_mm'].replace('x', ' × ')} | {snr} | " + " | ".join(f"{v:,}" for v in vals) + " |")
    out.append("| All 38 scans | | | | | | " + " | ".join(f"{v:,}" for v in tot) + " |")
    (ROOT / "test_retest_supplementary_tables.md").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
