"""
Supplementary Table S15 from bmatrix_simulations.txt.

Usage:
    python scripts/bmatrix_tables.py      -> bmatrix_supplementary_table.md
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SHOW = [("none", "none"),
        ("scale uniform +/-5%", "scale ±5%, one per voxel"),
        ("scale +5% everywhere", "scale +5% in every voxel"),
        ("direction tilt SD 3 deg", "tilt SD 3°, one per voxel"),
        ("linear map SD 2%", "linear map SD 2%, one per voxel"),
        ("linear map SD 5%", "linear map SD 5%, one per voxel"),
        ("per measurement 5% + 3 deg", "scale ±5% and tilt SD 3°, per measurement")]
# perturbations also shown at SNR 20; the rest are in bmatrix_simulations.txt
NOISY = ("none", "scale +5% everywhere", "linear map SD 5%", "per measurement 5% + 3 deg")
ARM = {"OLS": "ols", "measured": "measured", "IWLS": "iwls", "predicted": "predicted"}


def parse():
    cells, block, pert, noise = {}, None, None, None
    for l in (ROOT / "bmatrix_simulations.txt").read_text().split("\n"):
        s = l.strip()
        if s.startswith(("stanford", "sherbrooke")):
            block = (s.split(",")[0].capitalize(), s.split()[-1])
            continue
        if block is None or len(l) < 80 or not l[39:79].split() or l[39:79].split()[0] not in ARM:
            continue
        pert, noise = l[2:32].strip() or pert, l[32:39].strip() or noise
        cells[block + (pert, noise, ARM[l[39:79].split()[0]])] = [float(x) for x in l[79:].split()[:8]]
    return cells


def f(x, signed=False):
    s = f"{x:+.4f}" if signed else f"{x:.4f}"
    if float(s) == 0:
        s = "0.0000"
    return s.replace("-", "−")


def main():
    c = parse()
    out = ["| Protocol | True FA | Perturbation | Noise | Arm | FA bias | FA MAE | FA RMSE | MD bias | MD MAE | MD RMSE "
           "| Angle, mean (95th) | MD offset |", "|" + "---|" * 13]
    for proto in ("Stanford", "Sherbrooke"):
        for fa in ("0.45", "0.71"):
            first = True
            for key, label in SHOW:
                for noise in ("none", "20"):
                    if key == "none" and noise == "none":
                        continue
                    if noise == "20" and key not in NOISY:
                        continue
                    v = {a: c[(proto, fa, key, noise, a)] for a in ARM.values()}
                    same = all(abs(v["measured"][i] - v["predicted"][i]) < 5e-5 for i in range(8))
                    for arm in (("all",) if same else ("measured", "predicted")):
                        r = v["measured" if arm == "all" else arm]
                        off = f(v["measured"][3] - v["predicted"][3], True) if arm in ("measured",) else ""
                        out.append(f"| {proto if first else ''} | {fa if first else ''} | {label if arm != 'predicted' else ''} "
                                   f"| {('none' if noise == 'none' else 'SNR 20') if arm != 'predicted' else ''} | {arm} "
                                   f"| {f(r[0], True)} | {f(r[1])} | {f(r[2])} | {f(r[3], True)} | {f(r[4])} | {f(r[5])} "
                                   f"| {r[6]:.1f} ({r[7]:.1f}) | {off} |")
                        first = False
    p = ROOT / "bmatrix_supplementary_table.md"
    p.write_text("\n".join(out) + "\n")
    print(f"{len(out) - 2} rows -> {p}")


if __name__ == "__main__":
    main()
