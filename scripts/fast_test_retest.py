"""
Estimator-independent white matter for each MASiVar test-retest scan.

Run inside the project container, which provides FSL:

    docker run --rm -v "$PWD":/work -w /work \
        --entrypoint python dmri-rosetta scripts/fast_test_retest.py

For every scan fitted by fit_test_retest.py, the brain is segmented with FSL
FAST into three classes, using the b = 0 volume and the mean
diffusion-weighted volume as two channels, inside the shared median_otsu
brain mask. This is the segmentation fit_all_arms.py applies to the Stanford
and Sherbrooke data: no tensor estimator is involved, so the resulting voxel
set cannot depend on any of the fits being compared.

With --source prequal the segmentation is run on the PreQual-preprocessed
scan itself (fetch_masivar.py --prequal), because distortion correction moves
the preprocessed image off the grid of the raw one.

Output, next to the fits of each scan:
    b0_brain.nii.gz, dwi_brain.nii.gz   the two channels
    fast_pve_{0,1,2}.nii.gz             partial-volume maps
"""
import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

import nibabel as nib
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "masivar"
OUT = RAW / "derivatives" / "rosetta"
SOURCES = {"raw": RAW, "prequal": RAW / "derivatives" / "prequal-v1.0.0"}


def save(arr, ref, path):
    nib.save(nib.Nifti1Image(np.nan_to_num(arr).astype(np.float32), ref.affine), str(path))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--shell", default="1000")
    ap.add_argument("--source", default="raw", choices=SOURCES)
    ap.add_argument("--only", help="regex on <sub>_<ses>_<run> to restrict the scans segmented")
    args = ap.parse_args()
    if not shutil.which("fast"):
        sys.exit("fast not on PATH — run inside the project container")

    base = OUT / (f"b{args.shell}" + ("" if args.source == "raw" else f"_{args.source}"))
    todo = sorted(base.glob("sub-*/ses-*/run-*/done"))
    if args.only:
        todo = [t for t in todo if re.search(args.only, "_".join(t.parent.parts[-3:]))]
    print(f"{len(todo)} scans at b = {args.shell} ({args.source})")
    for i, done in enumerate(todo, 1):
        d = done.parent
        if all((d / f"fast_pve_{k}.nii.gz").exists() for k in range(3)):
            continue
        f = RAW / done.read_text().strip()
        if not f.exists():
            sys.exit(f"input scan missing: {f}")
        img = nib.load(str(f))
        bvals = np.loadtxt(str(f)[: -len(".nii.gz")] + ".bval")
        m = nib.load(str(d / "mask.nii.gz")).get_fdata() > 0
        x = img.get_fdata(dtype=np.float32)
        save(x[..., bvals < 50].mean(-1) * m, img, d / "b0_brain.nii.gz")
        save(x[..., bvals >= 50].mean(-1) * m, img, d / "dwi_brain.nii.gz")
        r = subprocess.run(["fast", "-S", "2", "-n", "3", "-o", str(d / "fast"),
                            str(d / "b0_brain.nii.gz"), str(d / "dwi_brain.nii.gz")],
                           capture_output=True, text=True)
        if r.returncode:
            sys.exit(f"FAST failed for {d}\n{r.stderr[-2000:]}")
        for g in d.glob("fast_*"):
            if not g.name.startswith("fast_pve_"):
                g.unlink()
        print(f"[{i}/{len(todo)}] {' '.join(d.parts[-3:])}", flush=True)


if __name__ == "__main__":
    main()
