"""
Local errors under b-matrix perturbations (second revision, Reviewer 2, point 3).

revision_simulations.py, section C, reports the mean bias of each estimator
when the signal is generated with a b-matrix that differs from the nominal
one. A mean can hide local errors of opposite sign, and two of its
perturbation models cannot change FA by construction. This script repeats
section C with the same seeds, so the mean biases are the same numbers, and
adds for every cell the mean absolute error (MAE) and root-mean-square error
(RMSE) of FA and MD over voxels and the angular error of the principal
eigenvector. It also adds two perturbation models that change the shape of
the b-matrix.

Every perturbation is drawn once per voxel and then held fixed: it is the
same for the noise-free and the noisy fit of that voxel. Voxels are fitted
independently and draws are independent between voxels, so the simulations
sample magnitudes of error and not a measured spatial field.

  scale uniform +/-2%, +/-5%   b_i -> (1 + e) b_i, one scalar e per voxel,
                               shared by every volume of the voxel
  scale +5%, -5% everywhere    the same scalar in every voxel
  direction tilt SD 1, 3 deg   one rotation per voxel, applied to every
                               gradient direction of the voxel
  linear map SD 2%, 5%         g_i -> (I + L) g_i, one 3 x 3 matrix L per
                               voxel with independent N(0, SD) entries,
                               shared by every volume; this is the form of a
                               gradient-coil non-linearity and changes the
                               b-value and direction of each volume differently
  per measurement              every volume of every voxel has its own scale
    2% + 1 deg, 5% + 3 deg     error (uniform) and its own tilt (normal)

Usage:
    python scripts/bmatrix_simulations.py

Output:
    bmatrix_simulations.txt
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import tensor_estimators as te  # noqa: E402
import revision_simulations as rs  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
N, S0, ARMS, LABEL = rs.N, rs.S0, rs.ARMS, rs.LABEL


def signal(b, g, ev, dirs):
    """exp(-b g^T D g) for per-voxel, per-volume b (n, m) and g (n, m, 3); g need not be unit."""
    proj2 = np.einsum("nij,nj->ni", g, dirs) ** 2
    norm2 = (g ** 2).sum(-1)
    return np.exp(-b * (ev[1] * norm2 + (ev[0] - ev[1]) * proj2))


def linear_map(bvals, bvecs, ev, dirs, sd, rng):
    n = dirs.shape[0]
    M = np.eye(3)[None] + rng.normal(0, sd, (n, 3, 3))
    g = np.einsum("nij,mj->nmi", M, bvecs)
    return signal(np.tile(bvals, (n, 1)), g, ev, dirs)


def per_measurement(bvals, bvecs, ev, dirs, scale, tilt, rng):
    n, m = dirs.shape[0], bvecs.shape[0]
    b = bvals[None, :] * (1 + rng.uniform(-scale, scale, (n, m)))
    g0 = np.tile(bvecs, (n, 1))
    ok = np.linalg.norm(g0, axis=1) > 0          # b = 0 volumes have no direction
    g = g0.copy()
    axis = rs.perpendicular(np.where(ok[:, None], g0, [1.0, 0, 0]), rng)
    ang = np.radians(rng.normal(0, tilt, n * m))
    g[ok] = rs.rotate(g0[ok], axis[ok], ang[ok])
    return signal(b, g.reshape(n, m, 3), ev, dirs)


def fit(X, y, arm):
    beta = te.fit(X, y, arm)
    fa, md = te.fa_md(te.eigenvalues(X, beta, arm))
    v1 = np.linalg.eigh(te.tensor(beta))[1][..., -1]
    return fa, md, v1


def stats(res, fa_true, dirs):
    fa, md, v1 = res
    dfa, dmd = fa - fa_true, md - 0.70
    ang = np.degrees(np.arccos(np.clip(np.abs((v1 * dirs).sum(1)), 0, 1)))
    return (dfa.mean(), np.abs(dfa).mean(), np.sqrt((dfa ** 2).mean()),
            dmd.mean(), np.abs(dmd).mean(), np.sqrt((dmd ** 2).mean()),
            ang.mean(), np.percentile(ang, 95))


def main():
    lines = []

    def w(s=""):
        print(s, flush=True)
        lines.append(s)

    w("b-matrix perturbations: local errors of FA, MD and the principal eigenvector")
    w(f"Signal generated with a perturbed b-matrix and fitted with the nominal one. {N:,} voxels per cell,")
    w("single fibre with random orientation, MD 0.70 um^2/ms. Bias, MAE and RMSE are over voxels, against the")
    w("true value (um^2/ms for MD). Angle: error of the principal eigenvector in degrees, mean and 95th percentile.")
    w("Diff MAE: mean absolute difference between the measured- and predicted-signal fits of the same voxel.")
    for subj in rs.PROTOCOLS:
        bvals, bvecs, X = rs.protocol(subj)
        for fa_true in (0.45, 0.71):
            ev = rs.evals_for(fa_true)
            w()
            w(f"  {subj}, true FA {fa_true:.2f}")
            w(f"  {'perturbation':<30}{'noise':<7}{'arm':<40}{'FA bias':>9}{'FA MAE':>9}{'FA RMSE':>9}"
              f"{'MD bias':>9}{'MD MAE':>9}{'MD RMSE':>9}{'angle':>8}{'ang p95':>9}{'dFA MAE':>9}{'dMD MAE':>9}")
            # same generator and order as revision_simulations.section_c, so its cells are reproduced
            rng = np.random.default_rng([3, int(100 * fa_true), subj == "stanford"])
            dirs = rs.random_directions(N, rng)
            models = [(name, (lambda s=s, t=t: rs.perturbed_signal(bvals, bvecs, ev, dirs, s, t, rng)))
                      for name, s, t in rs.perturbations(rng)]
            models += [
                ("linear map SD 2%", lambda: linear_map(bvals, bvecs, ev, dirs, 0.02, rng)),
                ("linear map SD 5%", lambda: linear_map(bvals, bvecs, ev, dirs, 0.05, rng)),
                ("per measurement 2% + 1 deg", lambda: per_measurement(bvals, bvecs, ev, dirs, 0.02, 1.0, rng)),
                ("per measurement 5% + 3 deg", lambda: per_measurement(bvals, bvecs, ev, dirs, 0.05, 3.0, rng)),
            ]
            for name, make in models:
                clean = S0 * make()
                for snr in (None, 20):
                    y = clean if snr is None else rs.rician(clean, S0 / snr, rng)
                    res = {arm: fit(X, y, arm) for arm in ARMS}
                    dfa = np.abs(res["measured"][0] - res["predicted"][0]).mean()
                    dmd = np.abs(res["measured"][1] - res["predicted"][1]).mean()
                    for arm in ARMS:
                        s = stats(res[arm], fa_true, dirs)
                        tail = f"{dfa:>9.4f}{dmd:>9.4f}" if arm == "measured" else ""
                        w(f"  {name if arm == ARMS[0] else '':<30}"
                          f"{('none' if snr is None else str(snr)) if arm == ARMS[0] else '':<7}{LABEL[arm]:<40}"
                          f"{s[0]:>+9.4f}{s[1]:>9.4f}{s[2]:>9.4f}{s[3]:>+9.4f}{s[4]:>9.4f}{s[5]:>9.4f}"
                          f"{s[6]:>8.2f}{s[7]:>9.2f}{tail}")
    out = ROOT / "bmatrix_simulations.txt"
    out.write_text("\n".join(lines) + "\n")
    print(f"\nwritten to {out}")


if __name__ == "__main__":
    main()
