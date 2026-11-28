import csv
import hashlib
import math
from pathlib import Path
import numpy as np

BASE_DIR = Path("experiments/stress-rectangle-20261128")
CLOUDS_DIR = BASE_DIR / "clouds"
MANIFEST_PATH = BASE_DIR / "manifest.csv"

H_VALUES = [0.1, 0.2, 0.3]
RATIO_VALUES = [1.5, 1.7, 2.0, 3.0, 5.0]
SIGMA_VALUES = [0.0, 0.005, 0.02]
K_VALUES = [1, 5, 20]
SEEDS_PER_CELL = 3
PV_CAP_SCALE = 0.85


def make_base_gadget(h: float, w: float) -> np.ndarray:
    """Tao 1 gadget (8 diem) dat tam tai goc toa do de khi xoay khong lech o luoi."""
    pts = np.array([
        [0.0, 0.0], [0.0, h], [-h, 0.0], [-h, h],
        [w, 0.0], [w, h], [w + h, 0.0], [w + h, h],
    ], dtype=np.float64)
    center = np.array([w / 2.0, h / 2.0], dtype=np.float64)
    return pts - center


def generate_cloud(h: float, w: float, sigma: float, K: int, rng: np.random.Generator) -> np.ndarray:
    base = make_base_gadget(h, w)
    # Ban kinh gadget < 0.6*(w + 2h); buoc luoi 7*(w + 2h) dam bao
    # khoang cach diem-diem giua 2 gadget khac nhau > 5.8*(w + 2h) > 5*(w + 2h).
    step = 7.0 * (w + 2.0 * h)
    grid_side = math.ceil(math.sqrt(K))
    cells = [(ix, iy) for ix in range(grid_side) for iy in range(grid_side)]
    chosen_idx = rng.permutation(len(cells))[:K]

    gadgets = []
    for idx in chosen_idx:
        ix, iy = cells[idx]
        theta = rng.uniform(0.0, 2.0 * math.pi)
        ct, st = math.cos(theta), math.sin(theta)
        rot = np.array([[ct, -st], [st, ct]], dtype=np.float64)
        offset = np.array([ix * step, iy * step], dtype=np.float64)
        gadgets.append(base @ rot.T + offset)

    P = np.vstack(gadgets)
    if sigma > 0.0:
        P = P + rng.normal(0.0, sigma, size=P.shape)
    return P


def inspect_noise_bounds(P: np.ndarray, K: int, c: float, applicable: bool) -> list[str]:
    """Kiem tra sau nhieu xem moc c co con nam trong khoang hieu luc cua tung gadget khong."""
    notes = []
    n_diam_viol = 0
    n_gap_viol = 0
    n_sq_alive = 0

    for k in range(K):
        A = P[8 * k : 8 * k + 4]
        B = P[8 * k + 4 : 8 * k + 8]
        dA = float(np.linalg.norm(A[:, None, :] - A[None, :, :], axis=-1).max())
        dB = float(np.linalg.norm(B[:, None, :] - B[None, :, :], axis=-1).max())
        gap = float(np.linalg.norm(A[:, None, :] - B[None, :, :], axis=-1).min())

        if max(dA, dB) >= c:
            n_sq_alive += 1
        if gap <= c:
            n_gap_viol += 1

        if applicable:
            # Ca hop le ky vong max(dA, dB) <= 0.85 * c
            if max(dA, dB) > PV_CAP_SCALE * c:
                n_diam_viol += 1
        else:
            # Ca doi chung am ky vong min(dA, dB) > 0.85 * c (bi loai boi duong kinh)
            if min(dA, dB) <= PV_CAP_SCALE * c:
                n_diam_viol += 1

    if n_sq_alive > 0:
        notes.append(f"sq_diam>=c:{n_sq_alive}/{K}")
    if n_gap_viol > 0:
        notes.append(f"gap<=c:{n_gap_viol}/{K}")
    if n_diam_viol > 0:
        tag = "diam_exceeds_cap" if applicable else "negctrl_diam_under_cap"
        notes.append(f"{tag}:{n_diam_viol}/{K}")
    return notes


def main() -> None:
    CLOUDS_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    case_idx = 0

    for h in H_VALUES:
        for ratio in RATIO_VALUES:
            w = round(h * ratio, 12)
            applicable = ratio > (math.sqrt(2.0) / PV_CAP_SCALE)
            if applicable:
                c_nominal = 0.5 * (h * math.sqrt(2.0) / PV_CAP_SCALE + w)
            else:
                c_nominal = 0.5 * (h * math.sqrt(2.0) + w)

            for sigma in SIGMA_VALUES:
                for K in K_VALUES:
                    for _ in range(SEEDS_PER_CELL):
                        case_idx += 1
                        seed = int(f"20261128{case_idx:04d}")
                        rng = np.random.default_rng(seed)

                        P = generate_cloud(h, w, sigma, K, rng)
                        dists = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
                        D = float(dists.max())
                        E = float(np.nextafter(D, np.inf))

                        c = float(c_nominal)
                        notes = []
                        if np.any(dists == c):
                            while np.any(dists == c):
                                c = float(np.nextafter(c, np.inf))
                            notes.append("c_nudged_nextafter")

                        if not (0.0 < c < E):
                            notes.append("c_out_of_0_E")

                        notes.extend(inspect_noise_bounds(P, K, c, applicable))

                        filename = f"case_{case_idx:04d}_h{h:g}_r{ratio:g}_s{sigma:g}_K{K}.csv"
                        csv_path = CLOUDS_DIR / filename
                        np.savetxt(csv_path, P, delimiter=",", fmt="%.17g")
                        sha256 = hashlib.sha256(csv_path.read_bytes()).hexdigest()

                        rows.append({
                            "filename": filename,
                            "h": repr(h),
                            "w": repr(w),
                            "w_over_h": repr(ratio),
                            "sigma": repr(sigma),
                            "K": K,
                            "n": len(P),
                            "D": repr(D),
                            "seed": seed,
                            "c": repr(c),
                            "E": repr(E),
                            "applicable": "true" if applicable else "false",
                            "sha256": sha256,
                            "note": ";".join(notes),
                        })

    fieldnames = [
        "filename", "h", "w", "w_over_h", "sigma", "K", "n", "D",
        "seed", "c", "E", "applicable", "sha256", "note",
    ]
    with MANIFEST_PATH.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    n_app = sum(1 for r in rows if r["applicable"] == "true")
    n_neg = len(rows) - n_app
    n_noted = sum(1 for r in rows if r["note"])
    print(f"Da sinh {len(rows)} dam diem ({n_app} applicable, {n_neg} doi chung am).")
    print(f"So ca co ghi chu nhieu/moc cat: {n_noted}.")
    print(f"Manifest: {MANIFEST_PATH}")


if __name__ == "__main__":
    main()