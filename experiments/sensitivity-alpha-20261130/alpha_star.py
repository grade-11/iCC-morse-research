import csv
import hashlib
import sys
from pathlib import Path
import numpy as np

OUT_DIR = Path("experiments/sensitivity-alpha-20261130")
SHA_LOG_PATH = OUT_DIR / "sha256_verify.log"
ALPHA_STAR_PATH = OUT_DIR / "alpha_star.csv"

FAMILIES = [
    ("A", Path("experiments/stress-rectangle-20261128")),
    ("B", Path("experiments/stress-rectangle-decile-20261129")),
]
ALPHAS = [0.6, 0.7, 0.85, 0.95, 1.0, 1.1, 1.3]


def fmt17(x: float) -> str:
    return f"{x:.17g}"


def max_square_diameter(P: np.ndarray, K: int) -> float:
    """Duong kinh lon nhat cua 2K hinh vuong (8K diem dau tien trong file CSV)."""
    s_max = 0.0
    for k in range(K):
        for offset in (0, 4):
            sq = P[8 * k + offset : 8 * k + offset + 4]
            d_mat = np.linalg.norm(sq[:, None, :] - sq[None, :, :], axis=-1)
            d = float(d_mat.max())
            if d > s_max:
                s_max = d
    return s_max


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    sha_mismatches = []
    alpha_rows = []

    with SHA_LOG_PATH.open("w", encoding="utf-8") as sha_f:
        sha_f.write("family\tfilename\texpected_sha256\tactual_sha256\tstatus\n")

        for fam, src_dir in FAMILIES:
            manifest_path = src_dir / "manifest.csv"
            clouds_dir = src_dir / "clouds"
            if not manifest_path.exists():
                print(f"Khong tim thay {manifest_path}", file=sys.stderr)
                sys.exit(1)

            with manifest_path.open("r", newline="", encoding="utf-8") as f:
                m_rows = list(csv.DictReader(f))

            for row in m_rows:
                fn = row["filename"]
                expected = row["sha256"]
                csv_path = clouds_dir / fn
                if not csv_path.exists():
                    actual = "MISSING_FILE"
                    status = "MISSING"
                    sha_mismatches.append((fam, fn, status))
                else:
                    actual = hashlib.sha256(csv_path.read_bytes()).hexdigest()
                    status = "OK" if actual == expected else "MISMATCH"
                    if status != "OK":
                        sha_mismatches.append((fam, fn, status))
                sha_f.write(f"{fam}\t{fn}\t{expected}\t{actual}\t{status}\n")

                if status != "OK":
                    continue

                K = int(row["K"])
                c = float(row["c"])
                P = np.loadtxt(csv_path, delimiter=",", dtype=np.float64, ndmin=2)
                s = max_square_diameter(P, K)
                alpha_star = s / c

                near_tags = [
                    f"near_s_eq_ac:{a:g}"
                    for a in ALPHAS
                    if abs(s - a * c) < 1e-12
                ]

                alpha_rows.append({
                    "family": fam,
                    "filename": fn,
                    "h": row["h"],
                    "w": row["w"],
                    "w_over_h": row["w_over_h"],
                    "sigma": row["sigma"],
                    "K": K,
                    "applicable": row["applicable"],
                    "s": fmt17(s),
                    "c": fmt17(c),
                    "alpha_star": fmt17(alpha_star),
                    "near_boundary_note": ";".join(near_tags),
                })

        total_checked = len(alpha_rows) + len(sha_mismatches)
        sha_f.write(
            f"# SUMMARY total={total_checked} "
            f"ok={len(alpha_rows)} failed={len(sha_mismatches)}\n"
        )

    if sha_mismatches:
        print(f"LOI SHA256 ({len(sha_mismatches)} tep): {sha_mismatches[:5]}", file=sys.stderr)
        sys.exit(1)

    fieldnames = [
        "family", "filename", "h", "w", "w_over_h", "sigma", "K",
        "applicable", "s", "c", "alpha_star", "near_boundary_note",
    ]
    with ALPHA_STAR_PATH.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(alpha_rows)

    print(f"SHA256 OK: {len(alpha_rows)}/{total_checked} tep -> {SHA_LOG_PATH}")
    print(f"Da ghi {len(alpha_rows)} dong -> {ALPHA_STAR_PATH}")

    near_any = [r for r in alpha_rows if r["near_boundary_note"]]
    print(f"So dam co |s - alpha*c| < 1e-12: {len(near_any)}")
    for r in near_any[:10]:
        print(f"  [{r['family']}] {r['filename']} | {r['near_boundary_note']}")

    # In bang du doan (alpha >= alpha*) truoc khi chay iCC
    for fam in ("A", "B"):
        sub_all = [r for r in alpha_rows if r["family"] == fam]
        sub_app = [r for r in sub_all if r["applicable"] == "true"]
        sub_neg = [r for r in sub_all if r["applicable"] == "false"]
        print(f"\n=== DU DOAN TRUOC KHI CHAY iCC — PHAN {fam} (dem so dam co alpha >= alpha*) ===")
        print(f"{'alpha':>6} | {'Hop le (324)':>14} | {'Doi chung am (81)':>18} | {'Tong (405)':>12}")
        print("-" * 60)
        for a in ALPHAS:
            n_app = sum(1 for r in sub_app if a >= float(r["alpha_star"]))
            n_neg = sum(1 for r in sub_neg if a >= float(r["alpha_star"]))
            print(f"{a:6.2f} | {n_app:3d}/324 ({100*n_app/324:5.1f}%) | {n_neg:2d}/81 ({100*n_neg/81:5.1f}%)      | {n_app+n_neg:3d}/405")


if __name__ == "__main__":
    main()