import csv
import hashlib
import math
import re
import shlex
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from ripser import ripser

BASE_DIR = Path("experiments/stress-rectangle-20261128")
CLOUDS_DIR = BASE_DIR / "clouds"
MANIFEST_PATH = BASE_DIR / "manifest.csv"
RESULTS_PATH = BASE_DIR / "results.csv"

# (ten_cau_hinh, danh_sach_co, co_bo_loc_cap)
CONFIGS = [
    ("ma_goc", [], False),
    ("quotient_bo_loc", ["--live-guard", "--extend", "--absorb-pv"], False),
    (
        "quotient_co_loc",
        [
            "--live-guard", "--extend", "--absorb-pv",
            "--shrink-risky", "--h1-risk", "selective-fast", "--fiber-full",
        ],
        True,
    ),
    (
        "dieu_khien_bo_loc",
        ["--live-guard", "--extend", "--absorb-pv", "--extend-all", "--extend-rule"],
        False,
    ),
    (
        "dieu_khien_co_loc",
        [
            "--live-guard", "--extend", "--absorb-pv",
            "--shrink-risky", "--h1-risk", "selective-fast", "--fiber-full",
            "--extend-all", "--extend-rule",
        ],
        True,
    ),
]

RE_COMMITTED = re.compile(r"\bcommitted=(\d+)\b")
RE_RISKY_PAIRS = re.compile(r"\brisky_pairs=(\d+)\b")


def r32(x: float) -> float:
    return float("inf") if math.isinf(x) else float(np.float32(x))


def parse_icc_h1(stdout: str):
    lines = [ln.strip() for ln in stdout.splitlines() if ln.strip()]
    if not lines or not lines[-1].startswith("run time = "):
        raise RuntimeError("Dong cuoi stdout khong bat dau bang 'run time = '")

    windows = []
    committed_vals = []
    risky_vals = []

    i = 0
    while i < len(lines):
        ln = lines[i]
        if "[postcommit]" in ln:
            m = RE_COMMITTED.search(ln)
            if m:
                committed_vals.append(m.group(1))
        if "[h1-risk]" in ln:
            m = RE_RISKY_PAIRS.search(ln)
            if m:
                risky_vals.append(m.group(1))
        if ln == "window lower bound, window upper bound":
            if i + 2 >= len(lines):
                raise RuntimeError("Thieu dong bien cua so hoac dong tieu de")
            lo, hi = map(float, lines[i + 1].split(","))
            windows.append((lo, hi, []))
            i += 3
            continue
        if windows:
            parts = [p.strip() for p in ln.split(",")]
            if len(parts) == 3:
                try:
                    dim_code = int(parts[0])
                    b = float(parts[1])
                    d = float(parts[2])
                    if dim_code == 2:
                        windows[-1][2].append((b, d))
                except ValueError:
                    pass
        i += 1

    if not windows:
        raise RuntimeError("Khong tim thay cua so nao trong stdout")

    bars = []
    for idx, (lo, hi, rows) in enumerate(windows):
        is_last = idx == len(windows) - 1
        for b, d in rows:
            if d == -1.0:
                if is_last:
                    bars.append((r32(b), float("inf")))
            else:
                if not (lo <= d < hi):
                    raise ValueError(f"Thanh huu han d={d} nam ngoai [{lo}, {hi})")
                bars.append((r32(b), r32(d)))

    return bars, ";".join(committed_vals), ";".join(risky_vals)


def format_bars(bars: list[tuple[float, float]]) -> str:
    return ";".join(f"{b!r}:{d!r}" for b, d in sorted(bars))


def main() -> None:
    if not MANIFEST_PATH.exists():
        print(f"Khong tim thay {MANIFEST_PATH}", file=sys.stderr)
        sys.exit(1)

    with MANIFEST_PATH.open("r", newline="", encoding="utf-8") as f:
        manifest_rows = list(csv.DictReader(f))

    fieldnames = [
        "filename", "h", "w", "sigma", "K", "seed",
        "config", "status", "n_missing", "n_extra",
        "missing_bars", "committed", "risky_pairs",
    ]

    summary = defaultdict(Counter)  # key: (applicable, config) -> Counter(status)
    total_clouds = len(manifest_rows)

    with RESULTS_PATH.open("w", newline="", encoding="utf-8") as out_f:
        writer = csv.DictWriter(out_f, fieldnames=fieldnames)
        writer.writeheader()

        for idx, row in enumerate(manifest_rows, start=1):
            filename = row["filename"]
            csv_path = CLOUDS_DIR / filename
            actual_sha = hashlib.sha256(csv_path.read_bytes()).hexdigest()
            if actual_sha != row["sha256"]:
                raise RuntimeError(f"Sai sha256 cho tep {filename}")

            P = np.loadtxt(csv_path, delimiter=",", dtype=np.float64, ndmin=2)
            c_str = row["c"]
            E_str = row["E"]
            E_val = float(E_str)
            applicable = row["applicable"]

            ripser_dgm = ripser(P, maxdim=1, thresh=E_val)["dgms"][1]
            c_ripser = Counter((r32(b), r32(d)) for b, d in ripser_dgm)

            for cfg_name, flags, has_filter in CONFIGS:
                cmd = [
                    "build/iCC", "--tool", "piecewise", "--threads", "1",
                    "--pv-cap-scale", ".85", "--pv-min-separation", "0", "--max-dim", "2",
                    "--file-name", str(csv_path), *flags,
                    "--eps-breaks", c_str, E_str,
                ]
                res = subprocess.run(cmd, capture_output=True, text=True, check=False)

                status = "ERROR"
                n_missing = ""
                n_extra = ""
                missing_bars_str = ""
                committed_str = ""
                risky_str = ""
                err_detail = ""
                missing = []
                extra = []

                if res.returncode != 0:
                    err_detail = f"returncode={res.returncode}; stderr={res.stderr.strip()}"
                else:
                    try:
                        bars, committed_str, risky_str = parse_icc_h1(res.stdout)
                        c_pwph = Counter(bars)
                        missing = list((c_ripser - c_pwph).elements())
                        extra = list((c_pwph - c_ripser).elements())
                        n_missing = len(missing)
                        n_extra = len(extra)
                        missing_bars_str = format_bars(missing)
                        status = "PASS" if (n_missing == 0 and n_extra == 0) else "MISMATCH"
                    except Exception as exc:
                        err_detail = str(exc)

                writer.writerow({
                    "filename": filename,
                    "h": row["h"],
                    "w": row["w"],
                    "sigma": row["sigma"],
                    "K": row["K"],
                    "seed": row["seed"],
                    "config": cfg_name,
                    "status": status,
                    "n_missing": n_missing,
                    "n_extra": n_extra,
                    "missing_bars": missing_bars_str,
                    "committed": committed_str,
                    "risky_pairs": risky_str,
                })
                out_f.flush()
                summary[(applicable, cfg_name)][status] += 1

                if status == "ERROR":
                    print(
                        f"[ERROR] {filename} | {cfg_name} | {err_detail}",
                        file=sys.stderr,
                    )

                if has_filter and status == "MISMATCH":
                    print("\n" + "=" * 70, file=sys.stderr)
                    print("PHAT HIEN PHAN VI DU CHO CAU HINH CO BO LOC - DUNG NGAY!", file=sys.stderr)
                    print(f"Tep CSV : {csv_path}", file=sys.stderr)
                    print(f"Cau hinh: {cfg_name}", file=sys.stderr)
                    print(f"Lenh    : {shlex.join(cmd)}", file=sys.stderr)
                    print(f"Missing : {missing}", file=sys.stderr)
                    print(f"Extra   : {extra}", file=sys.stderr)
                    print("=" * 70, file=sys.stderr)
                    sys.exit(2)

            if idx % 25 == 0 or idx == total_clouds:
                print(f"Tien do: {idx}/{total_clouds} dam diem ({idx * len(CONFIGS)} luot)")

    print("\n--- TONG HOP KET QUA ---")
    for applicable in ("true", "false"):
        label = "APPLICABLE (w/h > 1.66)" if applicable == "true" else "DOI CHUNG AM (w/h = 1.5)"
        print(f"\n[{label}]")
        for cfg_name, _, _ in CONFIGS:
            cnt = summary[(applicable, cfg_name)]
            print(
                f"  {cfg_name:18s} | PASS={cnt['PASS']:3d} | "
                f"MISMATCH={cnt['MISMATCH']:3d} | ERROR={cnt['ERROR']:3d}"
            )
    print(f"\nDa ghi ket qua vao: {RESULTS_PATH}")


if __name__ == "__main__":
    main()