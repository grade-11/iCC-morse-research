import argparse
import csv
import math
import re
import shlex
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from ripser import ripser

OUT_DIR = Path("experiments/sensitivity-alpha-20261130")
ALPHA_STAR_PATH = OUT_DIR / "alpha_star.csv"
REPRO_LOG_PATH = OUT_DIR / "repro_085.log"
RESULTS_PATH = OUT_DIR / "results_alpha.csv"

ALPHA_ORDER = [0.85, 0.6, 0.7, 0.95, 1.0, 1.1, 1.3]

FAMILY_SPECS = {
    "A": {
        "src_dir": Path("experiments/stress-rectangle-20261128"),
        "old_results": Path("experiments/stress-rectangle-20261128/results.csv"),
        "configs": [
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
        ],
    },
    "B": {
        "src_dir": Path("experiments/stress-rectangle-decile-20261129"),
        "old_results": Path("experiments/stress-rectangle-decile-20261129/results.csv"),
        "configs": [
            ("ma_goc", [], False),
            (
                "quotient_co_loc",
                [
                    "--live-guard", "--extend", "--absorb-pv",
                    "--shrink-risky", "--h1-risk", "selective-fast", "--fiber-full",
                ],
                True,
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
        ],
    },
}

RE_EPS = re.compile(r"\bepsilon=([^\s]+)")
RE_COMMITTED = re.compile(r"\bcommitted=(\d+)\b")
RE_RISKY = re.compile(r"\brisky_pairs=(\d+)\b")


def r32(x: float) -> float:
    return float("inf") if math.isinf(x) else float(np.float32(x))


def format_bars(bars: list[tuple[float, float]]) -> str:
    return ";".join(f"{b!r}:{d!r}" for b, d in sorted(bars))


def get_breaks(family: str, row: dict) -> list[str]:
    if family == "A":
        return [row["c"], row["E"]]
    return row["ladder"].split(";")


def parse_icc_stdout(stdout: str, slot_c: float) -> dict:
    lines = [ln.strip() for ln in stdout.splitlines() if ln.strip()]
    if not lines or not lines[-1].startswith("run time = "):
        raise RuntimeError("Dong cuoi stdout khong bat dau bang 'run time = '")

    windows = []
    n_committed_breaks = 0
    committed_total = 0
    committed_at_slot = 0
    risky_total = 0
    n_vetoes = 0

    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("[postcommit]"):
            m_eps = RE_EPS.search(ln)
            m_com = RE_COMMITTED.search(ln)
            eps_str = m_eps.group(1) if m_eps else ""
            com_val = int(m_com.group(1)) if m_com else 0
            if com_val > 0:
                n_committed_breaks += 1
                committed_total += com_val
                if eps_str and math.isclose(float(eps_str), slot_c, rel_tol=1e-12, abs_tol=1e-15):
                    committed_at_slot += com_val
        elif ln.startswith("[h1-risk] "):
            m_rsk = RE_RISKY.search(ln)
            if m_rsk:
                risky_total += int(m_rsk.group(1))
        elif ln.startswith("[birth-repair]") and "action=VETO" in ln:
            n_vetoes += 1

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

    return {
        "bars": bars,
        "n_committed_breaks": n_committed_breaks,
        "committed_total": committed_total,
        "committed_at_slot": committed_at_slot,
        "risky_pairs_total": risky_total,
        "n_vetoes": n_vetoes,
    }


def probe_gt1_alphas(family: str, sample_row: dict, clouds_dir: Path) -> list[float]:
    valid_alphas = []
    csv_path = clouds_dir / sample_row["filename"]
    breaks = get_breaks(family, sample_row)
    for alpha in ALPHA_ORDER:
        if alpha <= 1.0:
            valid_alphas.append(alpha)
            continue
        cmd = [
            "build/iCC", "--tool", "piecewise", "--threads", "1",
            "--pv-cap-scale", f"{alpha:g}", "--pv-min-separation", "0", "--max-dim", "2",
            "--file-name", str(csv_path),
            "--eps-breaks", *breaks,
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode == 0:
            print(f"[PROBE alpha={alpha:g}] ACCEPT (returncode=0)")
            valid_alphas.append(alpha)
        else:
            err_msg = (res.stderr or res.stdout).strip().replace("\n", " | ")
            print(f"[PROBE alpha={alpha:g}] REJECT (returncode={res.returncode}): {err_msg}")
    return valid_alphas


def verify_repro_085(family: str, rows_085: list[dict], old_results_path: Path) -> None:
    with old_results_path.open("r", newline="", encoding="utf-8") as f:
        old_map = {
            (r["filename"], r["config"]): (r["status"], str(r["n_missing"]), str(r["n_extra"]))
            for r in csv.DictReader(f)
        }

    diffs = []
    log_lines = []
    for r in rows_085:
        key = (r["filename"], r["config"])
        new_tup = (r["status"], str(r["n_missing"]), str(r["n_extra"]))
        old_tup = old_map.get(key)
        ok = old_tup == new_tup
        if not ok:
            diffs.append((key, old_tup, new_tup))
        log_lines.append(
            f"{family}\t{r['filename']}\t{r['config']}\t"
            f"old={old_tup}\tnew={new_tup}\t{'OK' if ok else 'DIFF'}\n"
        )

    kept_lines = []
    if REPRO_LOG_PATH.exists():
        with REPRO_LOG_PATH.open("r", encoding="utf-8") as f:
            kept_lines = [
                ln for ln in f
                if not ln.startswith("family\t")
                and not ln.startswith(f"{family}\t")
                and not ln.startswith(f"# SUMMARY family={family} ")
            ]

    with REPRO_LOG_PATH.open("w", encoding="utf-8") as f:
        f.write("family\tfilename\tconfig\told_tuple\tnew_tuple\tstatus\n")
        f.writelines(kept_lines)
        f.writelines(log_lines)
        f.write(
            f"# SUMMARY family={family} total={len(rows_085)} "
            f"ok={len(rows_085) - len(diffs)} failed={len(diffs)}\n"
        )

    if diffs:
        print(
            f"LOI TAI LAP alpha=0.85 (Phan {family}, {len(diffs)}/{len(rows_085)} lech): {diffs[:5]}",
            file=sys.stderr,
        )
        sys.exit(1)
    print(
        f"[REPRO alpha=0.85 Phan {family}] KHOP TUYET DOI "
        f"{len(rows_085)}/{len(rows_085)} -> {REPRO_LOG_PATH}"
    )


def build_note(manifest_note: str, near_note: str, alpha: float) -> str:
    parts = []
    if near_note:
        tag = f"near_s_eq_ac:{alpha:g}"
        for item in near_note.split(";"):
            if item == tag:
                parts.append(item)
    if manifest_note:
        parts.append(manifest_note)
    return ";".join(parts)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--family", choices=["A", "B"], default="A")
    args = parser.parse_args()
    family = args.family

    spec = FAMILY_SPECS[family]
    src_dir: Path = spec["src_dir"]
    clouds_dir = src_dir / "clouds"
    configs = spec["configs"]

    with (src_dir / "manifest.csv").open("r", newline="", encoding="utf-8") as f:
        manifest_rows = list(csv.DictReader(f))

    with ALPHA_STAR_PATH.open("r", newline="", encoding="utf-8") as f:
        astar_map = {
            r["filename"]: r
            for r in csv.DictReader(f)
            if r["family"] == family
        }

    if len(astar_map) != len(manifest_rows):
        print("alpha_star.csv khong khop manifest. Hay chay alpha_star.py truoc.", file=sys.stderr)
        sys.exit(1)

    active_alphas = probe_gt1_alphas(family, manifest_rows[0], clouds_dir)

    # Tinh tham chieu Ripser (D64) dung 1 lan cho moi dam diem
    print(f"Dang tinh tham chieu Ripser (D64) cho {len(manifest_rows)} dam (Phan {family})...")
    ripser_cache: dict[str, Counter] = {}
    for row in manifest_rows:
        fn = row["filename"]
        P = np.loadtxt(clouds_dir / fn, delimiter=",", dtype=np.float64, ndmin=2)
        D64 = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
        np.fill_diagonal(D64, 0.0)
        dgm = ripser(D64, distance_matrix=True, maxdim=1, thresh=float(row["E"]))["dgms"][1]
        ripser_cache[fn] = Counter((r32(b), r32(d)) for b, d in dgm)
    print("Hoan tat tham chieu Ripser (D64).")

    fieldnames = [
        "filename", "family", "alpha", "config", "status",
        "n_missing", "n_extra", "missing_bars",
        "n_committed_breaks", "committed_total", "committed_at_slot",
        "risky_pairs_total", "n_vetoes", "alpha_star", "note",
    ]

    preserved_rows = []
    if RESULTS_PATH.exists():
        with RESULTS_PATH.open("r", newline="", encoding="utf-8") as f:
            preserved_rows = [r for r in csv.DictReader(f) if r.get("family") != family]

    new_rows = []
    with RESULTS_PATH.open("w", newline="", encoding="utf-8") as out_f:
        writer = csv.DictWriter(out_f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(preserved_rows)
        out_f.flush()

        for alpha in active_alphas:
            alpha_str = f"{alpha:g}"
            alpha_rows = []
            summary = defaultdict(Counter)

            for row in manifest_rows:
                fn = row["filename"]
                csv_path = clouds_dir / fn
                breaks = get_breaks(family, row)
                slot_c = float(row["c"])
                applicable = row["applicable"]
                c_ripser = ripser_cache[fn]
                arow = astar_map[fn]
                note_str = build_note(row["note"], arow["near_boundary_note"], alpha)

                for cfg_name, flags, has_filter in configs:
                    cmd = [
                        "build/iCC", "--tool", "piecewise", "--threads", "1",
                        "--pv-cap-scale", alpha_str, "--pv-min-separation", "0", "--max-dim", "2",
                        "--file-name", str(csv_path), *flags,
                        "--eps-breaks", *breaks,
                    ]
                    res = subprocess.run(cmd, capture_output=True, text=True, check=False)

                    out_row = {
                        "filename": fn,
                        "family": family,
                        "alpha": alpha_str,
                        "config": cfg_name,
                        "status": "ERROR",
                        "n_missing": "",
                        "n_extra": "",
                        "missing_bars": "",
                        "n_committed_breaks": "",
                        "committed_total": "",
                        "committed_at_slot": "",
                        "risky_pairs_total": "",
                        "n_vetoes": "",
                        "alpha_star": arow["alpha_star"],
                        "note": note_str,
                    }
                    err_detail = ""
                    missing = []
                    extra = []

                    if res.returncode != 0:
                        err_detail = f"returncode={res.returncode}; stderr={res.stderr.strip()}"
                    else:
                        try:
                            parsed = parse_icc_stdout(res.stdout, slot_c)
                            c_pwph = Counter(parsed["bars"])
                            missing = list((c_ripser - c_pwph).elements())
                            extra = list((c_pwph - c_ripser).elements())
                            status = "PASS" if (not missing and not extra) else "MISMATCH"
                            out_row.update({
                                "status": status,
                                "n_missing": len(missing),
                                "n_extra": len(extra),
                                "missing_bars": format_bars(missing),
                                "n_committed_breaks": parsed["n_committed_breaks"],
                                "committed_total": parsed["committed_total"],
                                "committed_at_slot": parsed["committed_at_slot"],
                                "risky_pairs_total": parsed["risky_pairs_total"],
                                "n_vetoes": parsed["n_vetoes"],
                            })
                        except Exception as exc:
                            err_detail = str(exc)

                    writer.writerow(out_row)
                    out_f.flush()
                    alpha_rows.append(out_row)
                    new_rows.append(out_row)
                    summary[(applicable, cfg_name)][out_row["status"]] += 1

                    if out_row["status"] == "ERROR":
                        print(f"[ERROR] alpha={alpha_str} | {fn} | {cfg_name} | {err_detail}", file=sys.stderr)

                    if has_filter and alpha <= 1.0 and out_row["status"] != "PASS":
                        print("\n" + "=" * 72, file=sys.stderr)
                        print("PHAN VI DU CHO CAU HINH CO BO LOC KHI alpha <= 1 - DUNG NGAY!", file=sys.stderr)
                        print(f"Phan    : {family}", file=sys.stderr)
                        print(f"Alpha   : {alpha_str}", file=sys.stderr)
                        print(f"Tep CSV : {csv_path}", file=sys.stderr)
                        print(f"Cau hinh: {cfg_name}", file=sys.stderr)
                        print(f"Lenh    : {shlex.join(cmd)}", file=sys.stderr)
                        print(f"Status  : {out_row['status']} | {err_detail}", file=sys.stderr)
                        print(f"Missing : {missing}", file=sys.stderr)
                        print(f"Extra   : {extra}", file=sys.stderr)
                        print("=" * 72, file=sys.stderr)
                        sys.exit(2)

            print(f"\n=== XONG alpha={alpha_str} (Phan {family}) ===")
            for app_val, label in (("true", "Hop le (324)"), ("false", "Doi chung am (81)")):
                parts = []
                for cfg_name, _, _ in configs:
                    c = summary[(app_val, cfg_name)]
                    parts.append(f"{cfg_name}: PASS={c['PASS']} MM={c['MISMATCH']} ERR={c['ERROR']}")
                print(f"  {label:18s} | " + " | ".join(parts))

            if math.isclose(alpha, 0.85):
                verify_repro_085(family, alpha_rows, spec["old_results"])

    print(f"\nHoan tat Phan {family}: {len(new_rows)} dong moi -> {RESULTS_PATH}")


if __name__ == "__main__":
    main()