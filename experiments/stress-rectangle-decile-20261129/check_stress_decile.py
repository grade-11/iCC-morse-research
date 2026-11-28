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

BASE_DIR = Path("experiments/stress-rectangle-decile-20261129")
CLOUDS_DIR = BASE_DIR / "clouds"
MANIFEST_PATH = BASE_DIR / "manifest.csv"
SHA_LOG_PATH = BASE_DIR / "sha256_verify.log"
RIPSER_DIFF_LOG_PATH = BASE_DIR / "ripser_ref_diff.log"
RESULTS_PATH = BASE_DIR / "results.csv"

# (ten_cau_hinh, danh_sach_co, co_bo_loc_cap)
CONFIGS = [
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
]

RE_EPS = re.compile(r"\bepsilon=([^\s]+)")
RE_COMMITTED = re.compile(r"\bcommitted=(\d+)\b")
RE_REASON = re.compile(r"\breason=([^\s]+)")
RE_RISKY = re.compile(r"\brisky_pairs=(\d+)\b")


def r32(x: float) -> float:
    return float("inf") if math.isinf(x) else float(np.float32(x))


def ulp32_diff(a: float, b: float) -> str:
    if a == b:
        return "0"
    if math.isinf(a) or math.isinf(b):
        return "inf"
    fa = np.float32(a)
    fb = np.float32(b)
    if (fa < 0) != (fb < 0):
        return "sign"
    return str(abs(int(fa.view(np.uint32)) - int(fb.view(np.uint32))))


def verify_all_sha256(manifest_rows: list[dict]) -> None:
    mismatches = []
    with SHA_LOG_PATH.open("w", encoding="utf-8") as lf:
        lf.write("filename\texpected_sha256\tactual_sha256\tstatus\n")
        for row in manifest_rows:
            fn = row["filename"]
            expected = row["sha256"]
            csv_path = CLOUDS_DIR / fn
            if not csv_path.exists():
                actual = "MISSING_FILE"
                status = "MISSING"
                mismatches.append((fn, status))
            else:
                actual = hashlib.sha256(csv_path.read_bytes()).hexdigest()
                status = "OK" if actual == expected else "MISMATCH"
                if status != "OK":
                    mismatches.append((fn, status))
            lf.write(f"{fn}\t{expected}\t{actual}\t{status}\n")
        lf.write(
            f"# SUMMARY total={len(manifest_rows)} "
            f"ok={len(manifest_rows) - len(mismatches)} "
            f"failed={len(mismatches)}\n"
        )
    if mismatches:
        print(
            f"LOI KIEM TRA SHA256 ({len(mismatches)} tep sai): {mismatches[:5]}",
            file=sys.stderr,
        )
        sys.exit(1)
    print(f"Kiem tra SHA256 truoc khi chay: {len(manifest_rows)}/{len(manifest_rows)} OK -> {SHA_LOG_PATH}")


def parse_icc_stdout(stdout: str, slot_c: float | None) -> dict:
    lines = [ln.strip() for ln in stdout.splitlines() if ln.strip()]
    if not lines or not lines[-1].startswith("run time = "):
        raise RuntimeError("Dong cuoi stdout khong bat dau bang 'run time = '")

    windows = []
    committed_eps = []
    committed_cnts = []
    committed_at_slot = 0
    risky_trace = []
    risky_total = 0
    n_vetoes = 0
    rule_stop_eps = []

    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("[postcommit]"):
            m_eps = RE_EPS.search(ln)
            m_com = RE_COMMITTED.search(ln)
            m_rsn = RE_REASON.search(ln)
            eps_str = m_eps.group(1) if m_eps else ""
            com_val = int(m_com.group(1)) if m_com else 0
            rsn_str = m_rsn.group(1) if m_rsn else ""
            if com_val > 0:
                committed_eps.append(eps_str)
                committed_cnts.append(str(com_val))
                if slot_c is not None and eps_str:
                    if math.isclose(float(eps_str), slot_c, rel_tol=1e-12, abs_tol=1e-15):
                        committed_at_slot += com_val
            if rsn_str.startswith("rule-stop"):
                rule_stop_eps.append(f"{eps_str}:{rsn_str}")
        elif ln.startswith("[h1-risk] "):
            m_eps = RE_EPS.search(ln)
            m_rsk = RE_RISKY.search(ln)
            if m_rsk:
                rsk_val = int(m_rsk.group(1))
                risky_total += rsk_val
                if rsk_val > 0:
                    eps_str = m_eps.group(1) if m_eps else ""
                    risky_trace.append(f"{eps_str}:{rsk_val}")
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
        "n_windows": len(windows),
        "n_committed_breaks": len(committed_eps),
        "committed_total": sum(int(x) for x in committed_cnts),
        "committed_at_slot": committed_at_slot,
        "committed_epsilons": ";".join(committed_eps),
        "committed_counts": ";".join(committed_cnts),
        "risky_pairs_total": risky_total,
        "risky_pairs_trace": ";".join(risky_trace),
        "n_vetoes": n_vetoes,
        "rule_stop_eps": ";".join(rule_stop_eps),
    }


def format_bars(bars: list[tuple[float, float]]) -> str:
    return ";".join(f"{b!r}:{d!r}" for b, d in sorted(bars))


def compare_ripser_refs(c_d64: Counter, c_pc: Counter) -> tuple[str, int, int, str, str, str]:
    only_d64 = sorted((c_d64 - c_pc).elements())
    only_pc = sorted((c_pc - c_d64).elements())
    if not only_d64 and not only_pc:
        return "MATCH", 0, 0, "", "", ""
    ulp_summary = ""
    if len(only_d64) == len(only_pc):
        pairs_ulp = [
            f"(db={ulp32_diff(b1, b2)},dd={ulp32_diff(d1, d2)})"
            for (b1, d1), (b2, d2) in zip(only_d64, only_pc)
        ]
        ulp_summary = ";".join(pairs_ulp)
    else:
        ulp_summary = "count_mismatch"
    return (
        "DIFF",
        len(only_d64),
        len(only_pc),
        ulp_summary,
        format_bars(only_d64),
        format_bars(only_pc),
    )


def main() -> None:
    if not MANIFEST_PATH.exists():
        print(f"Khong tim thay {MANIFEST_PATH}", file=sys.stderr)
        sys.exit(1)

    with MANIFEST_PATH.open("r", newline="", encoding="utf-8") as f:
        manifest_rows = list(csv.DictReader(f))

    # Buoc 1: kiem sha256 toan bo 405 tep va luu log truoc khi chay
    verify_all_sha256(manifest_rows)

    fieldnames = [
        "filename", "h", "w", "sigma", "K", "seed",
        "config", "status", "n_missing", "n_extra", "missing_bars",
        "n_windows", "n_committed_breaks", "committed_total", "committed_at_slot",
        "committed_epsilons", "committed_counts",
        "risky_pairs_total", "risky_pairs_trace", "n_vetoes", "rule_stop_eps",
    ]

    summary = defaultdict(Counter)
    breaks_hist = defaultdict(Counter)
    ripser_diff_cases = []
    total_clouds = len(manifest_rows)

    with (
        RESULTS_PATH.open("w", newline="", encoding="utf-8") as out_f,
        RIPSER_DIFF_LOG_PATH.open("w", encoding="utf-8") as diff_f,
    ):
        writer = csv.DictWriter(out_f, fieldnames=fieldnames)
        writer.writeheader()
        diff_f.write(
            "filename\tstatus\tn_only_d64\tn_only_pc\tulp32_delta\tonly_d64_bars\tonly_pc_bars\n"
        )

        for idx, row in enumerate(manifest_rows, start=1):
            fn = row["filename"]
            csv_path = CLOUDS_DIR / fn
            ladder = row["ladder"].split(";")
            E_val = float(row["E"])
            slot_c = float(row["c"]) if row["c"] else None
            applicable = row["applicable"]

            P = np.loadtxt(csv_path, delimiter=",", dtype=np.float64, ndmin=2)

            # Tham chieu chinh: ma tran khoang cach float64 truc tiep tu hieu toa do
            D64 = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
            np.fill_diagonal(D64, 0.0)
            dgm_d64 = ripser(D64, distance_matrix=True, maxdim=1, thresh=E_val)["dgms"][1]
            c_ripser = Counter((r32(b), r32(d)) for b, d in dgm_d64)

            # Doi chieu song song voi ripser(P)
            dgm_pc = ripser(P, maxdim=1, thresh=E_val)["dgms"][1]
            c_ripser_pc = Counter((r32(b), r32(d)) for b, d in dgm_pc)
            r_status, n_d64, n_pc, ulp_s, bars_d64, bars_pc = compare_ripser_refs(
                c_ripser, c_ripser_pc
            )
            diff_f.write(
                f"{fn}\t{r_status}\t{n_d64}\t{n_pc}\t{ulp_s}\t{bars_d64}\t{bars_pc}\n"
            )
            diff_f.flush()
            if r_status == "DIFF":
                ripser_diff_cases.append((fn, n_d64, n_pc, ulp_s))

            for cfg_name, flags, has_filter in CONFIGS:
                cmd = [
                    "build/iCC", "--tool", "piecewise", "--threads", "1",
                    "--pv-cap-scale", ".85", "--pv-min-separation", "0", "--max-dim", "2",
                    "--file-name", str(csv_path), *flags,
                    "--eps-breaks", *ladder,
                ]
                res = subprocess.run(cmd, capture_output=True, text=True, check=False)

                out_row = {
                    "filename": fn,
                    "h": row["h"],
                    "w": row["w"],
                    "sigma": row["sigma"],
                    "K": row["K"],
                    "seed": row["seed"],
                    "config": cfg_name,
                    "status": "ERROR",
                    "n_missing": "",
                    "n_extra": "",
                    "missing_bars": "",
                    "n_windows": "",
                    "n_committed_breaks": "",
                    "committed_total": "",
                    "committed_at_slot": "",
                    "committed_epsilons": "",
                    "committed_counts": "",
                    "risky_pairs_total": "",
                    "risky_pairs_trace": "",
                    "n_vetoes": "",
                    "rule_stop_eps": "",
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
                            "n_windows": parsed["n_windows"],
                            "n_committed_breaks": parsed["n_committed_breaks"],
                            "committed_total": parsed["committed_total"],
                            "committed_at_slot": parsed["committed_at_slot"],
                            "committed_epsilons": parsed["committed_epsilons"],
                            "committed_counts": parsed["committed_counts"],
                            "risky_pairs_total": parsed["risky_pairs_total"],
                            "risky_pairs_trace": parsed["risky_pairs_trace"],
                            "n_vetoes": parsed["n_vetoes"],
                            "rule_stop_eps": parsed["rule_stop_eps"],
                        })
                        breaks_hist[(applicable, cfg_name)][parsed["n_committed_breaks"]] += 1
                    except Exception as exc:
                        err_detail = str(exc)

                writer.writerow(out_row)
                out_f.flush()
                summary[(applicable, cfg_name)][out_row["status"]] += 1

                if out_row["status"] == "ERROR":
                    print(f"[ERROR] {fn} | {cfg_name} | {err_detail}", file=sys.stderr)

                if has_filter and out_row["status"] == "MISMATCH":
                    print("\n" + "=" * 72, file=sys.stderr)
                    print("PHAT HIEN PHAN VI DU CHO CAU HINH CO BO LOC (SO VOI D64) - DUNG NGAY!", file=sys.stderr)
                    print(f"Tep CSV : {csv_path}", file=sys.stderr)
                    print(f"Cau hinh: {cfg_name}", file=sys.stderr)
                    print(f"Lenh    : {shlex.join(cmd)}", file=sys.stderr)
                    print(f"Missing : {missing}", file=sys.stderr)
                    print(f"Extra   : {extra}", file=sys.stderr)
                    print("=" * 72, file=sys.stderr)
                    sys.exit(2)

            if idx % 25 == 0 or idx == total_clouds:
                print(f"Tien do: {idx}/{total_clouds} dam diem ({idx * len(CONFIGS)} luot)")

        diff_f.write(
            f"# SUMMARY total={total_clouds} "
            f"match={total_clouds - len(ripser_diff_cases)} "
            f"diff={len(ripser_diff_cases)}\n"
        )

    print("\n--- DOI CHIEU THAM CHIEU: ripser(D64) vs ripser(P) ---")
    print(
        f"Khop tuyet doi: {total_clouds - len(ripser_diff_cases)}/{total_clouds} | "
        f"Lech: {len(ripser_diff_cases)}/{total_clouds}"
    )
    for fn, n_d64, n_pc, ulp_s in ripser_diff_cases:
        print(f"  {fn} | only_d64={n_d64} only_pc={n_pc} | ulp32={ulp_s}")

    print("\n--- TONG HOP KET QUA (THANG MUOI PHAN VI, THAM CHIEU D64) ---")
    for applicable in ("true", "false"):
        label = "APPLICABLE (w/h > 1.664)" if applicable == "true" else "DOI CHUNG AM (w/h = 1.5)"
        print(f"\n[{label}]")
        for cfg_name, _, _ in CONFIGS:
            cnt = summary[(applicable, cfg_name)]
            bh = ", ".join(f"{k}:{v}" for k, v in sorted(breaks_hist[(applicable, cfg_name)].items()))
            print(
                f"  {cfg_name:18s} | PASS={cnt['PASS']:3d} | "
                f"MISMATCH={cnt['MISMATCH']:3d} | ERROR={cnt['ERROR']:3d} | "
                f"so_moc_commit={{{bh}}}"
            )
    print(f"\nKet qua   : {RESULTS_PATH}")
    print(f"SHA log   : {SHA_LOG_PATH}")
    print(f"Diff log  : {RIPSER_DIFF_LOG_PATH}")


if __name__ == "__main__":
    main()