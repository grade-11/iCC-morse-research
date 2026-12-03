import csv
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from ripser import ripser

BASE_DIR = Path("experiments/stress-rectangle-decile-20261129")
CLOUDS_DIR = BASE_DIR / "clouds"
MANIFEST_PATH = BASE_DIR / "manifest.csv"
PAD_LOG_PATH = BASE_DIR / "pad_verify.log"

H_VALUES = [0.1, 0.2, 0.3]
RATIO_VALUES = [1.5, 1.7, 2.0, 3.0, 5.0]
SIGMA_VALUES = [0.0, 0.005, 0.02]
K_VALUES = [1, 5, 20]
SEEDS_PER_CELL = 3
PV_CAP_SCALE = 0.85
B_MAX = 40


def fmt17(x: float) -> str:
    return f"{x:.17g}"


def make_base_gadget(h: float, w: float) -> np.ndarray:
    pts = np.array([
        [0.0, 0.0], [0.0, h], [-h, 0.0], [-h, h],
        [w, 0.0], [w, h], [w + h, 0.0], [w + h, h],
    ], dtype=np.float64)
    center = np.array([w / 2.0, h / 2.0], dtype=np.float64)
    return pts - center


def generate_gadgets_2d(h: float, w: float, sigma: float, K: int, rng: np.random.Generator) -> np.ndarray:
    base = make_base_gadget(h, w)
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


def helmert_5simplex(s_base: float) -> np.ndarray:
    """6 dinh cua 5-don hinh deu trong R^5 tam tai goc, canh dung bang s_base."""
    H = np.zeros((5, 6), dtype=np.float64)
    for r in range(1, 6):
        val = 1.0 / math.sqrt(r * (r + 1))
        H[r - 1, :r] = val
        H[r - 1, r] = -r * val
    return H.T * (s_base / math.sqrt(2.0))


def random_unit_vec(dim: int, rng: np.random.Generator) -> np.ndarray:
    while True:
        v = rng.normal(size=dim)
        nrm = float(np.linalg.norm(v))
        if nrm > 1e-12:
            return v / nrm


def make_padding_cluster(
    c_low: float,
    c_high: float,
    b: int,
    rng: np.random.Generator,
    x_offset: float,
    case_label: str,
) -> tuple[np.ndarray, dict]:
    """
    Cum dem hinh chop 6-don hinh trong R^6:
    - 1 dinh chop v0 tren truc thu 6;
    - 6 cum con B_1..B_6, moi cum b diem thang hang tren doan ngan dat quanh 5-don hinh deu.
    """
    delta = c_high - c_low
    if delta <= 0.0:
        raise RuntimeError(f"[{case_label}] Khe muc tieu rong: c_low={c_low}, c_high={c_high}")

    r_apex = c_low + 0.35 * delta
    s_base = c_low + 0.65 * delta
    r5 = s_base * math.sqrt(5.0 / 12.0)
    if r_apex <= r5:
        raise RuntimeError(f"[{case_label}] Khong dung duoc hinh chop: r_apex={r_apex} <= R5={r5}")
    z6 = math.sqrt(r_apex * r_apex - r5 * r5)

    verts_5d = helmert_5simplex(s_base)
    delta_in = 0.06 * delta
    jitter_max = 0.01 * delta

    apex = np.array([0.0, 0.0, 0.0, 0.0, 0.0, z6], dtype=np.float64)
    subclusters = []
    for i in range(6):
        jitter = random_unit_vec(5, rng) * (rng.uniform(0.2, 1.0) * jitter_max)
        center_5d = verts_5d[i] + jitter
        if b == 1:
            pts_5d = center_5d[None, :]
        else:
            direction = random_unit_vec(5, rng)
            seg_len = rng.uniform(0.7, 1.0) * delta_in
            ts = np.linspace(-0.5, 0.5, b)
            if b > 2:
                step = 1.0 / (b - 1)
                ts[1:-1] = ts[1:-1] + rng.uniform(-0.25 * step, 0.25 * step, size=b - 2)
            pts_5d = center_5d[None, :] + (ts[:, None] * seg_len) * direction[None, :]

        sub_6d = np.zeros((b, 6), dtype=np.float64)
        sub_6d[:, :5] = pts_5d
        subclusters.append(sub_6d)

    # Dieu kien (a): kiem thu tu khoang cach bang so (ca float64 va float32)
    if b == 1:
        max_intra = 0.0
    else:
        intra_maxes = []
        for sub in subclusters:
            d_sub = np.linalg.norm(sub[:, None, :] - sub[None, :, :], axis=-1)
            intra_maxes.append(float(d_sub.max()))
        max_intra = max(intra_maxes)

    all_base = np.vstack(subclusters)
    apex_dists = np.linalg.norm(all_base - apex[None, :], axis=1)
    min_apex = float(apex_dists.min())
    max_apex = float(apex_dists.max())

    inter_mins = []
    inter_maxes = []
    for i in range(6):
        for j in range(i + 1, 6):
            d_ij = np.linalg.norm(subclusters[i][:, None, :] - subclusters[j][None, :, :], axis=-1)
            inter_mins.append(float(d_ij.min()))
            inter_maxes.append(float(d_ij.max()))
    min_inter = min(inter_mins)
    max_inter = max(inter_maxes)

    ok64 = (max_intra < min_apex) and (max_apex < min_inter)
    ok32 = (np.float32(max_intra) < np.float32(min_apex)) and (np.float32(max_apex) < np.float32(min_inter))
    if not (ok64 and ok32):
        raise RuntimeError(
            f"[{case_label}] TRUOT DIEU KIEN (a) voi b={b}: "
            f"max_intra={max_intra:.17g}, min_apex={min_apex:.17g}, "
            f"max_apex={max_apex:.17g}, min_inter={min_inter:.17g}"
        )

    pad_local = np.vstack([apex[None, :], all_base])
    pad_pts = pad_local.copy()
    pad_pts[:, 0] += x_offset

    stats = {
        "max_intra": max_intra,
        "min_apex": min_apex,
        "max_apex": max_apex,
        "min_inter": min_inter,
        "max_inter": max_inter,
    }
    return pad_pts, stats


def compute_decile_ladder(
    P: np.ndarray,
    c_low: float,
    c_high: float,
    applicable: bool,
) -> tuple[float, float, int, list[float], list[float], list[int]]:
    iu, ju = np.triu_indices(len(P), k=1)
    pair_dists = np.linalg.norm(P[iu] - P[ju], axis=1)
    pos_dists = np.unique(pair_dists[pair_dists > 0.0])
    M = len(pos_dists)
    diameter = float(pos_dists[-1])
    E = float(np.nextafter(diameter, np.inf))

    decile_breaks = [
        float(np.nextafter(pos_dists[math.ceil(k * M / 10) - 1], np.inf))
        for k in range(1, 10)
    ]

    ladder = []
    for v in (*decile_breaks, E):
        if not ladder or v > ladder[-1]:
            ladder.append(v)

    in_gap_ks = []
    for k, val in enumerate(decile_breaks, start=1):
        hit = (c_low <= val < c_high) if applicable else (c_low < val < c_high)
        if hit:
            in_gap_ks.append(k)

    return diameter, E, M, decile_breaks, ladder, in_gap_ks


def inspect_noise_bounds(P_gadget_2d: np.ndarray, K: int, c: float, applicable: bool) -> list[str]:
    notes = []
    n_diam_viol = 0
    n_gap_viol = 0
    n_sq_alive = 0

    for k in range(K):
        A = P_gadget_2d[8 * k : 8 * k + 4]
        B = P_gadget_2d[8 * k + 4 : 8 * k + 8]
        dA = float(np.linalg.norm(A[:, None, :] - A[None, :, :], axis=-1).max())
        dB = float(np.linalg.norm(B[:, None, :] - B[None, :, :], axis=-1).max())
        gap = float(np.linalg.norm(A[:, None, :] - B[None, :, :], axis=-1).min())

        if max(dA, dB) >= c:
            n_sq_alive += 1
        if gap <= c:
            n_gap_viol += 1
        if applicable:
            if max(dA, dB) > PV_CAP_SCALE * c:
                n_diam_viol += 1
        else:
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

    b_by_K = defaultdict(Counter)
    slot_by_K = defaultdict(Counter)
    no_gap_cases = []
    order_ok_count = 0
    ripser_ok_count = 0

    with PAD_LOG_PATH.open("w", encoding="utf-8") as log_f:
        log_f.write(
            "filename\tb\tm\tM_distinct\tmax_intra\tmin_apex\tmax_apex\tmin_inter\t"
            "order_ok\tpad_H1\tpad_H2\tripser_ok\tslot_index\tc_in_gap\n"
        )

        for h in H_VALUES:
            for ratio in RATIO_VALUES:
                w = round(h * ratio, 12)
                applicable = ratio > (math.sqrt(2.0) / PV_CAP_SCALE)
                c_low = (h * math.sqrt(2.0) / PV_CAP_SCALE) if applicable else (h * math.sqrt(2.0))
                c_high = w

                for sigma in SIGMA_VALUES:
                    for K in K_VALUES:
                        for _ in range(SEEDS_PER_CELL):
                            case_idx += 1
                            seed = int(f"20261129{case_idx:04d}")
                            filename = f"case_{case_idx:04d}_h{h:g}_r{ratio:g}_s{sigma:g}_K{K}.csv"

                            rng_g = np.random.default_rng(seed)
                            P_g2 = generate_gadgets_2d(h, w, sigma, K, rng_g)
                            g_dists = np.linalg.norm(P_g2[:, None, :] - P_g2[None, :, :], axis=-1)
                            D_gadget = float(g_dists.max())
                            max_x = float(P_g2[:, 0].max())
                            x_offset = max_x + max(5.0, 5.0 * D_gadget) + c_high

                            P_g6 = np.zeros((len(P_g2), 6), dtype=np.float64)
                            P_g6[:, :2] = P_g2

                            chosen = None
                            for b in range(1, B_MAX + 1):
                                rng_p = np.random.default_rng([seed, b])
                                pad_pts, pad_stats = make_padding_cluster(
                                    c_low, c_high, b, rng_p, x_offset, filename
                                )
                                P_full = np.vstack([P_g6, pad_pts])
                                diameter, E, M, decile_breaks, ladder, in_gap_ks = compute_decile_ladder(
                                    P_full, c_low, c_high, applicable
                                )
                                chosen = (b, pad_pts, pad_stats, P_full, diameter, E, M, decile_breaks, ladder, in_gap_ks)
                                if in_gap_ks:
                                    break

                            b, pad_pts, pad_stats, P_full, diameter, E, M, decile_breaks, ladder, in_gap_ks = chosen
                            m = len(pad_pts)
                            order_ok_count += 1

                            # Dieu kien (b): kiem Ripser maxdim=2 tren rieng cum dem
                            dgms_pad = ripser(pad_pts, maxdim=2)["dgms"]
                            n_pad_h1 = len(dgms_pad[1])
                            n_pad_h2 = len(dgms_pad[2])
                            ripser_ok = (n_pad_h1 == 0) and (n_pad_h2 == 0)

                            if in_gap_ks:
                                slot_idx = in_gap_ks[0]
                                c_val = decile_breaks[slot_idx - 1]
                                c_str = fmt17(c_val)
                                slot_str = str(slot_idx)
                            else:
                                slot_idx = None
                                c_val = 0.5 * (c_low + c_high)
                                c_str = ""
                                slot_str = ""
                                no_gap_cases.append(filename)

                            log_f.write(
                                f"{filename}\t{b}\t{m}\t{M}\t"
                                f"{pad_stats['max_intra']:.17g}\t{pad_stats['min_apex']:.17g}\t"
                                f"{pad_stats['max_apex']:.17g}\t{pad_stats['min_inter']:.17g}\t"
                                f"True\t{n_pad_h1}\t{n_pad_h2}\t{ripser_ok}\t{slot_str}\t{c_str}\n"
                            )
                            log_f.flush()

                            if not ripser_ok:
                                raise RuntimeError(
                                    f"[{filename}] TRUOT DIEU KIEN (b): Ripser cum dem co "
                                    f"H1={n_pad_h1}, H2={n_pad_h2} (b={b}, m={m})"
                                )
                            ripser_ok_count += 1

                            notes = []
                            if not in_gap_ks:
                                notes.append("no_break_in_gap")
                            elif len(in_gap_ks) > 1:
                                notes.append("multi_in_gap:" + ",".join(map(str, in_gap_ks)))
                            notes.extend(inspect_noise_bounds(P_g2, K, c_val, applicable))

                            csv_path = CLOUDS_DIR / filename
                            np.savetxt(csv_path, P_full, delimiter=",", fmt="%.17g")
                            sha256 = hashlib.sha256(csv_path.read_bytes()).hexdigest()

                            ladder_str = ";".join(fmt17(v) for v in ladder)
                            tag_status = f"IN_GAP(k={slot_str}, c={c_str})" if in_gap_ks else "NO_GAP"
                            print(
                                f"[{case_idx:03d}/405] {filename} | b={b:2d} m={m:2d} n={len(P_full):3d} "
                                f"| {tag_status} | ladder=[{ladder_str}]"
                            )

                            b_by_K[K][b] += 1
                            slot_by_K[K][slot_str if slot_str else "NONE"] += 1

                            rows.append({
                                "filename": filename,
                                "h": repr(h),
                                "w": repr(w),
                                "w_over_h": repr(ratio),
                                "sigma": repr(sigma),
                                "K": K,
                                "b": b,
                                "m": m,
                                "n": len(P_full),
                                "D": 6,
                                "diameter": fmt17(diameter),
                                "seed": seed,
                                "c": c_str,
                                "slot_index": slot_str,
                                "E": fmt17(E),
                                "ladder": ladder_str,
                                "applicable": "true" if applicable else "false",
                                "sha256": sha256,
                                "note": ";".join(notes),
                            })

    fieldnames = [
        "filename", "h", "w", "w_over_h", "sigma", "K",
        "b", "m", "n", "D", "diameter", "seed",
        "c", "slot_index", "E", "ladder",
        "applicable", "sha256", "note",
    ]
    with MANIFEST_PATH.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    n_app = sum(1 for r in rows if r["applicable"] == "true")
    n_neg = len(rows) - n_app
    print("\n" + "=" * 72)
    print("TONG HOP CONG (d) TRUOC KHI CHAY iCC")
    print("=" * 72)
    print(f"Tong so dam da sinh          : {len(rows)} ({n_app} applicable, {n_neg} doi chung am)")
    print(f"Dieu kien (a) thu tu khoang  : {order_ok_count}/{len(rows)} PASS")
    print(f"Dieu kien (b) Ripser cum dem : {ripser_ok_count}/{len(rows)} PASS (0 H1, 0 H2)")
    print(f"Dieu kien (c) moc trong khe  : {len(rows) - len(no_gap_cases)}/{len(rows)} (khong co moc: {len(no_gap_cases)})")
    if no_gap_cases:
        print("  Cac dam khong co moc trong khe:", no_gap_cases)
    print("\nPhan bo (b -> so dam) va (slot_index -> so dam) theo K:")
    for K in K_VALUES:
        b_str = ", ".join(f"b={b}(m={6*b+1}): {cnt}" for b, cnt in sorted(b_by_K[K].items()))
        k_str = ", ".join(f"k={k}: {cnt}" for k, cnt in sorted(slot_by_K[K].items()))
        print(f"  K={K:2d} | {b_str} || {k_str}")
    print(f"\nManifest : {MANIFEST_PATH}")
    print(f"Pad log  : {PAD_LOG_PATH}")


if __name__ == "__main__":
    main()