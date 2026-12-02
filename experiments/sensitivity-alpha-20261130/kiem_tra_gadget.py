"""Phan tich sau khi co ket qua (khong phai du doan dat truoc): quy tac theo tung gadget, Phan A.

Chay tu thu muc goc repo:  python experiments/sensitivity-alpha-20261130/kiem_tra_gadget.py
Chi doc du lieu, khong chay iCC. Can numpy va ripser.

Mot dam duoc du doan MISMATCH khi co it nhat mot gadget thoa ca ba dieu kien:
  (i)   ca hai hinh vuong co duong kinh <= alpha*c;
  (ii)  vong H1 cua ca hai hinh vuong da chet truoc c;
  (iii) gadget 8 diem co thanh H1 sinh tu c tro di.
Rieng quotient_bo_loc (co --live-guard): khong lop H1 nao cua ca dam con song tai c.
"""
import csv
from pathlib import Path
import numpy as np
from ripser import ripser

BASE = Path("experiments/sensitivity-alpha-20261130")
SRC = Path("experiments/stress-rectangle-20261128")


def h1(P):
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    np.fill_diagonal(D, 0.0)
    return ripser(D, distance_matrix=True, maxdim=1)["dgms"][1], float(D.max())


geo = {}
with (SRC / "manifest.csv").open(newline="", encoding="utf-8") as f:
    for m in csv.DictReader(f):
        P = np.loadtxt(SRC / "clouds" / m["filename"], delimiter=",", ndmin=2)
        c = float(m["c"])
        gadgets = []  # (duong kinh lon hon cua hai hinh vuong, so thanh sinh tu c) neu thoa (ii)
        for k in range(int(m["K"])):
            Q = P[8 * k:8 * k + 8]
            sq = [h1(Q[o:o + 4]) for o in (0, 4)]
            if all((b[:, 1] < c).any() for b, _ in sq):
                gadgets.append((max(d for _, d in sq), int((h1(Q)[0][:, 0] >= c).sum())))
        b = h1(P)[0]
        alive = bool(((b[:, 0] < c) & (b[:, 1] >= c)).any())
        geo[m["filename"]] = (c, gadgets, alive)

stat = {}
with (BASE / "results_alpha.csv").open(newline="", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["family"] != "A" or r["config"] == "quotient_co_loc":
            continue
        c, gadgets, alive = geo[r["filename"]]
        guard = r["config"] == "quotient_bo_loc"
        n = 0 if guard and alive else sum(x for d, x in gadgets if d <= float(r["alpha"]) * c)
        s = stat.setdefault((r["config"], float(r["alpha"])), [0, 0, 0])
        s[0] += (n > 0) == (r["status"] == "MISMATCH")
        s[1] += n == int(r["n_missing"])
        s[2] += 1

print("cau hinh          alpha  khop dung/sai  khop so thanh mat  tong")
for (cfg, a), (x, y, t) in sorted(stat.items()):
    print(f"{cfg:16s} {a:6.2f} {x:14d} {y:18d} {t:5d}")
