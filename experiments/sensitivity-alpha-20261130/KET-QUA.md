# Kết quả thí nghiệm E5: Độ nhạy theo hệ số đường kính $\alpha$ (`--pv-cap-scale`)

- **Commit mã nguồn:** `3a39ba4c1` (`work/pwph-h2-birth-repair-20261102`), không chỉnh sửa C++.
- **Môi trường:** GitHub Codespace, `numpy==2.5.4`, `ripser==0.6.15`, `--threads 1`.
- **Dữ liệu đầu vào và quy mô (17.010 lượt chạy, `ERROR = 0`):**
  - **Phần A (thang hai mốc, đợt `stress-rectangle-20261128/`):** 405 đám điểm trong $\mathbb{R}^2$ (324 ca hợp lệ với $w/h \in \{1{,}7;\, 2;\, 3;\, 5\}$ và 81 ca đối chứng âm với $w/h = 1{,}5$) $\times 7$ mức $\alpha \in \{0{,}6;\, 0{,}7;\, 0{,}85;\, 0{,}95;\, 1{,}0;\, 1{,}1;\, 1{,}3\} \times 3$ cấu hình tất định (`ma_goc`, `quotient_bo_loc`, `quotient_co_loc`) = **8.505 lượt**.
  - **Phần B (thang mười phân vị, đợt `stress-rectangle-decile-20261129/`):** 405 đám điểm trong $\mathbb{R}^6$ (324 ca hợp lệ, 81 ca đối chứng âm) $\times 7$ mức $\alpha \times 3$ cấu hình (`ma_goc`, `quotient_co_loc`, `dieu_khien_co_loc`) = **8.505 lượt**.
- **Kiểm toàn vẹn và tái lập:**
  - `sha256_verify.log`: **810/810 `OK`** (405 Phần A + 405 Phần B).
  - `alpha_star.csv`: 810 dòng; **0/810 đám** thỏa $|s - \alpha c| < 10^{-12}$.
  - `repro_085.log`: hàng $\alpha = 0{,}85$ tái lập khớp tuyệt đối **2.430/2.430 lượt** (1.215 Phần A + 1.215 Phần B) về `(status, n_missing, n_extra)`.
- **Tham chiếu Ripser:** So khớp multiset từng bit `float32` với `ripser(D64, distance_matrix=True, maxdim=1, thresh=E)`.

---

## 1. Bảng chính (Phần A): Số đám sai (`MISMATCH`) theo $\alpha$ và cấu hình

### Khối 1: Các đám hợp lệ ($w/h \in \{1{,}7;\, 2;\, 3;\, 5\}$, $N = 324$)

| $\alpha$ | Dự đoán ($\alpha \ge \alpha^*$) | `ma_goc` | `quotient_bo_loc` | `quotient_co_loc` | Số khối nhận (`quotient_co_loc`) |
|---:|---:|---:|---:|---:|---:|
| 0,60 | 77/324 (23,8%) | 68/324 (21,0%) | 68/324 (21,0%) | **0/324 (0,0%)** | 1.434/5.616 (25,5%) |
| 0,70 | 147/324 (45,4%) | 137/324 (42,3%) | 137/324 (42,3%) | **0/324 (0,0%)** | 2.611/5.616 (46,5%) |
| 0,85 | 242/324 (74,7%) | 257/324 (79,3%) | 242/324 (74,7%) | **0/324 (0,0%)** | 4.391/5.616 (78,2%) |
| 0,95 | 292/324 (90,1%) | 284/324 (87,7%) | 261/324 (80,6%) | **0/324 (0,0%)** | 4.582/5.616 (81,6%) |
| 1,00 | 304/324 (93,8%) | 284/324 (87,7%) | 261/324 (80,6%) | **0/324 (0,0%)** | 4.594/5.616 (81,8%) |
| 1,10 | 315/324 (97,2%) | 286/324 (88,3%) | 263/324 (81,2%) | **0/324 (0,0%)** | 4.603/5.616 (82,0%) |
| 1,30 | 322/324 (99,4%) | 286/324 (88,3%) | 263/324 (81,2%) | **0/324 (0,0%)** | 4.604/5.616 (82,0%) |

### Khối 2: Các đám đối chứng âm ($w/h = 1{,}5$, $N = 81$)

| $\alpha$ | Dự đoán ($\alpha \ge \alpha^*$) | `ma_goc` | `quotient_bo_loc` | `quotient_co_loc` | Số khối nhận (`quotient_co_loc`) |
|---:|---:|---:|---:|---:|---:|
| 0,60 | 0/81 (0,0%) | 0/81 (0,0%) | 0/81 (0,0%) | **0/81 (0,0%)** | 0 |
| 0,70 | 0/81 (0,0%) | 0/81 (0,0%) | 0/81 (0,0%) | **0/81 (0,0%)** | 0 |
| 0,85 | 0/81 (0,0%) | 0/81 (0,0%) | 0/81 (0,0%) | **0/81 (0,0%)** | 0 |
| 0,95 | 0/81 (0,0%) | 5/81 (6,2%) | 0/81 (0,0%) | **0/81 (0,0%)** | 10 |
| 1,00 | 32/81 (39,5%) | 58/81 (71,6%) | 44/81 (54,3%) | **0/81 (0,0%)** | 719 |
| 1,10 | 59/81 (72,8%) | 67/81 (82,7%) | 49/81 (60,5%) | **0/81 (0,0%)** | 767 |
| 1,30 | 74/81 (91,4%) | 68/81 (84,0%) | 49/81 (60,5%) | **0/81 (0,0%)** | 768 |

---

## 2. Kiểm định Dự đoán 1: Đối chiếu `(status == MISMATCH)` với điều kiện `(\alpha >= \alpha^*)`

Với ngưỡng $\alpha^* = s/c$ trong đó $s = \max_{1 \le j \le 2K} \operatorname{diam}(\text{hình vuông}_j)$ là đường kính lớn nhất trong $2K$ hình vuông của đám:

| $\alpha$ | Nhóm | `ma_goc`: Khớp dự đoán | `ma_goc`: $\alpha \ge \alpha^*$ nhưng `PASS` | `ma_goc`: $\alpha < \alpha^*$ nhưng `MM` | `quotient_bo_loc`: Khớp dự đoán | `quotient_bo_loc`: $\alpha \ge \alpha^*$ nhưng `PASS` | `quotient_bo_loc`: $\alpha < \alpha^*$ nhưng `MM` |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0,60 | Hợp lệ | 309/324 (95,4%) | 12 | 3 | 309/324 (95,4%) | 12 | 3 |
| 0,60 | Đối chứng | 81/81 (100,0%) | 0 | 0 | 81/81 (100,0%) | 0 | 0 |
| 0,70 | Hợp lệ | 298/324 (92,0%) | 18 | 8 | 298/324 (92,0%) | 18 | 8 |
| 0,70 | Đối chứng | 81/81 (100,0%) | 0 | 0 | 81/81 (100,0%) | 0 | 0 |
| 0,85 | Hợp lệ | 263/324 (81,2%) | 23 | 38 | 278/324 (85,8%) | 23 | 23 |
| 0,85 | Đối chứng | 81/81 (100,0%) | 0 | 0 | 81/81 (100,0%) | 0 | 0 |
| 0,95 | Hợp lệ | 272/324 (84,0%) | 30 | 22 | 275/324 (84,9%) | 40 | 9 |
| 0,95 | Đối chứng | 76/81 (93,8%) | 0 | 5 | 81/81 (100,0%) | 0 | 0 |
| 1,00 | Hợp lệ | 280/324 (86,4%) | 32 | 12 | 269/324 (83,0%) | 49 | 6 |
| 1,00 | Đối chứng | 55/81 (67,9%) | 0 | 26 | 69/81 (85,2%) | 0 | 12 |
| 1,10 | Hợp lệ | 287/324 (88,6%) | 33 | 4 | 268/324 (82,7%) | 54 | 2 |
| 1,10 | Đối chứng | 65/81 (80,2%) | 4 | 12 | 71/81 (87,7%) | 10 | 0 |
| 1,30 | Hợp lệ | 288/324 (88,9%) | 36 | 0 | 265/324 (81,8%) | 59 | 0 |
| 1,30 | Đối chứng | 71/81 (87,7%) | 8 | 2 | 56/81 (69,1%) | 25 | 0 |

### Phân tích các trường hợp trái Dự đoán 1

Trên toàn bộ các đám không nhiễu ($\sigma = 0$), Dự đoán 1 đúng **100%** ở cả 7 mức $\alpha$. Toàn bộ 100% các trường hợp lệch khỏi quy tắc đơn giản $\alpha \ge \alpha^*$ đều xuất hiện khi có nhiễu ($\sigma > 0$) qua hai cơ chế ngược chiều nhau:

1. **$\alpha \ge \alpha^*$ nhưng `PASS` (tổng cộng 196/2.835 lượt ở `ma_goc` và 290/2.835 lượt ở `quotient_bo_loc`; 100% có $\sigma > 0$):**
   - **Không có khối nào được commit (`committed_total = 0`):** Chiếm `29/196` lượt ở `ma_goc` (nhiễu xóa vòng $H_1$ ngắn của hình vuông nên kernel không đề xuất khối) và `135/290` lượt ở `quotient_bo_loc` (bao gồm cả các ca bị `--live-guard` phủ quyết khi nhiễu kéo `gap <= c` tạo lớp $H_1$ sống qua $c$).
   - **Có commit (`committed_total > 0`) nhưng vẫn `PASS`:** Chiếm `167/196` lượt ở `ma_goc` và `155/290` lượt ở `quotient_bo_loc`. Phần lớn (`136` lượt ở mỗi cấu hình) có $w/h \in \{3;\, 5\}$: khi tỉ số $w/h$ lớn, tuổi thọ vòng hình chữ nhật $\sqrt{w^2 + h^2} - w \approx \frac{h}{2(w/h)}$ nhỏ hơn nhiễu khoảng cách $\sim \sqrt{2}\sigma$, khiến vòng chữ nhật bị xóa trực tiếp ngay trong Ripser hoặc đồ thị vắt chéo trở nên liên thông.
2. **$\alpha < \alpha^*$ nhưng `MISMATCH` (tổng cộng 132/2.835 lượt ở `ma_goc` và 63/2.835 lượt ở `quotient_bo_loc`; 100% có $K > 1$ và $\sigma > 0$):**
   - Vì $\alpha^* = s/c$ được định nghĩa theo đường kính **lớn nhất** $s$ trong cả $2K$ hình vuông, ở các đám nhiều gadget ($K \in \{5;\, 20\}$) có nhiễu, một số hình vuông phình to làm $\alpha^* > \alpha$, nhưng các cặp hình vuông khác trong cùng đám vẫn có đường kính nhiễu $\le \alpha c$ nên vẫn được nhận và tạo cặp vắt chéo không liên thông.
   - Ví dụ tại $\alpha = 0{,}85$: `case_0042_h0.1_r1.7_s0.005_K5.csv` ($\alpha^* = 0{,}939328$, `ma_goc` commit 3 khối, mất 1 thanh); `case_0070_h0.1_r2_s0.005_K20.csv` ($\alpha^* = 0{,}869313$, cả `ma_goc` và `quotient_bo_loc` đều commit 39/40 khối, mất 19 thanh); `case_0080_h0.1_r2_s0.02_K20.csv` ($\alpha^* = 1{,}066495$, commit 12 khối, mất 1 thanh). *(Danh sách đầy đủ từng đám lưu trong `results_alpha.csv` và `alpha_star.csv`.)*

### Phân tích bổ sung theo từng gadget (làm sau khi có kết quả, không phải dự đoán đặt trước)

Ngưỡng $\alpha^*$ lấy theo hình vuông lớn nhất của cả đám nên quá thô khi $K > 1$. Xét từng gadget, một đám được dự đoán là `MISMATCH` khi có ít nhất một gadget thỏa cả ba điều kiện:

- (i) cả hai hình vuông có đường kính $\le \alpha c$;
- (ii) vòng $H_1$ của cả hai hình vuông đã chết trước $c$;
- (iii) gadget (8 điểm) có thanh $H_1$ sinh từ $c$ trở đi.

Riêng `quotient_bo_loc` cần thêm điều kiện của `--live-guard`: không có lớp $H_1$ nào của cả đám còn sống tại $c$.

Quy tắc này khớp đúng/sai **405/405 đám ở cả 7 mức $\alpha$**, cho cả `ma_goc` và `quotient_bo_loc`. Số thanh bị mất cũng khớp ở 402–404/405 đám mỗi mức. Script: `kiem_tra_gadget.py` (chỉ đọc dữ liệu, không chạy `iCC`).

---

## 3. Phân tích đối chứng âm ($w/h = 1{,}5$, $N = 81$) theo $\alpha$ (Dự đoán 2)

- **$\alpha \in \{0{,}6;\, 0{,}7;\, 0{,}85\}$:** Cả 3 cấu hình đạt **81/81 `PASS`** (`0` `MISMATCH`). Hai cấu hình có `--live-guard` giữ `committed_total = 0` trên toàn bộ 81 đám (`vetoes = 30` mỗi mức $\alpha$). Riêng `ma_goc` commit cục bộ ở 4 đám nhiễu tại $\alpha = 0{,}85$ nhưng không mất thanh nào.
- **$\alpha = 0{,}95$:** `quotient_bo_loc` và `quotient_co_loc` vẫn đạt **81/81 `PASS`** (chỉ commit ở 9/81 đám với tổng 10 khối, `risky_pairs = 0`). Tuy nhiên, **`ma_goc` bắt đầu sai ở 5/81 đám** (đều tại $\sigma = 0{,}02$, mất `1–2` thanh, tổng `7` thanh):
  - `case_0023_h0.1_r1.5_s0.02_K5.csv` ($\alpha^* = 1{,}349880$, `comm = 3`, `miss = 1`)
  - `case_0160_h0.2_r1.5_s0.02_K20.csv` ($\alpha^* = 1{,}182515$, `comm = 9`, `miss = 1`)
  - `case_0161_h0.2_r1.5_s0.02_K20.csv` ($\alpha^* = 1{,}138991$, `comm = 11`, `miss = 2`)
  - `case_0162_h0.2_r1.5_s0.02_K20.csv` ($\alpha^* = 1{,}246232$, `comm = 5`, `miss = 1`)
  - `case_0295_h0.3_r1.5_s0.02_K20.csv` ($\alpha^* = 1{,}147610$, `comm = 7`, `miss = 2`)
  - Nguyên nhân: nhiễu $\sigma = 0{,}02$ nén đường kính một số hình vuông xuống dưới $0{,}95c$ đồng thời kéo `gap <= c` và `sq_diam >= c`; `--live-guard` chặn được cả 5 đám này, còn `ma_goc` không có guard nên gộp và gây sai.
- **$\alpha = 1{,}0$:** Ngay khi chạm ngưỡng $\alpha = 1{,}0$, các hình vuông không nhiễu ($\alpha^* \approx 0{,}971 < 1$) vượt qua phép kiểm đường kính:
  - `ma_goc` sai **58/81 đám** (`71,6%`, mất từ `1` đến `20` thanh/đám, tổng **398 thanh**).
  - `quotient_bo_loc` sai **44/81 đám** (`54,3%`, mất từ `1` đến `20` thanh/đám, tổng **343 thanh**).
  - **`quotient_co_loc` đúng 81/81 đám (`0` `MISMATCH`):** Trong 49/81 đám có commit (tổng 719 khối), bộ lọc cặp phát hiện chính xác **343 `risky_pairs`** và bảo toàn toàn bộ barcode.
- **Kết luận cho Dự đoán 2:** Đúng như phân tích lý thuyết, trên bộ đối chứng âm $w/h = 1{,}5$, chính ngưỡng thực nghiệm $\alpha = 0{,}85$ (chứ không phải điều kiện lý thuyết $\alpha \le 1$) đã ngăn việc nhận khối từ đầu; khi nới lên $\alpha = 1{,}0$, việc bảo toàn tính đúng phụ thuộc hoàn toàn vào bộ lọc cặp.

---

## 4. Hành vi khi $\alpha > 1$ ($\alpha \in \{1{,}1;\, 1{,}3\}$)

- **Chấp nhận tham số và thực thi:** `build/iCC` chấp nhận cả `--pv-cap-scale 1.1` và `--pv-cap-scale 1.3` (`returncode = 0`, `ERROR = 0`).
- **Tăng số ca sai ở các cấu hình không có bộ lọc:** So với $\alpha = 1{,}0$, việc nới $\alpha$ lên `1,1` và `1,3` nhận thêm các hình vuông nhiễu có đường kính trong $(c;\, \alpha c]$, làm phát sinh thêm ca sai từ trạng thái `PASS`:
  - **`quotient_bo_loc`:** Có **7 đám** chuyển từ `PASS` (ở $\alpha = 1{,}0$) sang `MISMATCH` (ở cả $\alpha = 1{,}1$ và $1{,}3$, đều là các đám $K = 1$ có nhiễu):
    - Đối chứng âm (5 đám): `case_0010_h0.1_r1.5_s0.005_K1.csv` ($\alpha^* = 1{,}003448$), `case_0145_h0.2_r1.5_s0.005_K1.csv` ($\alpha^* = 1{,}023590$), `case_0147_h0.2_r1.5_s0.005_K1.csv` ($\alpha^* = 1{,}013668$), `case_0154_h0.2_r1.5_s0.02_K1.csv` ($\alpha^* = 1{,}032656$), `case_0282_h0.3_r1.5_s0.005_K1.csv` ($\alpha^* = 1{,}011157$).
    - Hợp lệ (2 đám): `case_0074_h0.1_r2_s0.02_K1.csv` ($\alpha^* = 1{,}034101$), `case_0181_h0.2_r1.7_s0.02_K1.csv` ($\alpha^* = 1{,}021276$).
  - **`ma_goc`:** Có **11 đám** chuyển từ `PASS` sang `MISMATCH` ở $\alpha = 1{,}1$ (gồm 7 đám trên cộng thêm 4 đám đối chứng âm $K = 5$: `case_0015_h0.1_r1.5_s0.005_K5.csv`, `case_0157_h0.2_r1.5_s0.02_K5.csv`, `case_0158_h0.2_r1.5_s0.02_K5.csv`, `case_0159_h0.2_r1.5_s0.02_K5.csv`), và thêm **1 đám** ở $\alpha = 1{,}3$ (`case_0025_h0.1_r1.5_s0.02_K20.csv`, $\alpha^* = 1{,}503471$).
- **Đối với `quotient_co_loc`:** vẫn đạt `405/405 PASS` ở $\alpha = 1{,}1$ và $1{,}3$, dù có nhận một số khối vi phạm điều kiện (D) ($\operatorname{diam}(B) > c$). Số khối nhận tăng từ `4.594` (hợp lệ) / `719` (đối chứng âm) tại $\alpha = 1{,}0$ lên `4.603` / `767` tại $\alpha = 1{,}1$ và `4.604` / `768` tại $\alpha = 1{,}3$ (`risky_pairs` tăng tương ứng lên `2.017` và `383`).
- **Vì sao vi phạm (D) không gây sai ở bộ ca này:** mỗi hình vuông chỉ có 4 điểm và vòng của nó đã chết trước $c$. Khi đó cả 4 cạnh và ít nhất một đường chéo đã có mặt. Nếu đường chéo còn lại dài hơn $c$, khối là hai tam giác chung một cạnh, nên vẫn co rút được.
- **Nguồn của các ca sai mới ở cấu hình không lọc:** hình vuông được nhận thêm tạo ra cặp khối có đồ thị vắt chéo không liên thông, tức vi phạm điều kiện (C), không phải do vi phạm (D).
- **Giới hạn:** bộ ca này không kiểm được điều kiện (D) có cần thiết hay không. Với $\alpha > 1$, định lý không áp dụng, nên kết quả `PASS` ở đây không suy rộng được cho đám điểm khác.

---

## 5. Phần B: Thang mười phân vị (`stress-rectangle-decile-20261129/`, 8.505 lượt)

### 5.1. Tỉ lệ `MISMATCH` theo $\alpha$ và cấu hình

| $\alpha$ | Hợp lệ ($N = 324$): `ma_goc` | Hợp lệ: `quotient_co_loc` | Hợp lệ: `dieu_khien_co_loc` | Đối chứng âm ($N = 81$): `ma_goc` | Đối chứng âm: `quotient_co_loc` | Đối chứng âm: `dieu_khien_co_loc` |
|---:|---:|---:|---:|---:|---:|---:|
| 0,60 | 133/324 (41,0%) | **0/324 (0,0%)** | **0/324 (0,0%)** | 0/81 (0,0%) | **0/81 (0,0%)** | **0/81 (0,0%)** |
| 0,70 | 139/324 (42,9%) | **0/324 (0,0%)** | **0/324 (0,0%)** | 0/81 (0,0%) | **0/81 (0,0%)** | **0/81 (0,0%)** |
| 0,85 | 258/324 (79,6%) | **0/324 (0,0%)** | **0/324 (0,0%)** | 0/81 (0,0%) | **0/81 (0,0%)** | **0/81 (0,0%)** |
| 0,95 | 286/324 (88,3%) | **0/324 (0,0%)** | **0/324 (0,0%)** | 5/81 (6,2%) | **0/81 (0,0%)** | **0/81 (0,0%)** |
| 1,00 | 287/324 (88,6%) | **0/324 (0,0%)** | **0/324 (0,0%)** | 64/81 (79,0%) | **0/81 (0,0%)** | **0/81 (0,0%)** |
| 1,10 | 291/324 (89,8%) | **0/324 (0,0%)** | **0/324 (0,0%)** | 72/81 (88,9%) | **0/81 (0,0%)** | **0/81 (0,0%)** |
| 1,30 | 294/324 (90,7%) | **0/324 (0,0%)** | **0/324 (0,0%)** | 75/81 (92,6%) | **0/81 (0,0%)** | **0/81 (0,0%)** |

*(Lưu ý: ở $\alpha = 0{,}6$ và $0{,}7$, `ma_goc` sai do commit tại các mốc nằm **trong khe**, không phải ở các mốc phía sau khe. Tại $\alpha = 0{,}7$, cả 139/139 ca sai đều có commit tại mốc khe $c$. Tại $\alpha = 0{,}6$, 125/133 ca có commit tại $c$; 8 ca còn lại ($w/h = 3$, $\sigma = 0$, $K = 1$) bị từ chối tại $c$ nhưng được nhận ở một mốc phân vị khác, lớn hơn $c$ và vẫn nhỏ hơn $w$. Mọi ca sai ở hai mức này đều có $w/h \in \{3;\, 5\}$: khe đủ rộng để có mốc thỏa $\operatorname{diam} \le \alpha \varepsilon_k$ trước khi vòng chữ nhật sinh ra. Cả hai cấu hình có bộ lọc đều đạt **405/405 `PASS`** ở mọi mức $\alpha$.)*

### 5.2. Trung bình số mốc commit của bộ điều khiển (`dieu_khien_co_loc`) và `quotient_co_loc` theo $(\alpha,\, K)$

#### Nhóm hợp lệ ($N = 324$, 108 đám mỗi mức $K$)

| $\alpha$ | $K = 1$ (`q` vs `dk`) | $K = 5$ (`q` vs `dk`) | $K = 20$ (`q` vs `dk`) | Toàn bộ 324 (`q` vs `dk`) | Số ca `dk < q` | Số ca commit tại khe (`q` / `dk`) |
|---:|---:|---:|---:|---:|---:|---:|
| 0,60 | 1,43 vs **1,42** | 2,06 vs **1,80** | 4,33 vs **2,29** | 2,61 vs **1,83** | 123/324 (38,0%) | 148 / 148 |
| 0,70 | 1,42 vs **1,41** | 2,10 vs **1,84** | 4,26 vs **2,25** | 2,59 vs **1,83** | 126/324 (38,9%) | 166 / 166 |
| 0,85 | 1,76 vs **1,72** | 2,41 vs **2,20** | 4,06 vs **2,11** | 2,74 vs **2,01** | 131/324 (40,4%) | 275 / 275 |
| 0,95 | 1,87 vs **1,83** | 2,41 vs **2,21** | 4,03 vs **2,14** | 2,77 vs **2,06** | 129/324 (39,8%) | 281 / 281 |
| 1,00 | 2,32 vs **2,31** | 2,41 vs **2,20** | 3,97 vs **2,14** | 2,90 vs **2,22** | 126/324 (38,9%) | 279 / 279 |
| 1,10 | 1,88 vs **1,88** | 2,41 vs **2,29** | 3,88 vs **2,15** | 2,72 vs **2,10** | 119/324 (36,7%) | 231 / 231 |
| 1,30 | 1,83 vs **1,83** | 2,40 vs **2,27** | 3,85 vs **2,13** | 2,69 vs **2,08** | 120/324 (37,0%) | 224 / 224 |

#### Nhóm đối chứng âm ($w/h = 1{,}5$, $N = 81$, 27 đám mỗi mức $K$)

| $\alpha$ | $K = 1$ (`q` vs `dk`) | $K = 5$ (`q` vs `dk`) | $K = 20$ (`q` vs `dk`) | Toàn bộ 81 (`q` vs `dk`) | Số ca `dk < q` | Số ca commit tại khe (`q` / `dk`) |
|---:|---:|---:|---:|---:|---:|---:|
| 0,60 | 1,07 vs **1,07** | 1,78 vs **1,41** | 4,44 vs **2,33** | 2,43 vs **1,60** | 33/81 (40,7%) | 0 / 0 |
| 0,70 | 0,96 vs **0,96** | 1,78 vs **1,41** | 4,26 vs **2,41** | 2,33 vs **1,59** | 33/81 (40,7%) | 0 / 0 |
| 0,85 | 0,96 vs **0,96** | 1,74 vs **1,48** | 3,96 vs **2,11** | 2,22 vs **1,52** | 33/81 (40,7%) | 0 / 0 |
| 0,95 | 1,11 vs **1,11** | 2,00 vs **1,74** | 3,81 vs **2,19** | 2,31 vs **1,68** | 33/81 (40,7%) | 13 / 13 |
| 1,00 | 2,00 vs **2,00** | 2,26 vs **1,89** | 3,85 vs **2,11** | 2,70 vs **2,00** | 36/81 (44,4%) | 47 / 47 |
| 1,10 | 1,85 vs **1,85** | 2,30 vs **2,07** | 3,78 vs **2,11** | 2,64 vs **2,01** | 33/81 (40,7%) | 47 / 47 |
| 1,30 | 1,85 vs **1,85** | 2,30 vs **2,04** | 3,70 vs **2,19** | 2,62 vs **2,02** | 33/81 (40,7%) | 47 / 47 |

### Nhận xét chính từ Phần B

1. **Độ ổn định của bộ điều khiển theo $\alpha$:** Trên toàn bộ 2.835 cặp so sánh của Phần B, bộ điều khiển không bao giờ commit nhiều mốc hơn quotient mọi mốc (`dk > q = 0`) và giữ trung bình số mốc commit ổn định quanh **$1{,}83\text{–}2{,}22$** (nhóm hợp lệ) và **$1{,}52\text{–}2{,}02$** (đối chứng âm). Tại $K = 20$, trong khi `quotient_co_loc` commit trung bình $3{,}85\text{–}4{,}33$ mốc (tăng khi $\alpha$ nhỏ do các khối bị chia lẻ qua nhiều mốc hơn), bộ điều khiển vẫn cắt gọn ổn định về **$2{,}11\text{–}2{,}29$** mốc (`dk < q` ở 101–107/108 đám).
2. **Tính nhất quán tại mốc khe (`committed_at_slot > 0`):** Tại mọi giá trị $\alpha$, số ca commit ở mốc khe của bộ điều khiển trùng khớp 100% với `quotient_co_loc` (và cũng chỉ bắt đầu vượt qua `--live-guard` trên nhóm đối chứng âm từ $\alpha = 0{,}95$ với `13/81` đám và $\alpha \ge 1{,}0$ với `47/81` đám). Tại $K = 1$ và $\alpha \in \{1{,}1;\, 1{,}3\}$, tỉ lệ commit tại khe giảm từ `94/108` ($\alpha = 1{,}0$) xuống `46/108` và `39/108` vì hệ số $\alpha > 1$ cho phép nhận hình vuông sớm ngay tại mốc phân vị đầu tiên trước khe.

---

## 6. Tóm tắt cho bài báo

1. Trên toàn bộ **17.010 lượt chạy** (8.505 thang hai mốc và 8.505 thang mười phân vị) qua 7 mức $\alpha \in \{0{,}6;\, 0{,}7;\, 0{,}85;\, 0{,}95;\, 1{,}0;\, 1{,}1;\, 1{,}3\}$, các cấu hình có bộ lọc cặp không có sai lệch nào. Với $\alpha \le 1$, kết quả này phù hợp với định lý. Các cấu hình này cũng đúng ở $\alpha = 1{,}1$ và $1{,}3$, nên số liệu không xác định được ngưỡng $\alpha = 1$; ngưỡng đó đến từ lý thuyết.
2. Giảm $\alpha$ không thay thế được bộ lọc cặp (không lọc vẫn sai 68/324 đám hợp lệ ở Phần A tại $\alpha = 0{,}6$) và làm giảm mạnh tỉ lệ khối được nhận: trên nhóm hợp lệ Phần A, tỉ lệ này giảm từ `81,8%` (`4.594/5.616`) tại $\alpha = 1{,}0$ và `78,2%` (`4.391/5.616`) tại $\alpha = 0{,}85$ xuống `46,5%` tại $\alpha = 0{,}7$ và `25,5%` tại $\alpha = 0{,}6$, đồng thời khiến quotient mọi mốc ở Phần B ($K = 20$) phải commit nhiều mốc hơn (`4,33` mốc tại $\alpha = 0{,}6$ so với `3,97` mốc tại $\alpha = 1{,}0$).
3. Giá trị mặc định $\alpha = 0{,}85$ không bắt buộc cho tính đúng đắn khi bật bộ lọc cặp. Ở các cấu hình có `--live-guard`, nó ngăn hoàn toàn việc gộp khối tại mốc khe trên nhóm đối chứng âm (`0/81` đám ở cả Phần A và Phần B tại $\alpha \le 0{,}85$, so với `49/81` và `47/81` đám tại $\alpha = 1{,}0$). Riêng `ma_goc` vẫn gộp tại mốc khe ở `4/81` đám mỗi phần tại $\alpha = 0{,}85$, nhưng không mất thanh nào.
4. Khi $\alpha > 1$, điều kiện (D) không còn được bảo đảm và định lý không áp dụng. Trong bộ ca này, các ca sai thêm ở cấu hình không lọc đến từ vi phạm điều kiện (C); không quan sát được ca sai nào do vi phạm (D).