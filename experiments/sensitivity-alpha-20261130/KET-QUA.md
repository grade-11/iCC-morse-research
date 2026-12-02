# Kết quả thí nghiệm E5: Độ nhạy theo hệ số đường kính $\alpha$ (`--pv-cap-scale`)

- **Commit mã nguồn:** `3a39ba4c1` (`work/pwph-h2-birth-repair-20261102`), không chỉnh sửa C++.
- **Môi trường:** GitHub Codespace, `numpy==2.5.4`, `ripser==0.6.15`, `--threads 1`.
- **Dữ liệu đầu vào (Phần A):** 405 đám điểm từ đợt `stress-rectangle-20261128/` (324 ca hợp lệ với $w/h \in \{1{,}7;\, 2;\, 3;\, 5\}$ và 81 ca đối chứng âm với $w/h = 1{,}5$), giữ nguyên mốc $c$, $E$ và mã băm `SHA256` (`sha256_verify.log`: **810/810 `OK`** cho cả Phần A và Phần B).
- **Lưới tham số:** $\alpha \in \{0{,}6;\, 0{,}7;\, 0{,}85;\, 0{,}95;\, 1{,}0;\, 1{,}1;\, 1{,}3\} \times 3$ cấu hình tất định (`ma_goc`, `quotient_bo_loc`, `quotient_co_loc`), tổng **8.505 lượt chạy**, `ERROR = 0`.
- **Tham chiếu Ripser và kiểm tra biên:** So khớp multiset từng bit `float32` với `ripser(D64, distance_matrix=True, maxdim=1, thresh=E)`. Có **0/405 đám** thỏa $|s - \alpha c| < 10^{-12}$.
- **Kiểm tra tái lập hàng $\alpha = 0{,}85$ (`repro_085.log`):** Khớp tuyệt đối **1.215/1.215 lượt** về `(status, n_missing, n_extra)` so với `experiments/stress-rectangle-20261128/results.csv`.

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

Trên toàn bộ các đám không nhiễu ($\sigma = 0$), Dự đoán 1 đúng **100%** với mọi $\alpha \le 1{,}0$. Toàn bộ 100% các trường hợp lệch khỏi quy tắc đơn giản $\alpha \ge \alpha^*$ đều xuất hiện khi có nhiễu ($\sigma > 0$) qua hai cơ chế ngược chiều nhau:

1. **$\alpha \ge \alpha^*$ nhưng `PASS` (tổng cộng 196/2.835 lượt ở `ma_goc` và 290/2.835 lượt ở `quotient_bo_loc`; 100% có $\sigma > 0$):**
   - **Không có khối nào được commit (`committed_total = 0`):** Chiếm `29/196` lượt ở `ma_goc` (nhiễu xóa vòng $H_1$ ngắn của hình vuông nên kernel không đề xuất khối) và `135/290` lượt ở `quotient_bo_loc` (bao gồm cả các ca bị `--live-guard` phủ quyết khi nhiễu kéo `gap <= c` tạo lớp $H_1$ sống qua $c$).
   - **Có commit (`committed_total > 0`) nhưng vẫn `PASS`:** Chiếm `167/196` lượt ở `ma_goc` và `155/290` lượt ở `quotient_bo_loc`. Khi tỉ số $w/h$ lớn ($3{,}0$ hoặc $5{,}0$), tuổi thọ vòng hình chữ nhật $\sqrt{w^2 + h^2} - w \approx \frac{h}{2(w/h)}$ nhỏ hơn nhiễu khoảng cách $\sim \sqrt{2}\sigma$, khiến vòng chữ nhật bị xóa trực tiếp ngay trong Ripser hoặc đồ thị vắt chéo trở nên liên thông.
2. **$\alpha < \alpha^*$ nhưng `MISMATCH` (tổng cộng 132/2.835 lượt ở `ma_goc` và 63/2.835 lượt ở `quotient_bo_loc`; 100% có $K > 1$ và $\sigma > 0$):**
   - Vì $\alpha^* = s/c$ được định nghĩa theo đường kính **lớn nhất** $s$ trong cả $2K$ hình vuông, ở các đám nhiều gadget ($K \in \{5;\, 20\}$) có nhiễu, một số hình vuông phình to làm $\alpha^* > \alpha$, nhưng các cặp hình vuông khác trong cùng đám vẫn có đường kính nhiễu $\le \alpha c$ nên vẫn được nhận và tạo cặp vắt chéo không liên thông.
   - Ví dụ tại $\alpha = 0{,}85$: `case_0042_h0.1_r1.7_s0.005_K5.csv` ($\alpha^* = 0{,}939328$, `ma_goc` commit 3 khối, mất 1 thanh); `case_0070_h0.1_r2_s0.005_K20.csv` ($\alpha^* = 0{,}869313$, cả `ma_goc` và `quotient_bo_loc` đều commit 39/40 khối, mất 19 thanh); `case_0080_h0.1_r2_s0.02_K20.csv` ($\alpha^* = 1{,}066495$, commit 12 khối, mất 1 thanh). *(Danh sách đầy đủ từng đám lưu trong `results_alpha.csv` và `alpha_star.csv`.)*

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
- **Tăng số ca sai ở các cấu hình không có bộ lọc:** So với $\alpha = 1{,}0$, việc nới $\alpha$ lên `1,1` và `1,3` nhận thêm các hình vuông nhiễu có $\alpha^* \in (1{,}0;\, 1{,}3]$, làm phát sinh thêm ca sai từ trạng thái `PASS`:
  - **`quotient_bo_loc`:** Có **7 đám** chuyển từ `PASS` (ở $\alpha = 1{,}0$) sang `MISMATCH` (ở cả $\alpha = 1{,}1$ và $1{,}3$, đều là các đám $K = 1$ có nhiễu):
    - Đối chứng âm (5 đám): `case_0010_h0.1_r1.5_s0.005_K1.csv` ($\alpha^* = 1{,}003448$), `case_0145_h0.2_r1.5_s0.005_K1.csv` ($\alpha^* = 1{,}023590$), `case_0147_h0.2_r1.5_s0.005_K1.csv` ($\alpha^* = 1{,}013668$), `case_0154_h0.2_r1.5_s0.02_K1.csv` ($\alpha^* = 1{,}032656$), `case_0282_h0.3_r1.5_s0.005_K1.csv` ($\alpha^* = 1{,}011157$).
    - Hợp lệ (2 đám): `case_0074_h0.1_r2_s0.02_K1.csv` ($\alpha^* = 1{,}034101$), `case_0181_h0.2_r1.7_s0.02_K1.csv` ($\alpha^* = 1{,}021276$).
  - **`ma_goc`:** Có **11 đám** chuyển từ `PASS` sang `MISMATCH` ở $\alpha = 1{,}1$ (gồm 7 đám trên cộng thêm 4 đám đối chứng âm $K = 5$: `case_0015_h0.1_r1.5_s0.005_K5.csv`, `case_0157_h0.2_r1.5_s0.02_K5.csv`, `case_0158_h0.2_r1.5_s0.02_K5.csv`, `case_0159_h0.2_r1.5_s0.02_K5.csv`), và thêm **1 đám** ở $\alpha = 1{,}3$ (`case_0025_h0.1_r1.5_s0.02_K20.csv`, $\alpha^* = 1{,}503471$).
- **Đối với `quotient_co_loc`:** Trên riêng bộ 2D này, `quotient_co_loc` vẫn đạt `405/405 PASS` ở $\alpha = 1{,}1$ và $1{,}3$, nhưng ghi nhận việc nhận các khối vi phạm điều kiện (D) ($\operatorname{diam}(B) > c$): tổng khối nhận tăng từ `4.594` (hợp lệ) / `719` (đối chứng âm) tại $\alpha = 1{,}0$ lên `4.603` / `767` tại $\alpha = 1{,}1$ và `4.604` / `768` tại $\alpha = 1{,}3$ (tăng `risky_pairs` tương ứng lên `2.017` và `383`). Kết quả `PASS` này chỉ mang tính đặc thù của hình học 2D trong bộ thí nghiệm (đường kính các hình vuông được nhận vẫn nhỏ hơn $w$, nên hình vuông vẫn lấp đầy thành đơn hình trước khi vòng chữ nhật sinh tại $\approx w$); khi $\alpha > 1$, điều kiện (D) không còn được bảo đảm nên định lý không áp dụng cho các đám điểm tổng quát.

---

## 5. Phần B (thang mười phân vị)

Chưa thực hiện trong lượt chạy này (theo đúng thứ tự ưu tiên: hoàn thiện và đẩy Phần A trước, sau đó mới chạy Phần B).

---

## 6. Tóm tắt cho bài báo

1. Trên toàn bộ 8.505 lượt chạy của thí nghiệm độ nhạy $\alpha \in \{0{,}6;\, 0{,}7;\, 0{,}85;\, 0{,}95;\, 1{,}0;\, 1{,}1;\, 1{,}3\}$, cấu hình có bộ lọc cặp đạt độ chính xác tuyệt đối (`405/405` đám không sai lệch) ở mọi mức $\alpha \le 1$, xác nhận bằng thực nghiệm rằng điều kiện đường kính (D) chỉ đòi hỏi $\alpha \le 1$.
2. Các giá trị $\alpha$ quá nhỏ tuy an toàn nhưng làm giảm mạnh tỉ lệ nén: trên nhóm hợp lệ, số khối được nhận giảm từ `81,8%` (`4.594/5.616`) tại $\alpha = 1{,}0$ và `78,2%` (`4.391/5.616`) tại $\alpha = 0{,}85$ xuống chỉ còn `46,5%` tại $\alpha = 0{,}7$ và `25,5%` tại $\alpha = 0{,}6$.
3. Giá trị mặc định $\alpha = 0{,}85$ không bắt buộc cho tính đúng đắn về mặt tôpô khi bật bộ lọc cặp, nhưng đóng vai trò biên an toàn thực dụng giúp loại sớm các cụm biên nhiễu và ngăn hoàn toàn việc gộp khối trên nhóm đối chứng âm (`0` khối tại $\alpha \le 0{,}85$ so với `719` khối tại $\alpha = 1{,}0$).
4. Khi vượt ngưỡng $\alpha > 1$ ($\alpha \in \{1{,}1;\, 1{,}3\}$), điều kiện (D) bị vi phạm do nhận các khối có đường kính lớn hơn mốc cắt $c$, làm phát sinh thêm `7–12` ca sai ở các cấu hình không lọc và khiến tính đúng đắn của phép chiếu thương không còn được lý thuyết bảo đảm.