# Kết quả thí nghiệm bộ ca áp lực "hình chữ nhật" cho bộ lọc cặp

- **Commit mã nguồn:** `3a39ba4c1` (`work/pwph-h2-birth-repair-20261102`)
- **Môi trường:** GitHub Codespace, `numpy==2.5.4`, `ripser==0.6.15`, `--threads 1`
- **Quy mô:** 405 đám điểm trên $\mathbb{R}^2$ ($h \in \{0{,}1;\, 0{,}2;\, 0{,}3\}$, $w/h \in \{1{,}5;\, 1{,}7;\, 2;\, 3;\, 5\}$, $\sigma \in \{0;\, 0{,}005;\, 0{,}02\}$, $K \in \{1;\, 5;\, 20\}$, 3 seed/ô với tiền tố `20261128...`), chạy đủ $405 \times 5 = 2025$ lượt (1620 lượt hợp lệ + 405 lượt đối chứng âm), `ERROR = 0`.
- **Kiểm tra đầu vào (8 điểm, $h = 0{,}3$, $w = 0{,}6$, $c = 0{,}55$):** đạt — 3 cấu hình không có bộ lọc đều thiếu đúng 1 thanh $(0{,}6;\, 0{,}6708204)$; 2 cấu hình có bộ lọc khớp hoàn toàn với Ripser.

---

## 1. Tỉ lệ `MISMATCH` theo cấu hình, $w/h$ và $\sigma$

Kết luận chính dựa trên **3 cấu hình tất định** (`ma_goc`, `quotient_bo_loc`, `quotient_co_loc`). Hai cấu hình bộ điều khiển (`dieu_khien_bo_loc`, `dieu_khien_co_loc`, bật `--extend-rule`) được báo kèm cùng trạng thái commit.

### Tổng hợp theo nhóm ca

| Nhóm ca | `ma_goc` | `quotient_bo_loc` | `quotient_co_loc` | `dieu_khien_bo_loc` | `dieu_khien_co_loc` |
|---|---:|---:|---:|---:|---:|
| Hợp lệ ($w/h > 1{,}664$, $N = 324$) | 257/324 (79,3%) | 242/324 (74,7%) | **0/324 (0,0%)** | 242/324 (74,7%) | **0/324 (0,0%)** |
| Đối chứng âm ($w/h = 1{,}5$, $N = 81$) | 0/81 (0,0%) | 0/81 (0,0%) | **0/81 (0,0%)** | 0/81 (0,0%) | **0/81 (0,0%)** |

### Chi tiết theo $(w/h,\, \sigma)$ (27 đám mỗi ô)

| $w/h$ | $\sigma$ | `ma_goc` | `quotient_bo_loc` | `quotient_co_loc` | `dieu_khien_bo_loc` | `dieu_khien_co_loc` |
|---:|---:|---:|---:|---:|---:|---:|
| 1,5 | 0 | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 1,5 | 0,005 | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 1,5 | 0,02 | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 1,7 | 0 | 27/27 (100,0%) | 27/27 (100,0%) | 0/27 (0,0%) | 27/27 (100,0%) | 0/27 (0,0%) |
| 1,7 | 0,005 | 16/27 (59,3%) | 8/27 (29,6%) | 0/27 (0,0%) | 8/27 (29,6%) | 0/27 (0,0%) |
| 1,7 | 0,02 | 6/27 (22,2%) | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 2,0 | 0 | 27/27 (100,0%) | 27/27 (100,0%) | 0/27 (0,0%) | 27/27 (100,0%) | 0/27 (0,0%) |
| 2,0 | 0,005 | 26/27 (96,3%) | 26/27 (96,3%) | 0/27 (0,0%) | 26/27 (96,3%) | 0/27 (0,0%) |
| 2,0 | 0,02 | 16/27 (59,3%) | 15/27 (55,6%) | 0/27 (0,0%) | 15/27 (55,6%) | 0/27 (0,0%) |
| 3,0 | 0 | 27/27 (100,0%) | 27/27 (100,0%) | 0/27 (0,0%) | 27/27 (100,0%) | 0/27 (0,0%) |
| 3,0 | 0,005 | 27/27 (100,0%) | 27/27 (100,0%) | 0/27 (0,0%) | 27/27 (100,0%) | 0/27 (0,0%) |
| 3,0 | 0,02 | 19/27 (70,4%) | 19/27 (70,4%) | 0/27 (0,0%) | 19/27 (70,4%) | 0/27 (0,0%) |
| 5,0 | 0 | 27/27 (100,0%) | 27/27 (100,0%) | 0/27 (0,0%) | 27/27 (100,0%) | 0/27 (0,0%) |
| 5,0 | 0,005 | 25/27 (92,6%) | 25/27 (92,6%) | 0/27 (0,0%) | 25/27 (92,6%) | 0/27 (0,0%) |
| 5,0 | 0,02 | 14/27 (51,9%) | 14/27 (51,9%) | 0/27 (0,0%) | 14/27 (51,9%) | 0/27 (0,0%) |

### Trạng thái commit và so sánh với hai cấu hình bộ điều khiển

- Trên 324 ca hợp lệ, cả bốn cấu hình bật `--live-guard` (`quotient_bo_loc`, `quotient_co_loc`, `dieu_khien_bo_loc`, `dieu_khien_co_loc`) đều có `committed > 0` ở **284/324 ca** và `committed = 0` ở **40/324 ca**. Trong lần chạy này, kết quả từng ca (`status`, `n_missing`, `committed`, `risky_pairs`) của `dieu_khien_bo_loc` trùng 100% với `quotient_bo_loc`, và của `dieu_khien_co_loc` trùng 100% với `quotient_co_loc` (0/405 ca khác biệt).
- Riêng `ma_goc` có `committed > 0` ở **307/324** ca hợp lệ và **4/81** ca đối chứng âm.
- **Khác biệt 15 ca giữa `ma_goc` (257 `MISMATCH`) và `quotient_bo_loc` (242 `MISMATCH`):** Gồm 14 ca ở $w/h = 1{,}7$ và 1 ca ở $w/h = 2{,}0$ (đều có nhiễu và ghi nhận `gap<=c` trong `manifest.csv`). Ở cả 15 ca này, `quotient_bo_loc` có `committed = 0` và `PASS` (kiểm tra log mẫu ghi `[birth-repair] ... live=1 action=VETO`) do `--live-guard` phủ quyết phép gộp khi có lớp $H_1$ còn sống qua mốc cắt $c$, trong khi `ma_goc` không bật `--live-guard` nên vẫn commit và làm mất thanh.

---

## 2. Phân tích riêng hàng đối chứng âm ($w/h = 1{,}5$)

81 đám đối chứng âm được đánh dấu `applicable = false` trong `manifest.csv` và vẫn sinh CSV, chạy đủ 5 cấu hình (405 lượt) với mốc cắt $c = (h\sqrt{2} + w)/2 \approx 1{,}4571h \in (h\sqrt{2},\, w)$:

- **Kết quả đúng hoàn toàn theo dự đoán lý thuyết:** Cả 5 cấu hình đạt **81/81 `PASS`** (`0` `MISMATCH`, `0` `ERROR`), kể cả 3 cấu hình không có bộ lọc cặp.
- **Ở $\sigma = 0$ (27 đám):** Đường kính hình vuông $h\sqrt{2} \approx 1{,}4142h > 0{,}85c \approx 1{,}2385h$, nên phép kiểm đường kính loại toàn bộ các hình vuông; cả 5 cấu hình đều có `committed = 0` trên 27/27 đám và không có ghi chú vi phạm biên (`note` rỗng 27/27).
- **Ở $\sigma > 0$ (54 đám):**
  - Toàn bộ 4 cấu hình bật `--live-guard` vẫn giữ `committed = 0` trên **81/81 đám**.
  - Riêng `ma_goc` có `committed > 0` ở **4/81 đám** (đều tại $\sigma = 0{,}02$: `case_0023`, `case_0025`, `case_0027` với $h = 0{,}1$ và `case_0157` với $h = 0{,}2$, mỗi đám commit 1 hoặc 2 khối). Nguyên nhân là nhiễu ở mức $\sigma = 0{,}02$ làm co đường kính một số hình vuông xuống dưới $0{,}85c$ (được đánh dấu `negctrl_diam_under_cap` trong `manifest.csv`), trong khi cả 4 đám này cũng đồng thời có `gap<=c` và `sq_diam>=c` nên bị `--live-guard` chặn ở 4 cấu hình còn lại. Dù `ma_goc` có commit cục bộ ở 4 đám này, không có cặp khối vắt chéo không liên thông nào hình thành nên vẫn `PASS`.

---

## 3. Phân tích cột `note` trong `manifest.csv`

Tổng cộng có **136/405 đám** có ghi chú trong cột `note` (86/324 ở nhóm hợp lệ và 50/81 ở nhóm đối chứng âm) và **269/405 đám** có `note` rỗng.

- **Ổn định mốc cắt số học:** Không có đám nào kích hoạt `c_nudged_nextafter` (`0/405`) hay `c_out_of_0_E` (`0/405`), tức mốc cắt $c$ không trùng với bất kỳ khoảng cách cặp nào và luôn nằm chặt trong $(0,\, E)$.
- **Nhóm hợp lệ ($w/h > 1{,}664$, $N = 324$):** 238 đám không có ghi chú; 86 đám có ghi chú do nhiễu đẩy tham số hình học ra ngoài khoảng dự định:
  - Tần suất từng nhãn: `diam_exceeds_cap`: **82**, `gap<=c`: **68**, `sq_diam>=c`: **20**.
  - Phân bố tổ hợp: `diam_exceeds_cap;gap<=c` (**46**), `diam_exceeds_cap;gap<=c;sq_diam>=c` (**18**), `diam_exceeds_cap` (**16**), `gap<=c` (**4**), `diam_exceeds_cap;sq_diam>=c` (**2**).
  - Trong 86 đám có ghi chú này, **83/86 đám** (toàn bộ 82 đám có `diam_exceeds_cap` và 1/4 đám chỉ có `gap<=c`) dẫn đến `n_missing != K` ở `quotient_bo_loc`. Ba đám còn lại chỉ có nhãn `gap<=c` (một cạnh nối giữa hai hình vuông rơi xuống dưới $c$ nhưng không sinh lớp $H_1$ sống tại $c$ và không phá hủy thanh hình chữ nhật sau $c$) nên vẫn giữ `n_missing == K`.
- **Nhóm đối chứng âm ($w/h = 1{,}5$, $N = 81$):** 31 đám có `note` rỗng (27 ở $\sigma = 0$ và 4 ở $\sigma = 0{,}005$); 50 đám có ghi chú (23 ở $\sigma = 0{,}005$ và 27/27 ở $\sigma = 0{,}02$):
  - Tần suất từng nhãn: `sq_diam>=c`: **49** (22 ở $\sigma = 0{,}005$; 27 ở $\sigma = 0{,}02$), `gap<=c`: **38** (15 ở $\sigma = 0{,}005$; 23 ở $\sigma = 0{,}02$), `negctrl_diam_under_cap`: **5** (toàn bộ 5 đám ở $\sigma = 0{,}02$).
  - Phân bố tổ hợp: `gap<=c;sq_diam>=c` (**32**), `sq_diam>=c` (**12**), `gap<=c;negctrl_diam_under_cap;sq_diam>=c` (**5**), `gap<=c` (**1**).
  - Cả 5 đám có `negctrl_diam_under_cap` đều đi kèm đồng thời `gap<=c` và `sq_diam>=c`, giải thích trực tiếp hiện tượng 4/5 đám này làm `ma_goc` commit cục bộ trong khi 4 cấu hình bật `--live-guard` vẫn giữ `committed = 0`.

---

## 4. Với $K$ gadget, cấu hình không có bộ lọc mất bao nhiêu thanh?

Xét cấu hình tất định `quotient_bo_loc` trên 324 ca hợp lệ (không có thanh thừa nào trên toàn bộ 2025 lượt, `n_extra = 0`):

| $\sigma$ | Tổng ca ($N$) | `n_missing == K` | `0 < n_missing < K` | `n_missing == 0` | `n_missing > K` | `committed < 2K` |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 108 | 105 | 0 | 0 | 3 | 0 |
| 0,005 | 108 | 65 | 21 | 22 | 0 | 31 |
| 0,02 | 108 | 13 | 35 | 60 | 0 | 69 |

Số thanh bị mất không luôn bằng đúng $K$. Các cơ chế làm lệch khỏi $K$:

1. **Khi $\sigma = 0$ (`n_missing > K` ở 3/108 ca):** Cả 3 ca đều có $K = 20$ (`case_0035_h0.1_r1.7_s0_K20.csv`, `case_0197_h0.2_r2_s0_K20.csv`, `case_0386_h0.3_r5_s0_K20.csv`), có `committed = 40` và `n_missing = 21`. Ngoài $K = 20$ thanh hình chữ nhật nội bộ, mỗi ca mất thêm đúng 1 thanh rất ngắn ở thang $b > 2w$ — lần lượt là $(2{,}354573;\, 2{,}354820)$, $(5{,}092675;\, 5{,}093572)$, và $(12{,}600822;\, 12{,}601764)$ — tương ứng khoảng cách giữa hai ô lưới liền kề ($7(w + 2h)$ trừ kích thước gadget). Khi xoay ngẫu nhiên, hai hình vuông thuộc hai gadget kế cận vô tình gần song song và tạo thành một cặp khối có đồ thị vắt chéo không liên thông ở thang lớn.
   - Trên toàn bộ 405 đám, `n_missing` của `quotient_bo_loc` khớp chính xác `1–1` với `risky_pairs` của `quotient_co_loc` ở **402/405 đám**; đúng 3 đám lệch là 3 ca $K = 20, \sigma = 0$ trên (`risky_pairs` lần lượt là `22, 22, 24` $\ge 21$), phù hợp với tính chất điều kiện đủ của điều kiện 3.
2. **Khi $\sigma > 0$ (`n_missing < K`):** Gồm ba cơ chế:
   - **Vi phạm biên mốc cắt / đường kính (83 ca có `note`):** Đường kính hình vuông vượt $0{,}85c$ làm giảm số khối được commit (`committed < 2K`), hoặc `gap <= c` tạo lớp sống tại $c$ khiến `--live-guard` phủ quyết toàn bộ mốc cắt (`committed = 0`).
   - **Vòng ngắn hình vuông bị nhiễu phá hủy (nhóm `note` rỗng):** Trong 55 ca có nhiễu nhưng `note` rỗng và `n_missing < K`, có **18 ca** mà số thanh Ripser chết trước $c$ nhỏ hơn $2K$, trùng khớp 18/18 ca có `committed < 2K` (kernel không còn đề xuất đủ $2K$ khối).
   - **Vòng hình chữ nhật bị nhiễu xóa trực tiếp (nhóm `note` rỗng):** Trong cùng 55 ca đó, có **44 ca** mà số thanh Ripser sinh sau $c$ nhỏ hơn $K$ (tập trung ở $w/h \in \{3;\, 5\}$). Vì tuổi thọ thanh hình chữ nhật bằng $\sqrt{w^2 + h^2} - w \approx \frac{h}{2(w/h)}$ rất ngắn (tại $h = 0{,}1,\, w/h = 5$ chỉ xấp xỉ $0{,}0099$), nhiễu khoảng cách cỡ $\sqrt{2}\sigma$ làm đường chéo ngắn hơn cạnh dài, triệt tiêu thanh ngay trong Ripser (hoặc làm đồ thị vắt chéo liên thông, phù hợp với việc `risky_pairs == n_missing` trên toàn bộ các ca có nhiễu).

---

## 5. Mức nhiễu làm cấu hình "hình chữ nhật" không còn gây sai kernel

Tỉ lệ `MISMATCH` trên tập hợp lệ ($w/h > 1{,}664$) chia theo $(h,\, \sigma)$ cho thấy độ bền phụ thuộc trực tiếp vào **tỉ lệ nhiễu tương đối $\sigma/h$** và khoảng cách tới hai biên hình học:

| Cấu hình | $h$ | $\sigma = 0$ | $\sigma = 0{,}005$ | $\sigma = 0{,}02$ |
|---|---:|---:|---:|---:|
| `ma_goc` | 0,1 | 36/36 (100,0%) | 28/36 (77,8%) | 7/36 (19,4%) |
| `ma_goc` | 0,2 | 36/36 (100,0%) | 33/36 (91,7%) | 21/36 (58,3%) |
| `ma_goc` | 0,3 | 36/36 (100,0%) | 33/36 (91,7%) | 27/36 (75,0%) |
| `quotient_bo_loc` | 0,1 | 36/36 (100,0%) | 25/36 (69,4%) | 7/36 (19,4%) |
| `quotient_bo_loc` | 0,2 | 36/36 (100,0%) | 30/36 (83,3%) | 18/36 (50,0%) |
| `quotient_bo_loc` | 0,3 | 36/36 (100,0%) | 31/36 (86,1%) | 23/36 (63,9%) |

- **Suy giảm bắt đầu từ $\sigma = 0{,}005$** (với `quotient_bo_loc`, tỉ lệ `MISMATCH` chung giảm từ 100,0% xuống 79,6% = 86/108):
  - Tại $w/h = 1{,}7$ (khe đặt mốc $w - h\sqrt{2}/0{,}85 \approx 0{,}036h$ rất hẹp), `MISMATCH` giảm mạnh xuống **29,6%** (8/27) ở $\sigma = 0{,}005$ và về hẳn **0,0%** (0/27) ở $\sigma = 0{,}02$.
  - Tại $w/h = 5{,}0$ (tuổi thọ vòng hình chữ nhật $\approx 0{,}1h$), `MISMATCH` bắt đầu giảm ở $\sigma = 0{,}005$ (25/27) và còn **51,9%** (14/27) ở $\sigma = 0{,}02$.
- **Mất tác dụng rõ rệt ở $\sigma = 0{,}02$** (chung còn 44,4% = 48/108 ở `quotient_bo_loc`):
  - Khi $\sigma/h = 0{,}2$ ($h = 0{,}1,\, \sigma = 0{,}02$), chỉ còn **19,4%** (7/36) số đám gây sai.
  - Cấu hình bền nhất nằm ở vùng giữa $w/h = 3{,}0$ với $h = 0{,}3$ (đủ xa biên đường kính $0{,}85c$ và tuổi thọ vòng chữ nhật đạt $\approx 0{,}05$): tỉ lệ `MISMATCH` vẫn giữ **100,0%** (27/27) ở $\sigma = 0{,}005$ và **70,4%** (19/27) ở $\sigma = 0{,}02$.

---

## 6. Kiểm tra phản ví dụ đối với cấu hình có bộ lọc

**Không phát hiện phản ví dụ nào.** Trên toàn bộ 405 đám điểm (324 ca hợp lệ + 81 ca đối chứng âm), cả hai cấu hình bật bộ lọc cặp (`quotient_co_loc` và `dieu_khien_co_loc`) đều đạt **405/405 `PASS`** (`0` `MISMATCH`, `0` `ERROR`), trong khi vẫn thực hiện gộp (`committed > 0`) trên toàn bộ 284 ca hợp lệ đủ điều kiện.