# Kết quả thí nghiệm bộ ca áp lực "hình chữ nhật" trên thang mười phân vị (mục 3.4 / §5.4)

- **Commit mã nguồn:** `3a39ba4c1` (`work/pwph-h2-birth-repair-20261102`), không chỉnh sửa C++.
- **Môi trường:** GitHub Codespace, `numpy==2.5.4`, `ripser==0.6.15`, `--threads 1`.
- **Quy mô:** 405 đám điểm trong $\mathbb{R}^6$ (`D = 6`, tiền tố seed `20261129`), gồm **324 ca hợp lệ** ($w/h \in \{1{,}7;\, 2;\, 3;\, 5\}$) và **81 ca đối chứng âm** ($w/h = 1{,}5$), lưới $h \in \{0{,}1;\, 0{,}2;\, 0{,}3\}$, $\sigma \in \{0;\, 0{,}005;\, 0{,}02\}$, $K \in \{1;\, 5;\, 20\}$, 3 seed/ô. Chạy đủ 3 cấu hình (`ma_goc`, `quotient_co_loc`, `dieu_khien_co_loc`), tổng **$405 \times 3 = 1215$ lượt**, `ERROR = 0`.
- **Thiết kế và kiểm chứng cụm đệm (cổng kiểm tra trước khi chạy `iCC`):**
  - Mỗi đám điểm gắn một cụm đệm hình chóp 6-đơn hình trong $\mathbb{R}^6$ ($m = 6b + 1$ điểm: 1 đỉnh chóp trên trục thứ 6 và 6 cụm con thẳng hàng $b$ điểm đặt quanh 5-đơn hình đều trong $\mathbb{R}^5$, độ lệch tỉ lệ theo bề rộng khe $\Delta$, không cộng nhiễu $\sigma$), tịnh tiến cách đám gadget ít nhất $\max(5,\, 5 D_{\text{gadget}}) + w$.
  - Tự tăng $b$ trên toàn bộ đám điểm cho tới khi thang mười phân vị có ít nhất 1 mốc rơi vào khe mục tiêu ($[h\sqrt{2}/0{,}85,\; w)$ với ca hợp lệ; $(h\sqrt{2},\; w)$ với đối chứng âm): đạt **405/405 đám** (`no_break_in_gap = 0`), với phân bố $K = 1$: $b = 1$ ($m = 7$, 135 đám; $k = 1$: 61, $k = 2$: 74); $K = 5$: $b = 2$ ($m = 13$, 84 đám) và $b = 3$ ($m = 19$, 51 đám; toàn bộ $k = 1$); $K = 20$: $b = 12$ ($m = 73$, $n = 233$, 135 đám; toàn bộ $k = 1$).
  - Kiểm điều kiện thứ tự khoảng cách số học (`max_intra < min_apex` và `max_apex < min_inter` trên cả `float64` và `float32`): **405/405 `PASS`**.
  - Kiểm Ripser `maxdim=2` trên riêng cụm đệm (`pad_verify.log`): **405/405 `PASS`** (`0` thanh $H_1$, `0` thanh $H_2$).
- **Kiểm toàn vẹn đầu vào trước khi chạy:** `sha256_verify.log` xác nhận **405/405 `OK`**.

---

## 1. Thay đổi tham chiếu Ripser (`D64`) và phân tích sai số 1 ULP

### Lý do thay đổi so với lời gọi `ripser(P)` ở đợt `20261128`

Khi chạy thử nghiệm với tham chiếu trực tiếp `ripser(P, maxdim=1, thresh=E)`, cấu hình `quotient_co_loc` dừng khẩn cấp tại `case_0350_h0.3_r2_s0.02_K20.csv` với một thanh lệch giữa `Missing` và `Extra`:

- Thanh từ `ripser(P)`: $(b_{\text{pc}},\, d) = (0{,}3349384665489197;\; 0{,}4342595636844635)$.
- Thanh từ `build/iCC`: $(b_{\text{icc}},\, d) = (0{,}3349384367465973;\; 0{,}4342595636844635)$.

Kiểm tra trực tiếp tọa độ và stdout gốc xác nhận đây **không phải phản ví dụ tôpô** mà là sai số làm tròn đúng **1 ULP của `float32`** ($b_{\text{pc}} - b_{\text{icc}} = 2^{-25} \approx 2{,}9802 \times 10^{-8}$) phát sinh trong bước dựng ma trận khoảng cách nội bộ của `ripser(P)`:

1. Cặp điểm sinh thanh là `(80, 82)` nằm ở tọa độ $y \approx 34$, có khoảng cách Euclid chuẩn tính từ hiệu tọa độ trên `float64` là $d_{64} = 0{,}33493845164770375$.
2. Điểm giữa làm tròn `float32` giữa `0.3349384367465973` và `0.3349384665489197` là `0.3349384516477585`. Giá trị $d_{64}$ nằm dưới điểm giữa đúng $5{,}473 \times 10^{-14}$, nên giá trị `float32` đúng là `0.3349384367465973`.
3. Cả `ma_goc` lẫn `quotient_co_loc` đều in `2, 0.33493845164770375, 0.43425957745970201` (khớp $d_{64}$ tới 17 chữ số có nghĩa), và `ripser(D64, distance_matrix=True)` trả về `(0.3349384367465973, 0.4342595636844635)` — khớp `iCC` từng bit `float32`. Ngược lại, ở tọa độ lớn ($\|P_i\| \approx 34 \gg d \approx 0{,}335$), cách tính khoảng cách nội bộ dạng Gram của `ripser(P)` gây mất chữ số có nghĩa ở bậc $\gtrsim 5{,}5 \times 10^{-14}$, đẩy giá trị qua điểm giữa làm tròn.
4. Thanh này chết tại $d \approx 0{,}43426 < c_1 \approx 0{,}56629$, nằm hoàn toàn trong cửa sổ 0 trước khi xảy ra bất kỳ phép gộp quotient hay lọc cặp nào.

### Cách áp dụng và kết quả đối chiếu song song (`ripser_ref_diff.log`)

- **Tham chiếu chính trong `check_stress_decile.py`:** Tính ma trận khoảng cách Euclid `D64` trực tiếp từ hiệu tọa độ trên `float64` (đồng nhất công thức khoảng cách với `iCC` và `gen_stress_decile.py`), gọi `ripser(D64, distance_matrix=True, maxdim=1, thresh=E)['dgms'][1]`, và **giữ nguyên phép đối chiếu multiset chính xác từng bit `float32` (`Counter`)**, không nới lỏng dung sai.
- **Đối chiếu song song toàn lưới (`ripser_ref_diff.log`):** So sánh trực tiếp `ripser(D64)` với `ripser(P)` trên cả 405 đám điểm cho kết quả khớp tuyệt đối **404/405 đám**; ca lệch duy nhất là `case_0350_h0.3_r2_s0.02_K20.csv` với đúng 1 thanh lệch `(db=1, dd=0)` ULP của `float32`.

---

## 2. Tỉ lệ `MISMATCH` theo cấu hình, $w/h$ và $\sigma$

### Tổng hợp theo nhóm ca

| Nhóm ca | `ma_goc` | `quotient_co_loc` | `dieu_khien_co_loc` |
|---|---:|---:|---:|
| Hợp lệ ($w/h > 1{,}664$, $N = 324$) | 258/324 (79,6%) | **0/324 (0,0%)** | **0/324 (0,0%)** |
| Đối chứng âm ($w/h = 1{,}5$, $N = 81$) | 0/81 (0,0%) | **0/81 (0,0%)** | **0/81 (0,0%)** |

### Chi tiết theo $(w/h,\, \sigma)$ (27 đám mỗi ô)

| $w/h$ | $\sigma$ | `ma_goc` | `quotient_co_loc` | `dieu_khien_co_loc` |
|---:|---:|---:|---:|---:|
| 1,5 | 0 | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 1,5 | 0,005 | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 1,5 | 0,02 | 0/27 (0,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 1,7 | 0 | 27/27 (100,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 1,7 | 0,005 | 15/27 (55,6%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 1,7 | 0,02 | 6/27 (22,2%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 2,0 | 0 | 27/27 (100,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 2,0 | 0,005 | 27/27 (100,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 2,0 | 0,02 | 15/27 (55,6%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 3,0 | 0 | 27/27 (100,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 3,0 | 0,005 | 27/27 (100,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 3,0 | 0,02 | 19/27 (70,4%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 5,0 | 0 | 27/27 (100,0%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 5,0 | 0,005 | 26/27 (96,3%) | 0/27 (0,0%) | 0/27 (0,0%) |
| 5,0 | 0,02 | 15/27 (55,6%) | 0/27 (0,0%) | 0/27 (0,0%) |

---

## 3. Hành vi chọn mốc commit của bộ điều khiển (`dieu_khien_co_loc`) so với `quotient_co_loc`

Trái với thang hai mốc ở đợt `20261128` (nơi bộ điều khiển chỉ có duy nhất một mốc cắt nên hành xử trùng 100% với quotient mọi mốc), trên thang mười phân vị, **bộ điều khiển thực sự chọn tập mốc commit khác biệt rõ rệt**:

| Nhóm ca | TB số mốc commit (`q` vs `dk`) | TB số cửa sổ (`q` vs `dk`) | Số ca `dk` commit ít mốc hơn `q` | Số ca `dk` bằng `q` | Số ca `dk` nhiều hơn `q` | Số ca ghi nhận `rule-stop` | Số ca commit tại khe (`c_slot > 0`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Hợp lệ ($N = 324$) | 2,74 vs **2,02** | 9,48 vs **3,02** | **131/324 (40,4%)** | 193/324 | 0/324 | 130/324 | 275 vs **275** |
| Đối chứng âm ($N = 81$) | 2,22 vs **1,52** | 8,02 vs **2,52** | **33/81 (40,7%)** | 48/81 | 0/81 | 33/81 | 0 vs **0** |
| Toàn bộ ($N = 405$) | 2,64 vs **1,92** | 9,19 vs **2,92** | **164/405 (40,5%)** | 241/405 | 0/405 | 163/405 | 275 vs **275** |

### Phân bố số mốc commit và số cửa sổ theo $K$ (nhóm hợp lệ, 108 đám mỗi mức $K$)

| $K$ | Cấu hình | TB số mốc commit | TB số cửa sổ | Phân bố `n_committed_breaks` (`số_mốc: số_đám`) |
|---:|---|---:|---:|---|
| 1 | `quotient_co_loc` | 1,76 | 8,92 | `{0: 2, 1: 24, 2: 80, 3: 2}` |
| 1 | `dieu_khien_co_loc` | 1,72 | 2,72 | `{0: 2, 1: 27, 2: 78, 3: 1}` |
| 5 | `quotient_co_loc` | 2,41 | 9,85 | `{1: 9, 2: 51, 3: 44, 4: 3, 5: 1}` |
| 5 | `dieu_khien_co_loc` | 2,20 | 3,20 | `{1: 10, 2: 68, 3: 28, 4: 2}` |
| 20 | `quotient_co_loc` | 4,06 | 9,67 | `{3: 29, 4: 59, 5: 11, 6: 5, 7: 2, 8: 2}` |
| 20 | `dieu_khien_co_loc` | 2,14 | 3,14 | `{1: 2, 2: 96, 3: 4, 4: 5, 5: 1}` |

Các kết luận trực tiếp cho mục §5.4:

1. **Bộ điều khiển không né mốc áp lực trong khe:** Trên toàn bộ 324 ca hợp lệ, số ca có `committed_at_slot > 0` của `dieu_khien_co_loc` trùng khớp 100% với `quotient_co_loc` (`275/324`, `0` ca bộ điều khiển bỏ qua khe khi quotient commit). Tương ứng, bộ lọc cặp vẫn được kích hoạt trên **239/324 ca** ở cả hai cấu hình (tổng `risky_pairs`: **1880** ở `dieu_khien_co_loc` so với **1881** ở `quotient_co_loc`; chênh lệch 1 cặp phát sinh ở một mốc phân vị lớn mà bộ điều khiển đã dừng mở rộng trước đó).
2. **Dừng sớm rõ rệt khi thang dày và $K$ lớn:** Trên nhóm hợp lệ $K = 20$, `quotient_co_loc` commit từ 3 đến 8 mốc (trung bình **4,06 mốc**, **9,67 cửa sổ**), trong khi `dieu_khien_co_loc` dừng ở đúng **2 mốc** trong **96/108 ca** (trung bình **2,14 mốc**, **3,14 cửa sổ**) và vẫn đạt **108/108 `PASS`**.
3. **Tính tái lập và chênh lệch 1 ca `rule-stop`:** Do `--extend-rule` dựa trên thời gian thực thi đo được, tập mốc commit cụ thể có thể dao động nhỏ giữa các lần chạy; vì vậy danh sách chi tiết `committed_epsilons`, `committed_counts`, và `rule_stop_eps` của từng lượt đã được lưu đầy đủ trong `results.csv`. Ghi nhận trên nhóm hợp lệ có 131 ca `dk` commit ít mốc hơn `q` nhưng 130 ca xuất `rule-stop` trong dòng `[postcommit]` (chênh 1 ca).

---

## 4. Phân tích riêng hàng đối chứng âm ($w/h = 1{,}5$, 81 đám)

- **Kết quả khớp Ripser:** Cả 3 cấu hình đạt **81/81 `PASS`** (`0` `MISMATCH`, `0` `ERROR`).
- **Tại mốc trong khe (`committed_at_slot`):**
  - `quotient_co_loc` và `dieu_khien_co_loc` giữ `committed_at_slot = 0` trên **81/81 đám**, đúng dự đoán của phép kiểm đường kính ($h\sqrt{2} > 0{,}85c$) kết hợp `--live-guard`.
  - Riêng `ma_goc` có `committed_at_slot > 0` ở **4/81 đám** (đều tại $\sigma = 0{,}02$: `case_0024_h0.1_r1.5_s0.02_K5.csv` với 1 khối; `case_0025_h0.1_r1.5_s0.02_K20.csv` với 1 khối; `case_0026_h0.1_r1.5_s0.02_K20.csv` với 3 khối; `case_0160_h0.2_r1.5_s0.02_K20.csv` với 1 khối). Cả 4 đám này đều mang đồng thời `negctrl_diam_under_cap`, `gap<=c`, và `sq_diam>=c` trong `manifest.csv`; không có cặp khối vắt chéo không liên thông nên vẫn `PASS`.
- **Tại các mốc phân vị lớn hơn sau khe ($k \ge 2$):** Khác với thang hai mốc ở đợt `20261128` (nơi toàn bộ 81 đám có tổng `committed = 0`), trên thang mười phân vị có nhiều mốc $\varepsilon_k \gg w$, tại đó đường kính hình vuông nhỏ hơn $0{,}85\varepsilon_k$ nên cả 3 cấu hình vẫn commit hợp lệ ở các mốc phía sau (`76/81` ở `ma_goc`; `80/81` ở `quotient_co_loc` và `dieu_khien_co_loc`; chỉ `1/81` ca không commit mốc nào). Ở các mốc lớn hơn này, bộ lọc cặp vẫn phát hiện rủi ro liên gadget ở `2/81` đám (`quotient_co_loc`) và `1/81` đám (`dieu_khien_co_loc`), và cả hai đều `PASS`.

---

## 5. Phân tích cột `note` trong `manifest.csv`

Tổng cộng có **174/405 đám** có `note` rỗng và **231/405 đám** có ghi chú; **0/405 đám** có nhãn `no_break_in_gap`.

- **Nhóm hợp lệ ($N = 324$):** `155` đám rỗng, `169` đám có ghi chú.
  - Tần suất từng nhãn: `multi_in_gap`: **108**, `gap<=c`: **81**, `diam_exceeds_cap`: **78**, `sq_diam>=c`: **21**.
  - Tổ hợp nhãn: `multi_in_gap` (**80**), `diam_exceeds_cap;gap<=c` (**36**), `diam_exceeds_cap;gap<=c;sq_diam>=c` (**16**), `diam_exceeds_cap;gap<=c;multi_in_gap` (**15**), `gap<=c` (**9**), `diam_exceeds_cap;multi_in_gap` (**6**), `diam_exceeds_cap;gap<=c;multi_in_gap;sq_diam>=c` (**3**), `gap<=c;multi_in_gap` (**2**), `diam_exceeds_cap;multi_in_gap;sq_diam>=c` (**2**).
  - Trong 169 đám có ghi chú, **80 đám** chỉ mang duy nhất `multi_in_gap` (có nhiều hơn một phân vị rơi vào khe mục tiêu, không có vi phạm biên do nhiễu); số đám có vi phạm biên hình học thực tế là **89/324**.
- **Nhóm đối chứng âm ($N = 81$):** `19` đám rỗng, `62` đám có ghi chú.
  - Tần suất từng nhãn: `sq_diam>=c`: **45**, `gap<=c`: **41**, `multi_in_gap`: **27**, `negctrl_diam_under_cap`: **6**.
  - Tổ hợp nhãn: `gap<=c;sq_diam>=c` (**24**), `multi_in_gap` (**12**), `multi_in_gap;sq_diam>=c` (**9**), `gap<=c;multi_in_gap;sq_diam>=c` (**6**), `gap<=c;negctrl_diam_under_cap;sq_diam>=c` (**6**), `gap<=c` (**5**).
  - Toàn bộ 6 đám có `negctrl_diam_under_cap` đều đi kèm đồng thời `gap<=c` và `sq_diam>=c`, giải thích trực tiếp việc 4/6 đám này gây commit cục bộ ở `ma_goc` trong khi bị `--live-guard` chặn ở hai cấu hình còn lại.

---

## 6. Với $K$ gadget, `ma_goc` mất bao nhiêu thanh và phân tích các ca mất $> K$ lớp

Xét `ma_goc` trên 324 ca hợp lệ (không xuất hiện bất kỳ thanh thừa nào trên toàn bộ 1215 lượt, `n_extra = 0`):

| $\sigma$ | Tổng ca ($N$) | `n_missing == K` | `0 < n_missing < K` | `n_missing == 0` | `n_missing > K` | `c_slot < 2K` |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 108 | 107 | 0 | 0 | 1 | 0 |
| 0,005 | 108 | 71 | 23 | 13 | 1 | 27 |
| 0,02 | 108 | 15 | 40 | 53 | 0 | 76 |

### Chi tiết và giả thuyết cho 2 ca mất nhiều hơn $K$ lớp

Xuất hiện **2/324 ca** có `n_missing > K`, đều tại $K = 20$ với `c_slot = 40` và `ma_goc` chỉ commit ở đúng 1 mốc (mốc trong khe):

1. **`case_0115_h0.1_r5_s0_K20.csv`** ($h = 0{,}1,\, w = 0{,}5,\, \sigma = 0$): `n_missing = 21` ($K + 1$). Ngoài 20 thanh hình chữ nhật nội bộ, thanh bị mất thêm nằm ở thang $b > 2w$: **`(4.200006, 4.201058)`**. Tại cùng mốc khe `0.39166548224168168`, cả `quotient_co_loc` và `dieu_khien_co_loc` đều phát hiện `risky_pairs = 24` ($\ge 21$) và bảo toàn hoàn toàn barcode.
2. **`case_0368_h0.3_r3_s0.005_K20.csv`** ($h = 0{,}3,\, w = 0{,}9,\, \sigma = 0{,}005$): `n_missing = 22` ($K + 2$). Hai thanh bị mất thêm đều nằm ở thang $b > 2w$: **`(10.203622, 10.206973)`** và **`(10.207152, 10.208014)`**. Tại cùng mốc khe `0.76450970540825647`, cả `quotient_co_loc` và `dieu_khien_co_loc` đều phát hiện đúng `risky_pairs = 22` ($= 22$) và bảo toàn hoàn toàn barcode.

**Giả thuyết giải thích:** Bước lưới đặt gadget là $7(w + 2h)$ — bằng $4{,}9$ ở `case_0115` và $10{,}5$ ở `case_0368`. Khi xoay ngẫu nhiên các gadget trên lưới, hai hình vuông thuộc hai gadget nằm ở hai ô lưới liền kề tình cờ định hướng gần song song với khoảng cách giữa chúng cỡ $7(w + 2h)$ trừ kích thước gadget ($\approx 4{,}2$ ở `case_0115` và $\approx 10{,}2$ ở `case_0368`), tạo thêm một (hoặc hai) cấu hình "hình chữ nhật liên gadget" có đồ thị vắt chéo không liên thông ở thang lớn $b > 2w$. Khi `ma_goc` gộp 40 hình vuông tại mốc trong khe mà không lọc cặp, các thanh $H_1$ ngắn ở thang liên gadget này bị xóa theo đúng cùng cơ chế như các hình chữ nhật nội bộ; việc bộ lọc cặp ghi nhận `risky_pairs >= n_missing` tại chính mốc trong khe xác nhận giả thuyết này.

*(Khi $\sigma > 0$, các ca có `n_missing < K` đến từ hai nguyên nhân như đợt trước: nhiễu làm vi phạm biên đường kính $0{,}85c$ hoặc phá hủy vòng ngắn hình vuông khiến `c_slot < 2K`, và nhiễu khoảng cách cỡ $\sqrt{2}\sigma$ xóa trực tiếp vòng hình chữ nhật có tuổi thọ ngắn $\approx \frac{h}{2(w/h)}$ ở các tỉ số $w/h$ lớn.)*

---

## 7. Mức nhiễu làm cấu hình không còn gây sai `ma_goc`

Tỉ lệ `MISMATCH` của `ma_goc` trên tập hợp lệ ($w/h > 1{,}664$) chia theo $(h,\, \sigma)$:

| $h$ | $\sigma = 0$ | $\sigma = 0{,}005$ | $\sigma = 0{,}02$ |
|---:|---:|---:|---:|
| 0,1 | 36/36 (100,0%) | 30/36 (83,3%) | 5/36 (13,9%) |
| 0,2 | 36/36 (100,0%) | 32/36 (88,9%) | 20/36 (55,6%) |
| 0,3 | 36/36 (100,0%) | 33/36 (91,7%) | 30/36 (83,3%) |
| **Tổng hợp lệ** | **108/108 (100,0%)** | **95/108 (88,0%)** | **55/108 (50,9%)** |

- **Suy giảm từ $\sigma = 0{,}005$ (88,0%):** Tác động mạnh nhất tại biên gần ngưỡng đường kính $w/h = 1{,}7$ (giảm từ 100,0% xuống **55,6%** = 15/27) và ở $h = 0{,}1$ (còn **83,3%**).
- **Mất tác dụng rõ rệt ở $\sigma = 0{,}02$ (50,9%):** Khi tỉ lệ nhiễu tương đối $\sigma/h = 0{,}2$ ($h = 0{,}1,\, \sigma = 0{,}02$), `ma_goc` chỉ còn sai ở **13,9%** (5/36) số đám; tại biên $w/h = 1{,}7$ chỉ còn **22,2%** (6/27). Ngược lại, ở $h = 0{,}3$ ($\sigma/h \approx 0{,}067$) và đặc biệt vùng giữa $w/h = 3{,}0$, cấu hình vẫn duy trì khả năng gây sai cao (**83,3%** ở $h = 0{,}3$ và **70,4%** ở $w/h = 3{,}0$).

---

## 8. Kiểm tra phản ví dụ đối với các cấu hình có bộ lọc

**Không phát hiện phản ví dụ nào.** Trên toàn bộ 405 đám điểm trong $\mathbb{R}^6$ chạy trên thang mười phân vị (tham chiếu `ripser(D64)` từng bit `float32`), cả `quotient_co_loc` và `dieu_khien_co_loc` đều đạt **405/405 `PASS`** (`0` `MISMATCH`, `0` `ERROR`), trong khi vẫn thực hiện commit tại mốc khe trên toàn bộ 275 ca hợp lệ đủ điều kiện và bộ điều khiển thực sự cắt giảm số mốc commit ở **164/405 ca** (trung bình từ 2,64 xuống 1,92 mốc và từ 9,19 xuống 2,92 cửa sổ).