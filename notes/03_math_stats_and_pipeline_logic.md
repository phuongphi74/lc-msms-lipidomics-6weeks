# Week 01 Notes — Tư duy Pipeline Lipidomics, Toán–Thống kê & Thực hành R

> **Ngày ghi chú:** 31/12/2026 | **Dự án:** `lc-msms-lipidomics-6weeks` **Script đi kèm:** `scripts/00_week1_math_practice.R` **Tham chiếu nền:** Köfeler et al. (2021), *J Lipid Res*, `10.1016/j.jlr.2021.100138` (`PMC8585648`)

## 1. Logic lý thuyết & "Tại sao?"

Trong máu có hàng trăm loài lipid. Nghiên cứu lipidomics so sánh nhóm **Bệnh** với nhóm **Khỏe** để tìm ra một danh sách ngắn gọn, đáng tin cậy các **lipid chỉ thị bệnh (*biomarker*)**, phục vụ 2 mục tiêu:

* **Chẩn đoán sớm:** tương tự chỉ số đường huyết trong bệnh tiểu đường.
* **Hiểu cơ chế bệnh:** lần ra con đường chuyển hóa đang bị rối loạn để định hướng nghiên cứu thuốc.

Mỗi lipid ứng viên cần trả lời 2 câu hỏi:

1. **Đổi nhiều cỡ nào và theo chiều nào?** (tăng hay giảm mấy lần) → đo bằng `log2_fc`.
2. **Có lặp lại ổn định trên số đông không?** (hay chỉ do 1–2 ca cá biệt / may rủi ngẫu nhiên) → đo bằng `p-value` và `FDR`.

*(Đây cũng chính là 2 trục của biểu đồ **Volcano plot** trong sinh tin học.)*

## 2. Thứ tự triển khai (Line-up không thể đảo ngược)

Theo nguyên tắc *Garbage In, Garbage Out* (đầu vào sai thì mọi phép toán phía sau sai theo):

1. **Làm sạch tín hiệu đo lường (`Type I`, `Type II`, chuẩn nội `IS`):** đảm bảo số liệu là tín hiệu thật, không phải nhiễu vật lý của máy `MS1` hay nền mẫu.
2. **Đo độ chênh lệch (`log2_fc`):** tính biên độ tăng/giảm của nhóm Bệnh so với nhóm Khỏe.
3. **Kiểm tra độ ngẫu nhiên (`t-test` → `p_raw`):** xem độ lệch có đủ rõ để loại trừ may rủi giữa các mẫu hay không.
4. **Lọc báo động giả khi test hàng loạt (`p.adjust(..., method = "BH")` → `FDR`):** siết lại ngưỡng tin cậy trước khi chốt danh sách ứng viên.

## 3. Các phương pháp & Ý nghĩa toán học

### 3.1. Suy luận đuôi acid béo (`Hex-Cer`)

Quy tắc: `Tổng − Khung sphingosine = Đuôi acid béo`. Khi `MS2` có mảnh chẩn đoán `m/z 264.3` (khung `18:1;O2`):

* `Hex-Cer 34:1;O2` → `34 − 18 = 16`, `1 − 1 = 0` → đuôi `16:0`.
* `Hex-Cer 36:2;O2` → `36 − 18 = 18`, `2 − 1 = 1` → đuôi `18:1` (`Hex-Cer 18:1;O2/18:1`).

### 3.2. Hiệu ứng đồng vị `Type I`

Carbon tự nhiên gồm khoảng `98.9%` ¹²C và `~1.1%` ¹³C. Đỉnh `M+0` (*monoisotopic peak*) là đỉnh của phân tử toàn ¹²C. Với phân tử có `k` nguyên tử carbon:

$$
P(\text{M+0}) \approx (0.989)^k
$$

Nhân lặp lại một số nhỏ hơn `1` làm xác suất giảm theo hàm mũ (`k = 20 → ~80.2%`, `k = 34 → ~68.7%`, `k = 60 → ~51.5%`). Phân tử càng dài, tín hiệu càng bị tản sang `M+1`, `M+2`.

### 3.3. Chồng lấp đồng vị `Type II`

Xảy ra khi 2 lipid khác nhau đè lên nhau trên `MS1` (ví dụ `[PC 32:1 + H + 13C2]+` chỉ lệch `[PC 32:0 + H]+` đúng `8.94 mDa` theo Köfeler et al., 2021). Xử lý bằng phép trừ ngược tuyến tính (*linear deconvolution*):

$$
I_{\text{thật}}(32:0) = I_{\text{đo}}(32:0) - r \times I(32:1)
$$

Trong đó `I` (*intensity*) là cường độ đo được, `r` là tỷ lệ lý thuyết `PC 32:1` rò rỉ sang `M+2`.

### 3.4. Sắc ký `HILIC` vs `RP-HPLC` và Chất chuẩn nội (`IS`)

* **`Matrix effect`:** tạp chất nền mẫu làm méo hiệu suất tạo ion `MS1`, thay đổi theo thời gian lưu (`RT`).
* **`IS`** (*Internal Standard*): chất chuẩn biết trước nồng độ pha vào từ đầu (tối thiểu `1 IS / lớp lipid` theo `[1]`).
* **`RP-HPLC`** tách theo đuôi kỵ nước → cùng lớp lipid bị rải nhiều `RT`, khó dùng `1 IS` bù chuẩn.
* **`HILIC`** tách theo đầu ưa nước → cả lớp lipid đi ra chung cửa sổ `RT` hẹp, hứng cùng *matrix effect* với `IS` → bù sai số chuẩn hơn.

### 3.5. Tại sao dùng `log2_fc` thay vì trừ hay chia thường?

* **Phép trừ (`Bệnh − Khỏe`):** bỏ qua quy mô nền (`10.000 → 10.500` khác xa `100 → 600` dù cùng `+500`).
* **Phép chia thô (`Bệnh / Khỏe`):** không đối xứng quanh `1` (tăng 4x là `4`, giảm 4x là `0.25`).
* **`log2(Bệnh / Khỏe)`:** vừa giữ ý nghĩa *gấp mấy lần*, vừa đối xứng quanh `0`:
  * `8` (tăng 8x) → `+3` | `4` (tăng 4x) → `+2` | `2` (tăng 2x) → `+1`
  * `1` (không đổi) → `0`
  * `0.5` (giảm 2x) → `-1` | `0.25` (giảm 4x) → `-2`
* **Mẹo nhớ:** `Bệnh < Khỏe` (giảm) → dấu **`-`**; `Bệnh > Khỏe` (tăng) → dấu **`+`**.

### 3.6. Đa kiểm định, `p_raw` và `FDR` (`BH`)

* **`p_raw` (*raw p-value*):** xác suất thấy độ lệch như vậy nếu thực tế 2 nhóm giống hệt nhau (trong phân tích thật được tính từ *t-test* cho từng lipid).
* **Bài toán `p >> n`:** test `600` lipid ở ngưỡng `p < 0.05` khi không có khác biệt thật vẫn kỳ vọng `600 × 0.05 = 30` báo động giả.
* **`FDR`** (*False Discovery Rate*): kiểm soát tỷ lệ sai trung bình trong danh sách kết quả giữ lại (vd: `FDR < 0.05` trên 40 lipid giữ lại → kỳ vọng tối đa khoảng `2` báo động giả).
* **Thuật toán `BH` (*Benjamini–Hochberg*):** xếp `m` giá trị `p_raw` từ nhỏ đến lớn (hạng `i = 1..m`), nhân hệ số phạt `m / i`:

$$
\text{FDR}_i = p_i \times \frac{m}{i}
$$

*(Hạng nhỏ nhất bị soi gắt nhất; giá trị > 1 chặn trần ở 1 và giữ thứ tự không giảm.)*

## 4. Áp dụng vào R (`scripts/00_week1_math_practice.R`)

### Kết quả Phần 1 (`log2_fc`)

| lipid | healthy | disease | fc | log2_fc |
| --- | ---: | ---: | ---: | ---: |
| Cer 18:1;O2/16:0 | 100 | 800 | 8.00 | 3 |
| PE 36:2 | 1000 | 250 | 0.25 | \-2 |
| PC 34:1 | 500 | 500 | 1.00 | 0 |
| SM 34:1 | 200 | 400 | 2.00 | 1 |

### Kết quả Phần 4 (`p.adjust(..., method = "BH")`)

| p_raw | Hệ số phạt `m / i` | FDR | Đánh giá (`< 0.05`) |
| ---: | :---: | ---: | --- |
| 0.001 | `6 / 1` | 0.006 | Giữ lại |
| 0.012 | `6 / 2` | 0.036 | Giữ lại |
| 0.035 | `6 / 3` | 0.070 | Loại |
| 0.048 | `6 / 4` | 0.072 | Loại |
| 0.250 | `6 / 5` | 0.300 | Loại |
| 0.720 | `6 / 6` | 0.720 | Loại |

### Cú pháp R đã dùng

| Cú pháp | Ý nghĩa |
| --- | --- |
| `<-` | Gán biến ở bên ngoài, lưu vào *Environment* |
| `=` | Gán giá trị cho tham số hoặc đặt tên cột **bên trong ngoặc hàm `(...)`** |
| `c(a, b, c)` | Gom nhiều phần tử cùng kiểu thành **vector** |
| `log2(x)` | Tính logarit cơ số 2 |
| `round(x, n)` | Làm tròn `x` đến `n` chữ số thập phân |
| `data.frame(...)` | Ghép các vector cùng độ dài thành bảng |
| `p.adjust(p_vals, method = "BH")` | Hiệu chỉnh `p-value` theo Benjamini–Hochberg (`FDR`) |

## 5. Vấn đề phát sinh & Rút kinh nghiệm

* **Lỗi `Error: object 'lipid' not found`:** con trỏ chỉ đặt ở dòng `data.frame(...)` nên R chưa chạy các dòng khai báo biến phía trên (*Environment is empty*). Cách xử lý: bôi đen cả khối rồi bấm `Ctrl + Enter`, hoặc bấm `Ctrl + Shift + Enter` để chạy toàn bộ file.
* **Vị trí lưu file:** đã chuyển `00_week1_math_practice.R` từ `notes/` về đúng `scripts/`.
* **Mạch học ưu tiên:** *Logic lý thuyết & "Tại sao?" → Cách triển khai → Chọn phương pháp → Học từng phương pháp (kèm ý nghĩa toán học) → Áp dụng vào đề tài (code R) → Xử lý vấn đề phát sinh → Rút kinh nghiệm & đóng gói.*