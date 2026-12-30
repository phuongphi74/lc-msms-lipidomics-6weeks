# Week 01 Notes — Lipidomics Foundations & LIPID MAPS Identification

> Nhật ký học tập và các câu hỏi phản biện trong Tuần 01 (`LC-MS/MS Lipidomics — 6-Week Self-Study`).

## 1. Bức tranh tổng quan: 4 khái niệm nền tảng
- **Lipidomics**: Đo và phân tích toàn bộ hệ lipid (`PC`, `PE`, `TG`, `SM`, `Cer`, ...) trong mẫu sinh học để theo dõi biến đổi theo trạng thái sinh lý / bệnh lý.
- **LC-MS/MS** (*Liquid Chromatography – Tandem Mass Spectrometry*):
  1. **LC** (Sắc ký lỏng): Tách các lipid đi ra khỏi cột vào các thời điểm khác nhau (**RT** — *Retention Time*).
  2. **MS1** (Khối phổ lần 1): Cân tỷ lệ khối lượng/điện tích (`m/z`) của ion lipid nguyên vẹn.
  3. **MS2 / MS/MS** (Khối phổ nối tiếp lần 2): Bắn vỡ ion tiền chất để thu phổ mảnh vỡ đặc trưng ("dấu vân tay cấu trúc").
- **Metadata**: Bảng nhãn mô tả từng mẫu/file phổ (nhóm bệnh/chứng, QC, blank, ngày chạy). Thiếu metadata vẫn vẽ được phổ riêng lẻ (TIC/BPC) nhưng **không** so sánh thống kê giữa các nhóm được.
- **Bibliography**: Danh mục tài liệu khoa học chuẩn (tác giả, năm, tạp chí, DOI/URL, ghi chú).

## 2. Năm nhóm lipid phổ biến & Cấu trúc `PC 34:1`
| Ký hiệu | Tên đầy đủ | Vai trò chính |
| :--- | :--- | :--- |
| **PC** | Phosphatidylcholine | Cấu tạo màng kép phospholipid |
| **PE** | Phosphatidylethanolamine | Cấu tạo màng; tỷ lệ PC/PE liên quan sức khỏe gan/màng |
| **TG** | Triglyceride | Dự trữ năng lượng (1 glycerol + 3 acid béo) |
| **SM** | Sphingomyelin | Cấu trúc màng, giàu ở tế bào thần kinh |
| **Cer** | Ceramide | Tín hiệu tế bào (stress chuyển hóa, viêm, apoptosis) |

**Giải mã `PC 34:1` (`PC 16:0/18:1(9Z)` vs `PC 18:1(9Z)/16:0`):**
- Khung giữa là **1 phân tử glycerol gồm 3 carbon** (`sn-1`, `sn-2`, `sn-3`).
- `sn-3`: gắn nhóm đầu **phosphocholine** (`phosphate` + `choline`) → định danh lớp **`PC`**.
- Hai đuôi acid béo:
  - `16:0` (acid palmitic): 16 carbon, 0 nối đôi (mạch thẳng, no).
  - `18:1(9Z)` (acid oleic): 18 carbon, 1 nối đôi *cis* (tạo chỗ gấp khúc).
- Tổng hai đuôi: `16 + 18 = 34` carbon, `0 + 1 = 1` nối đôi → **`PC 34:1`**.
- **Quy ước dấu nối (Liebisch et al., 2020):**
  - `_` (`PC 16:0_18:1`): biết 2 đuôi nhưng **chưa biết** vị trí `sn-1`/`sn-2`.
  - `/` (`PC 16:0/18:1`): đã **chứng minh rõ** đuôi nào gắn ở `sn-1`, đuôi nào ở `sn-2`.

## 3. Nhật ký câu hỏi tò mò & Giải đáp (Quy trình LIPID MAPS — Liebisch et al., 2020)
Tham khảo hình gốc truy cập mở: [PMC7707175 — Liebisch et al. (2020), *J Lipid Res*](https://pmc.ncbi.nlm.nih.gov/articles/PMC7707175/).

### Q1. Làm sao biết mảnh rụng `162.1 Da` là vòng đường 6C (*hexose*) chứ không phải nhóm lẻ?
- Đường 6C (`C6H12O6`) nặng `180.06 Da` (`Da` = *Dalton*). Khi nối vào Ceramide mất `1 H2O` (`18.01 Da`).
- Vào buồng va chạm, vòng đường rụng ở dạng mất nước không mang điện (**`NL`** = *Neutral Loss*): `180.06 - 18.01 = 162.05 Da` (máy phân giải thấp làm tròn `162.1 Da`).
- `162 Da` là mã nhận diện cố định của 1 gốc đường *hexose* (tương tự `18 Da` = `H2O`, `44 Da` = `CO2`).

### Q2. Làm sao suy ra `34:1;O2`?
- Không suy từ `162.1 Da`. Suy từ phần còn lại sau khi rụng đường (`m/z 538.5` = Ceramide).
- Mỗi nhóm `-CH2-` nặng `14.016 Da`; mỗi nối đôi `C=C` mất 2 H nên nhẹ đi `2.016 Da`. Phần mềm (vd: MS-DIAL) tự giải công thức khối lượng.

### Q3. Hàng 2 (đo `700.5722`) là phương pháp mới hay vẫn là MS1/MS2?
- Vẫn là quy trình MS1 + MS2, nhưng đổi sang máy **HRMS** (*High-Resolution Mass Spectrometry*, vd: Orbitrap, Q-TOF) thay cho máy phân giải thấp (**QQQ** = *Triple Quadrupole*). Đo 4 số lẻ giúp chốt **công thức nguyên tố** duy nhất.

### Q4. Có bảng chuẩn cho `m/z 264.3` không & công thức suy đuôi còn lại?
- Có các thư viện phổ chuẩn (**LIPID MAPS**, **MassBank**, **GNPS**, **MS-DIAL**) lưu **diagnostic fragment ion** (*ion mảnh chẩn đoán*):
  - `m/z 184.1` → mảnh đầu **phosphocholine** (**PC**, **SM**).
  - `m/z 264.3` → mảnh khung **sphingosine `18:1;O2`**.
- Phép suy luận (`DB` = *Double Bonds* — số nối đôi):
  - `C còn lại = 34 - 18 = 16`
  - `DB còn lại = 1 - 1 = 0` → đuôi acid béo còn lại là **`16:0`** → **`Hex-Cer 18:1;O2/16:0`**.

### Q5. Nguyên tắc chọn pha tĩnh / pha động trong **HILIC**?
- **RP-LC** (*Reversed-Phase LC*, cột `C18` kỵ nước): tách tốt chiều dài đuôi béo, nhưng `Glc-Cer` và `Gal-Cer` có đuôi béo giống hệt nhau nên khó tách.
- **HILIC** (*Hydrophilic Interaction Liquid Chromatography*): dùng **pha tĩnh ưa nước** (*silica*/*amide*) và **pha động** ban đầu giàu dung môi hữu cơ (`ACN` = *acetonitrile*) ít nước → đầu đường ưa nước bám vào màng nước mỏng trên hạt cột rồi tăng dần % nước để rửa giải ở **RT** khác nhau.

### Q6. Có phải lúc nào cũng dùng khí ozone (**OzID**)?
- **Không.** Nghiên cứu thường quy hiếm khi dùng **OzID** (*Ozone-Induced Dissociation*) vì đòi hỏi gắn thêm bộ nạp khí `O3` đắt tiền.
- Chỉ dùng `OzID`, **Paternò–Büchi (`PB`)**, hoặc **UVPD** (*Ultraviolet Photodissociation*) khi thật sự cần chốt vị trí chính xác của nối đôi `C=C` (vd: đồng phân omega-3 vs omega-6).

## 4. Góc nhìn Data Science, Toán Thống kê & Khoa học Máy tính
- **Data Science:** Bảng cường độ là ma trận $X$ kích thước $n \times p$ ($n$ mẫu × $p$ lipid), thường gặp dữ liệu chiều cao **$p \gg n$** dễ bị *overfitting*.
- **Toán Thống kê:**
  - Biến đổi **`log2`**: giúp dữ liệu lệch phải cân đối hơn và biến *fold-change* thành phép trừ (`2x → +1`, `0.5x → -1`).
  - Đa kiểm định (**FDR** — *False Discovery Rate*): test 500 lipid ở `p < 0.05` có thể sinh ~25 báo động giả nếu không hiệu chỉnh.
- **Khoa học Máy tính:** Tên chuẩn (`PC 34:1`) là chuỗi có cấu trúc (*structured string*) dễ *parse* tự động; luôn giữ khóa định danh duy nhất (*unique key*) sạch sẽ khi nối bảng với `metadata`.
