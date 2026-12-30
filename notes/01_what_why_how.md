# Bài đọc \[1\] — What / Why / How: Köfeler et al. (2021)

> **Trích dẫn chuẩn:** Köfeler HC, Ahrends R, Baker ES, Ekroos K, Han X, Hoffmann N, Holčapek M, Wenk MR, Liebisch G. (2021). *Recommendations for good practice in MS-based lipidomics*. *Journal of Lipid Research*, 62:100138. DOI: `10.1016/j.jlr.2021.100138` | Truy cập mở: [PMC8585648](https://pmc.ncbi.nlm.nih.gov/articles/PMC8585648/).

---

## 1. WHAT — Bài báo này nói về cái gì?

Đây là bài **tổng quan chuẩn mực (guideline/review)** do **LSI** (*Lipidomics Standards Initiative* — Sáng kiến Chuẩn hóa Lipidomics) thuộc **ILS** (*International Lipidomics Society* — Hiệp hội Lipidomics Quốc tế) soạn thảo. Bài báo **không** phải một công thức phòng lab từng bước (step-by-step protocol) cho một loại bệnh cụ thể, mà là bản đồ thực hành tốt nhất (best practices), kèm ưu/nhược điểm và **các bẫy sai số thường gặp (pitfalls)** trên toàn bộ quy trình lipidomics dùng khối phổ **ESI** (*Electrospray Ionization* — ion hóa phun điện tử, chiếm hơn 2/3 bài báo lipidomics từ 2010).

Thông điệp cốt lõi xuyên suốt bài:

> *"Report only what is experimentally proven, and clearly state where assumptions were made."* (Chỉ báo cáo những gì được chứng minh bằng thực nghiệm, và nêu rõ chỗ nào đang dùng giả định.)

6 chặng lớn bài báo bao phủ:

1. **Tiền phân tích & chuẩn bị mẫu (Preanalytics & sample preparation):** bảo quản mẫu ở `-80°C` / nitơ lỏng, chiết tách lipid (Folch, Bligh & Dyer, MTBE, hoặc chiết đơn pha).
2. **Đo khối phổ không tách cột — Direct Infusion / Shotgun MS:** bơm trực tiếp dịch chiết vào máy **QqQ** (*Triple Quadrupole*) hoặc **Orbitrap** độ phân giải cao.
3. **Đo khối phổ có tách — Separation-MS:** kết hợp sắc ký (**RP-HPLC** — sắc ký lỏng đảo pha; **HILIC** — sắc ký tương tác ưa nước; **UHPSFC** — sắc ký lỏng siêu tới hạn) hoặc **IMS** (*Ion Mobility Spectrometry* — đo độ linh động ion trong pha khí).
4. **Định danh lipid (Lipid identification):** phân cấp chú thích theo bằng chứng phổ, dùng **LCF** (*Lipid Class-specific Fragment* — mảnh đặc trưng của nhóm lipid) và mảnh của từng đuôi acid béo.
5. **Định lượng (Quantification):** dùng **IS** (*Internal Standard* — chất chuẩn nội), hiệu chỉnh hiệu ứng nền mẫu (*matrix effect*) và **hiệu ứng đồng vị Type I / Type II**.
6. **Báo cáo dữ liệu (Data reporting):** dùng định dạng chuẩn mở **`mzTab-M`** để máy và người đều đọc được.

---

## 2. WHY — Tại sao cần đọc bài này ngay Tuần 01?

* **Hiểu nguồn gốc chất lượng dữ liệu trước khi code:** Code R/Python có xịn đến đâu nhưng mẫu bị phân hủy, thiếu **IS**, hoặc định danh nhầm do trùng đồng vị thì kết quả đầu ra vẫn sai ("garbage in, garbage out").
* **Tránh bẫy định danh nhầm (misidentification):** Ví dụ:
  * **Đồng phân (isomeric overlap):** `PC 33:1` và `PE 36:1` có **cùng công thức tổng** → trùng `m/z` ở MS1 (chế độ ion dương), bắt buộc cần MS2 (**LCF**) để tách.
  * **Đồng khối (isobaric overlap):** `PE O-35:1` (`m/z 716.5600`) và `PE 34:1` (`m/z 716.5236`) khác nhau rất nhỏ → máy phân giải thấp không tách được.
  * **Chồng lấp đồng vị Type II (Type II isotopic overlap):** Đỉnh đồng vị `M+2` (chứa 2 nguyên tử `13C`) của phân tử có thêm 1 nối đôi (vd: `[PC 32:1 + H + 13C2]+`) lệch đỉnh đơn đồng vị `M+0` của `[PC 32:0 + H]+` chỉ **`8.94 mDa`** (`mDa` = milliDalton, phần nghìn Dalton).
* **Nền tảng cho Tuần 04 & 05:** Giúp hiểu rõ vì sao **bắt buộc** phải có mẫu trắng (**blank** — kiểm soát nhiễm nền như acid palmitic/stearic), chất chuẩn nội (**IS** — ít nhất 1 chất ngoại sinh cho mỗi lớp lipid), và hiệu chỉnh đồng vị trước khi so sánh giữa nhóm bệnh/chứng.

---

## 3. HOW — Áp dụng vào quy trình & dự án của mình ra sao?

| Chặng | Thực hành tốt (Good Practice) | Ứng dụng trong dự án 6 tuần |
| :--- | :--- | :--- |
| **Chuẩn bị mẫu** | Cấp đông nhanh (`-80°C`/nitơ lỏng); thêm **IS** *trước* khi chiết; chọn phương pháp chiết phù hợp (Folch cho lipid không phân cực như `TG`; Bligh & Dyer/acid hóa cho lipid phân cực như `LPA`, `S1P`). | Kiểm tra metadata của Dataset A/B xem mẫu là loại gì, chiết kiểu nào, có thêm **IS** và **blank** không. |
| **Chọn nền tảng đo** | **Shotgun/Direct infusion** ổn định ion hóa (cần ít IS hơn, nhưng dễ bị *ion suppression* và mất **RT**); **RP-HPLC** tách tốt theo đuôi béo (nhiều đồng phân tách được); **HILIC** gom cả lớp lipid vào 1 cửa sổ **RT** hẹp (tiện định lượng bằng 1 IS/lớp). | Tuần 02–03: ghi rõ Dataset đang dùng chế độ tách nào (RP hay HILIC) để đọc đúng **RT** (*Retention Time* — thời gian lưu). |
| **Định danh phân cấp** | Chỉ gắn nhãn sâu đến mức bằng chứng MS hỗ trợ: có **LCF** → cấp loài (`PE 34:1`); thêm mảnh đuôi → cấp phân tử (`PE 16:0_18:1`); chứng minh được `sn-1/sn-2` → mới dùng dấu `/`. | Tuần 04: kiểm tra quy tắc đặt tên khi dùng **MS-DIAL** và đối chiếu bảng quy ước \[2\] Liebisch et al. (2020). |
| **Định lượng & QC** | Hiệu chỉnh **Type I** (phân tử càng nhiều C thì tỷ lệ đỉnh `M+0` càng giảm) và **Type II** (chồng lấp `M+2` lên `M+0`); kiểm tra **blank** để loại nền nhiễu; báo cáo bằng **nồng độ mol** khi làm nghiên cứu lâm sàng/validation. | Tuần 05: đưa bước lọc **blank ratio**, **missingness**, và **pooled-QC CV** vào `scripts/05_qc.R`. |
| **Báo cáo chuẩn** | Dùng tên viết tắt chuẩn và định dạng bảng mở **`mzTab-M`** (được MS-DIAL 4, MZmine 3, GNPS, MetaboAnalyst hỗ trợ), nộp dữ liệu thô + metadata lên kho công cộng (vd: **MetaboLights**). | Tuần 06: xuất bảng kết quả sạch, có metadata, đơn vị rõ ràng và giải thích các giả định/hạn chế. |

---

## 4. Giải nghĩa ký hiệu & từ viết tắt mới trong Bài \[1\]

* **ESI** (*Electrospray Ionization*): ion hóa phun điện tử — biến lipid trong dung dịch thành ion để máy khối phổ cân được.
* **LSI / ILS**: Sáng kiến Chuẩn hóa Lipidomics / Hiệp hội Lipidomics Quốc tế.
* **IS** (*Internal Standard*): chất chuẩn nội — chất lipid không có sẵn trong mẫu tự nhiên (hoặc đánh dấu đồng vị bền), thêm vào từ đầu với lượng đã biết để bù hao hụt chiết và *matrix effect*.
* **Matrix effect** (hiệu ứng nền mẫu): các chất đi kèm trong mẫu (muối, protein, lipid khác) làm tăng hoặc giảm khả năng ion hóa của lipid cần đo.
* **Ion suppression** (ức chế ion): một dạng *matrix effect*, các phân tử quá nhiều hoặc dễ tích điện chiếm mất chỗ bay hơi, làm tín hiệu lipid nhỏ bị yếu hoặc mất hẳn.
* **LCF** (*Lipid Class-specific Fragment*): mảnh phổ đặc trưng chỉ sinh ra từ nhóm đầu của lớp lipid (vd: `m/z 184` cho `PC`/`SM`).
* **ppm** (*parts per million*): phần triệu — thước đo độ chính xác khối lượng (máy **Orbitrap** đạt `< 3 ppm`).
* **mDa** (*milliDalton*): `1/1000` Dalton (`Da`), thước đo độ chênh khối lượng rất nhỏ.
* **SRM** (*Selected Reaction Monitoring*): chế độ đo theo dõi phản ứng chọn lọc trên máy **QqQ** (chỉ rình cặp ion mẹ → ion con định sẵn).
* **IMS** (*Ion Mobility Spectrometry*): sắc ký linh động ion — tách thêm một chiều theo kích thước/hình dạng ion trong pha khí (cho thông số **CCS** — *Collision Cross Section*).
* **SPE** (*Solid Phase Extraction*): chiết pha rắn — dùng cột lọc nhỏ để làm giàu nhóm lipid hàm lượng thấp.
* **LPA / S1P**: *lysophosphatidic acid* / *sphingosine-1-phosphate* — các lipid tín hiệu rất dễ biến đổi ngay sau khi lấy máu.
* **mzTab-M**: định dạng bảng chuẩn mở (dạng tab-delimited) để lưu trữ metadata, đặc trưng MS và bằng chứng định danh lipid.

---

## 5. Góc nhìn Data Science, Toán Thống kê & Khoa học Máy tính

* **Toán & Thống kê — Hiệu ứng đồng vị (`Type I` & `Type II`):**
  * Mỗi nguyên tử carbon trong tự nhiên có \~`1.1%` là `13C`. Với phân tử có $k$ nguyên tử carbon, xác suất cả phân tử đều là `12C` (đỉnh `M+0`) giảm theo hàm mũ $(0.989)^k$. Do đó `TG 60:x` bị "tản" tín hiệu sang `M+1`, `M+2` nhiều hơn hẳn `TG 40:x` → cần nhân hệ số hiệu chỉnh dựa trên phân bố nhị thức/tổ hợp đồng vị.
  * Ở `Type II`, đỉnh `M+0` của `PC 32:0` thực chất là hỗn hợp tín hiệu: `Tín hiệu đo = Tín hiệu thật(PC 32:0) + r × Tín hiệu(PC 32:1)` — bản chất là giải một **hệ phương trình tuyến tính tam giác** (*deconvolution*) nếu máy không đủ độ phân giải tách `8.94 mDa`.
* **Data Science — Bias & Variance trong phép đo:**
  * *Matrix effect* và *drift* theo thời gian chạy máy là **sai số hệ thống (systematic bias)** → khử bằng **IS** và QC chuẩn hóa.
  * Ngược lại, **blank** giúp phát hiện **tín hiệu nền giả (false positive features)** trước khi đưa ma trận vào mô hình ML hay kiểm định thống kê.
* **Khoa học Máy tính — Chuẩn hóa Schema & Interoperability:**
  * Định dạng **`mzTab-M`** tương tự một **schema dữ liệu chuẩn** giúp nối liền các công cụ khác nhau (MS-DIAL → MetaboAnalyst / R) mà không bị lỗi mã hóa ký tự hay mất thông tin định danh (không phải tự viết regex vá víu cho từng "phương ngữ" tên lipid).

---

## 6. Ghi chú hạn chế (Limitations) cần nhớ

* Bài báo **không** cung cấp công thức thao tác phòng lab chi tiết từng ml dung môi cho từng loại mô/máu riêng lẻ.
* Chưa đề cập sâu đến **MALDI** (*MS imaging*) hay **GC-MS** (phân tích sterol/acid béo bay hơi).
* Đọc song song với **\[2\] Liebisch et al. (2020)** (chuẩn ký hiệu viết tắt) và **\[3\] LSI Minimal Reporting Checklist** (danh mục kiểm tra trước khi báo cáo).