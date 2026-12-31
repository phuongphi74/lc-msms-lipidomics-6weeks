# Bài thực hành R Tuần 1: Toán học & Thống kê cơ bản cho Lipidomics
# Lưu ý: Dấu `<-` nghĩa là "gán giá trị bên phải vào tên biến bên trái"
#        Hàm `c(...)` dùng để gom nhiều số/chữ thành 1 danh sách (vector)

# --- PHẦN 1: Tính log2 Fold-Change (đối xứng tăng/giảm) ---
lipid <- c("Cer 18:1;02/16:0", "PE 36:2", "PC 34:1", "SM 34:1")
healthy <- c(100,1000,500,200)
disease <- c (800,250,500,400)
fc <- disease / healthy # "fc" là fold-change - chỗ này là chia từng cặp bệnh/khỏe
log2_fc <- log2(fc) # lấylogarit cơ số 2 của fc 
data.frame(lipid,healthy,disease,fc,log2_fc)


# --- PHẦN 2: Hiệu ứng đồng vị Type I (xác suất đỉnh M+0) ---
k <- c(20,34,60) #Số nguyên tử Carbon (C)
prob_m0 <- 0.989^k # Nhân 0.989 lặp lại k lần
data.frame(carbon = k, pct_M0 = round(prob_m0 * 100, 1))
# rút ra nhận định: k càng lớn, % tín hiệu còn lại ở đỉnh M+0 càng tụt

#--- Phần 3: Khử chồng lấp đồng vị Type II (trừ ngược tuyến tính)---
# bảng chất sẽ có những đồng vị của một nguyên tử trong A vô tình lại băng với tổng khối lượng ptu của chất B, nên khi dù là bằng khối lượng nhngw phải tính toán thêm để xác định
# Công thức tính: I_{thật} = I{đo được} - r* I{có thể rò rỉ}
# trong đó I (intensity) là cường độ tín hiệu đo được, còn r là tỷ lệ phần trăm lý thuyết mà chất giả có thể rò rỉ sang đỉnh khác
i_measured_32_0 <-500
i_32_1 <- 1000
r <- 0.05

i_true_32_0 <- i_measured_32_0 - r*i_32_1
i_true_32_0 # Dự đoán đáp án là 450

# --- PHẦN 4: Hiệu chỉnh đa kiểm định FDR (Benjamini-Hochberg) ---
# Giả sử có 6 lipid với các giá trị p-value thô khác nhau:
p_vals <- c(0.001, 0.012,0.035,0.048,0.250,0.720)
fdr_vals <- p.adjust(p_vals, method = "BH")

data.frame(p_raw = p_vals, FDR = round(fdr_vals,4))