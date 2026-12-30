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

