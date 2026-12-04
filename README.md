# Nhóm 7 — Tái hiện, Hiệu chỉnh và Mở rộng Bao & Kong (JCN 2009)

Đồ án cuối kỳ học phần **Mô phỏng Hệ thống Truyền thông** (Mã HP: `012012500803`), Trường Đại học Giao thông vận tải TP. Hồ Chí Minh (UTH).  
**Giảng viên hướng dẫn:** Võ Tấn Sang.  
**Bài báo gốc:** V. N. Q. Bao and H. Y. Kong, *"An exact closed-form expression for bit error rate of decode-and-forward relaying using selection combining over Rayleigh fading channels,"* *Journal of Communications and Networks*, vol. 11, no. 5, pp. 480–488, Oct. 2009. DOI: [10.1109/JCN.2009.6388392](https://doi.org/10.1109/JCN.2009.6388392).

## Thành viên thực hiện (Nhóm 7)

| STT | Họ và tên | MSSV | Vai trò |
| :-: | :--- | :---: | :--- |
| 1 | **Lê Thị Thương** | `051306014319` | **Nhóm trưởng** |
| 2 | Trần Phú Thiên | `051206005184` | Thành viên |
| 3 | Lê Thanh Tú | `049206004778` | Thành viên |
| 4 | Nguyễn Đình Minh Nhựt | `075206016135` | Thành viên |
| 5 | Bùi Đình Bảo | `066206006907` | Thành viên |

## Điểm nổi bật của gói hoàn chỉnh

1. **Hiệu chỉnh & kiểm chứng định lượng 3 vấn đề trong bản in gốc:**
   - **Hiệu chỉnh #1 ($M$-QAM):** đổi chỉ số $V_u, V_v$ thành $V_{l_1}, V_{l_2}$ trong (16), (17), (27) — kiểm chứng AWGN 4 dB (4 triệu ký hiệu MC).
   - **Hiệu chỉnh #2 ($M$-PSK):** đổi $\cos\theta_L^u$ thành $\sin\theta_L^u$ trong (24b) — khôi phục $\sum\Pr(\Theta_u)=1$ và QPSK $\equiv$ 4-QAM.
   - **Hiệu chỉnh #3 (Phụ lục V — $I_4$):** bổ sung chứng minh phản xạ $\theta'=\pi-\theta$ cho $\varphi\in(\pi/2,\pi)$ dùng trong (19), khớp `integral` $<10^{-15}$.
2. **Lõi giải tích $O(N)$ ổn định số học + MRC Laplace dạng tích:** dùng tích CDF $F_{\rm SC}(z)$ kết hợp `expm1` và cầu phương Gauss–Legendre, tránh hoàn toàn triệt tiêu số học ở đuôi 40 dB (độ dốc $6{,}98\approx 7$ tại BER $4{,}49\times 10^{-20}$, nơi khai triển đan dấu sai $9{,}66\times$).
3. **Tái hiện 100% Figs. 2–7 & 40/40 kiểm thử tự động** bằng MATLAB R2026b cơ bản (không cần bất kỳ Toolbox nào).
4. **4 thí nghiệm mở rộng & 2 chẩn đoán sâu:**
   - *Mở rộng 1:* Bản đồ số relay tối ưu $N^\star$ & điểm cắt chính xác (`10,71 / 15,22 / 20,07 / 27,28 dB`).
   - *Mở rộng 2:* CRC theo khung $L\in\{1,10,100\}$ có cả đường **bán giải tích** $F_i(L)=1-\mathbb{E}[(1-P_s(\gamma))^L]$ lẫn Monte Carlo fading khối (tổn thất $1{,}8$–$3{,}4$ dB tại $10^{-5}$).
   - *Mở rộng 3:* Kiểm chứng cỡ mẫu cố định 5 triệu ký hiệu lượng hóa thiên lệch âm $2$–$6{,}2\%$ của công thức (1) do ký hiệu phát chung (giảm sai khác 15 dB từ $5{,}91\,\mathrm{SE}\to 1{,}68\,\mathrm{SE}$ ở 4-PAM và $5{,}03\,\mathrm{SE}\to 0{,}13\,\mathrm{SE}$ ở 16-QAM).
   - *Mở rộng 4:* Vị trí đặt relay tối ưu $d\in(0,1)$ theo suy hao $d^{-\alpha}$, dẫn ra nghiệm đóng $d^*=[1+(Ac_1/c_2)^{1/(\alpha-1)}]^{-1} > 0{,}5$ (gần đích hơn nguồn, giảm BER tới $6{,}23\times$) và phát hiện vùng tối ưu đẩy thiên lệch PT. (1) lên $-6{,}08\%$ đến $-11{,}23\%$.
   - *Chẩn đoán Fig. 6 & 40 dB:* Tách phần dịch ngang $+6{,}99$ dB khỏi hiệu ứng phân tán độ lợi ($1{,}171\times$–$1{,}359\times$).

## Tài liệu chính (PDF biên dịch sẵn)

- [Báo cáo Đồ án cuối kỳ đầy đủ — Tiếng Việt (37 trang)](report/main.pdf)
- [Bài báo chuẩn IEEE — Tiếng Việt (11 trang)](report/ieee/paper.pdf)
- [IEEE-style Paper — English (11 pages)](report/ieee_en/paper.pdf)
- [Slide bảo vệ Beamer 16:9 (12 trang)](report/slides/defense.pdf)

## Cấu trúc thư mục

```text
UTH-MPHTTT-GROUP7-DF-Relaying-SC/
├── run_all.m                    # Kịch bản chạy toàn bộ tái hiện & mở rộng
├── matlab/                      # Toàn bộ lõi giải tích, MC, kiểm tra công thức, vẽ hình & xuất bảng
├── tests/check_project.m        # 40 kiểm thử tự động (40/40 đạt)
├── results/
│   ├── data/                    # Toàn bộ dữ liệu CSV kèm seed, số lỗi, số khung, SE
│   └── figures/                 # Hình vector PDF & ảnh PNG 300 dpi
└── report/
    ├── main.tex / main.pdf      # Báo cáo đồ án đầy đủ (37 trang, Tiếng Việt)
    ├── chapters/                # 8 chương LaTeX mô-đun
    ├── tables/                  # Bảng LaTeX sinh tự động từ MATLAB
    ├── ieee/                    # Bài báo IEEE Tiếng Việt (paper.tex / paper.pdf, 11 trang)
    ├── ieee_en/                 # Bài báo IEEE Tiếng Anh (paper.tex / paper.pdf, 11 trang)
    └── slides/                  # Slide bảo vệ 16:9 Beamer (defense.tex / defense.pdf, 12 trang)
```

## Hướng dẫn chạy nhanh trên MATLAB R2026b

```matlab
addpath('matlab', 'tests');
check_project          % Chạy 40 kiểm thử tự động (~20 giây)
run_all('plot')        % Dựng lại nhanh toàn bộ hình từ CSV đã lưu
run_all('quick')       % Chạy nhanh lưới thưa để xác minh mô phỏng
run_all('full')        % Tái lập đầy đủ toàn bộ Figs. 2-7 & Mở rộng 1-4
build_all_derived      % Cập nhật toàn bộ bảng LaTeX và hình mở rộng
```
