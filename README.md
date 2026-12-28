# isinghard-lab

Census chính xác (exact `Fraction`, thư viện chuẩn thuần) về cơ chế
ẩn instance permanent/hafnian trong động lực học spin Ising ở thời
gian ngắn đa thức, lấy cảm hứng từ arXiv:2612.40968 *"Approximate
Sampling Hardness of Ising Spin Dynamics at Polynomially Short
Times"* (Minhyeok Kang, Joonsuk Huh; nộp 24/12/2026).

> Chỉ đọc abstract. Abstract nói: độ cứng lấy mẫu xấp xỉ có điều
> kiện của động lực học Ising ở thời gian ngắn đa thức, trung bình
> trên coupling Gaussian i.i.d. thực. Với 2n spin bắt đầu all-up,
> xác suất đầu ra đã rescale của trạng thái có m spin down ở mỗi
> nhóm (trường hợp hai phía cân bằng) hoặc 2m spin down (trường hợp
> tổng quát), tại t = O((mn)^(−1/2)), ước lượng bình phương
> permanent hoặc bình phương hafnian tương ứng, với sai số cộng
> bằng một hằng số phần của trung bình. Dưới biến thể giả thuyết
> permanent-of-Gaussians với kích thước ma trận rút đều từ một cửa
> sổ, giả thuyết anticoncentration và các bản hafnian tương ứng,
> một sampler cổ điển hiệu quả trong khoảng cách biến thiên toàn
> phần nghịch đảo đa thức sẽ làm sụp đổ hệ phân cấp đa thức xuống
> mức ba. Instance khó được ẩn trong các trạng thái với m thuộc một
> cửa sổ, và xác suất rơi vào cửa sổ bị chặn dưới bởi hằng số
> không phụ thuộc kích thước hệ với phần lớn coupling, qua trung
> bình và phương sai của tổng bình phương trên mọi ma trận con cùng
> kích thước. Lab này **không** tái lập chứng minh gốc.

## Mô hình tự hình thức hoá

- **Census dấu thay Gaussian**: coupling ±1 (Rademacher) liệt kê
  toàn bộ — permanent m ≤ 4 (65536 ma trận), hafnian ma trận đối
  xứng 2m ≤ 6 (32768 ma trận). Moment Gaussian thật tính riêng
  bằng công thức Wick exact để đối chiếu.
- **Tổng ma trận con**: S = Σ Per(B)² trên mọi ma trận con m×m của
  ma trận dấu n×n (n = 4), census toàn bộ: trung bình, phương sai
  tương đối, tỉ lệ S ≥ trung bình/2 so chặn Paley–Zygmund.
- **Khối lượng số hạng dẫn đầu**: lớp m spin lật mỗi nhóm có
  C(n,m)² kết quả, mỗi kết quả xác suất dẫn đầu t^(2m)·Per²,
  E[Per²] = m!, đặt λ = n²t². Chia lại (rescaling) rồi đo tỉ lệ
  khối lượng trong cửa sổ |m − λ| ≤ √λ. Thang t = (mn)^(−1/2) khớp
  cửa sổ khi m ≈ √n, tức n = m₀², λ = m₀.
- **Ẩn instance trước sampler TV**: sampler sai lệch ε theo biến
  thiên toàn phần; chặn Markov trên tỉ lệ kết quả trong cửa sổ bị
  sai hơn nửa xác suất trung bình của cửa sổ.
- **Chi phí permanent**: Ryser m·2^m so m!; số kết quả hai phía
  C(n,m)² so tổng quát C(2n,2m).

## Phát hiện chính (exact, trừ chỗ ghi float)

- **E[Per²] = m! và E[Haf²] = (2m−1)!! đúng cả census dấu lẫn
  Gaussian** — trung bình không phân biệt hai phân phối, nhưng
  moment bốn thì có: tỉ lệ E[Per⁴]/E[Per²]² của dấu là
  1, 2, 8/3, 11/3 (m = 1..4), của Gaussian là 3, 6, 10 (m = 1..3).
  Anticoncentration khó hơn hẳn ở Gaussian — đó là chỗ giả thuyết
  phải gánh.
- **Hafnian dấu không bao giờ bằng 0** (m ≤ 3 census): tổng của
  (2m−1)!! số ±1, số hạng lẻ nên tổng luôn lẻ. Permanent dấu thì
  bằng 0 với tỉ lệ 1/2 (m = 2), 0 (m = 3, phân phối chỉ ±2, ±6),
  21/64 ≈ 32,8% (m = 4) — chẵn lẻ của m quyết định.
- **Tổng ma trận con tập trung mạnh khi m < n**: n = 4, phương sai
  tương đối 0 (m = 1), 1/36 (m = 2), 7/24 (m = 3) và S ≥ trung
  bình/2 trong 100% census; nhưng m = n = 4 phương sai tương đối
  nhảy 8/3 và chỉ 43/64 đạt nửa trung bình. Cửa sổ m ≪ n chính là
  vùng tập trung — khớp vai trò của nó trong abstract.
- **Cửa sổ giữ tỉ lệ hằng số dọc thang √n**: n = m₀², λ = m₀, tỉ lệ
  khối lượng dẫn đầu trong cửa sổ |m − m₀| ≤ √m₀ là 0,61–0,81
  (m₀ = 2..25), không tụt về 0 khi hệ lớn — nhưng mode luôn nằm
  dưới tâm cửa sổ (m₀ = 25: mode 23) vì hệ số hữu hạn (1 − m/n)².
- **Lệch thang thì cửa sổ sụp**: λ = 9 cố định, n = 8 tỉ lệ chỉ
  0,029, phải n = 128 mới lên 0,770; λ = 1 thì ngược lại tụt dần
  0,968 → 0,924 khi n tăng. Cửa sổ chỉ "đúng chỗ" khi λ khớp thang
  của hệ.
- **Tổng khối lượng dẫn đầu chưa rescale vượt xa 1** — rescaling
  trong abstract không phải trang trí: số hạng dẫn đầu từng lớp
  cộng lại không phải phân phối xác suất.
- **Sampler TV ε = 1/n² gần như không chạm được instance ẩn**:
  tỉ lệ kết quả trong cửa sổ bị sai hơn nửa trung bình ≤ 1/1875
  ≈ 0,05% ở n = 100 (cửa sổ giữ 3/4 khối lượng), ≤ 1/30000 ở
  n = 400. Ẩn trong C(n,m)² kết quả (n = 100, m = 10: ≈ 3,0×10²⁹
  kết quả, xác suất trung bình mỗi kết quả ≈ 3,6×10⁻²⁴, float).
- **Ryser thắng giai thừa từ m = 10** (m!/m2^m = 354; m = 20:
  ≈ 1,16×10¹¹) nhưng vẫn mũ — permanent là nút thắt thật.
- **Trường hợp tổng quát nhiều kết quả hơn hai phía**: C(2n,2m)/
  C(n,m)² = 2,39 (n = 10, m = 2) → 5,39 (n = 100, m = 10), hafnian
  ẩn trong không gian kết quả rộng hơn.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test
python3 -m benchmarks.bench             # 10 bảng census
```

## English summary

Exact-`Fraction`, standard-library-only census of the
permanent/hafnian hiding mechanism behind short-time Ising spin
dynamics sampling hardness (arXiv:2612.40968, abstract only).
Sign-matrix censuses give E[Per²] = m! and E[Haf²] = (2m−1)!!,
matching Gaussian means, but Gaussian fourth-moment ratios
(3, 6, 10) far exceed sign ones (1, 2, 8/3, 11/3) — where
anticoncentration must do the work. Submatrix square-sums
concentrate for m < n (relative variance 1/36 at n=4, m=2) and
break at m = n (8/3). Along the √n scaling the hiding window
keeps a constant share (0.61–0.81) of leading-order mass, and a
TV-ε sampler can corrupt at most ~1/1875 of window outcomes at
n = 100, ε = 1/n².

## Giấy phép

MIT — xem `LICENSE`.
