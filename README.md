# discretetv-lab — Biến thiên toàn phần rời rạc của histogram đa thức thưa

Lab census chính xác (exact arithmetic) cho bài toán ném `N` bóng có nhãn
độc lập, đều vào `n` ô xếp thành hàng. Với occupancy `x_1..x_n`, đặt

- `d = sum_i |x_{i+1} - x_i|` — biến thiên toàn phần rời rạc (discrete
  total variation) của histogram;
- `defect = 2N - d` — độ hụt so với trần `2N`.

**Nguồn cảm hứng (chỉ đọc abstract):** Neven Elezović, *Exact moments of
discrete total variation in sparse multinomial histograms*,
arXiv:2612.39104 (nộp 23/12/2026), https://arxiv.org/abs/2612.39104. Theo
abstract: khi `n > N`, xác suất từng giá trị của defect là đa thức theo
`1/n`, hệ số dẫn đầu tại defect chẵn dương là số Lah không dấu; với mọi
`n`, mean/moment hai/variance của `d` là đa thức theo `1/n` bậc đúng
`N`/`N`/`2N`, hệ số của mean gắn với số Catalan, hệ số dẫn đầu của
variance (sai khác dấu và hệ số chỉ phụ thuộc `N`) là bình phương một số
Catalan; từ bậc hai trở đi mỗi hệ số của moment hai, ngoài một hệ số nhị
thức và thừa số 8, là đa thức bậc hai nguyên theo `N`.

> **Lab này không đọc toàn văn và không tái lập chứng minh của tác giả**
> (Poissonization + nghịch đảo hệ số). Lab tự định nghĩa mô hình đúng như
> abstract mô tả, đếm exact bằng DP trên từng ô (chọn bóng cho ô hiện tại
> nhân hệ số nhị thức, tổng số cách gán `n^N`), nội suy hữu tỉ theo
> `x = 1/n` và kiểm chứng các khẳng định cấu trúc trên census hữu hạn.
> Nó minh họa cơ chế, không thay thế chứng minh của bài báo.

## Mô hình tự định nghĩa

- Phân phối exact của `d` bằng DP `(số bóng đã dùng, occupancy ô trước, d)`
  với trọng số `C(còn lại, x)`; đối chiếu brute-force `n^N` cách gán ở
  quy mô nhỏ.
- Đa thức theo `x = 1/n`: mean/moment hai khớp bậc `N`, variance bậc
  `2N` (nội suy tại các `n` nhỏ nhất rồi kiểm chứng tại thêm 4 giá trị
  `n` nữa); xác suất defect khớp bậc `N` khi nội suy trong chế độ thưa
  `n > N`.
- Kèm theo: phân phối chung (số run ô có bóng, defect, biên có bóng),
  biến thể vòng tròn (cộng cạnh `|x_n - x_1|`), xác suất ô không đều exact
  (`Fraction`), và chế độ dày `N >> n` so với xấp xỉ chuẩn.

## Chính xác số học

Thư viện chuẩn thuần. Số đếm là số nguyên; xác suất/moment/hệ số đa thức
là `Fraction`; `float` chỉ để in xấp xỉ (ký hiệu `~`) và so xấp xỉ chuẩn.

## Phát hiện chính (số exact, kiểm chứng bằng test)

1. **Bậc đa thức khớp abstract trên toàn census.** Mean và moment hai là
   đa thức bậc đúng `N` theo `1/n`, variance bậc đúng `2N` (`N = 1..8`,
   nội suy rồi kiểm chứng tại các `n` ngoài điểm nội suy, 0 lệch). Hệ số
   hằng của mean là `2N`, hệ số `x` là `-2N^2`, và hệ số bậc cao nhất là
   đúng `(-1)^N * 2N * Catalan(N-1)` — dạng Catalan mà abstract nêu, ở
   đây xác định được cả hệ số `2N` và dấu. Ví dụ `N=6`:
   `E[d] = 12 - 72x + 300x^2 - 840x^3 + 1440x^4 - 1344x^5 + 504x^6`.
2. **Variance không có hằng số, hệ số nguyên toàn bộ trong census.**
   `Var = 2*C(2N,2) x + ... - (hệ số đỉnh của mean)^2 x^(2N)`; hệ số đỉnh
   âm và bằng trừ bình phương hệ số đỉnh của mean (vì moment hai chỉ bậc
   `N`, đỉnh của variance đến hoàn toàn từ `-E[d]^2`) — khớp khẳng định
   "bình phương Catalan sai khác dấu/hệ số" của abstract. Mọi hệ số
   variance là số nguyên ở `N = 1..8` trong chuẩn hoá của lab.
3. **Hệ số dẫn đầu của defect là số Lah, kể cả defect lẻ có công thức.**
   Trong chế độ `n > N`, `P(defect = j)` là đa thức bậc `N` theo `1/n`
   và hạng tử thấp nhất nằm ở `x^ceil(j/2)`: defect chẵn `2k` có hệ số
   dẫn đầu đúng `L(N, N-k)` (số Lah không dấu, khớp abstract, kiểm chứng
   `N = 2..7` mọi `k`); defect lẻ `2k-1` có hệ số dẫn đầu
   `2(N-k+1) * L(N, N-k+1)` — thừa số biên `2(N-k+1)` là phần lab tự
   rút ra từ census. Tổng các đa thức defect bằng đúng 1.
4. **Đa thức defect chỉ đúng ở chế độ thưa.** Nội suy tại `n > N` rồi
   ngoại suy xuống `n <= N` sai gần như mọi điểm: `N=5` sai 50/50,
   `N=6` sai 71/72, `N=4` sai 31/32 cặp (defect, n) — điều kiện `n > N`
   trong abstract là sắc, không nới được.
5. **Hệ số moment hai đúng dạng bậc hai theo `N`.** Với `k >= 2`,
   `hệ số x^k của E[d^2] / (8*C(N,k))` là đa thức bậc hai nguyên theo
   `N` (kiểm chứng exact tại 7 giá trị `N` cho mỗi `k = 2..6`; ví dụ
   `k=2`: `3N^2 - 4N + 2`, `k=3`: `-11N^2 + 25N - 18`) — đúng cấu trúc
   "hệ số nhị thức, thừa số 8, bậc hai nguyên" của abstract.
6. **Run quyết định defect ở cực thưa, không quyết định ở giữa.** Khi
   cả `N` bóng nằm ở `N` run riêng lẻ, defect chỉ còn `{1, 2}` (do biên
   có bóng hay không); nhưng ở số run trung gian defect trải rộng
   (ví dụ `N=6, n=12`, 3 run: defect từ 0 tới 8). `P(defect chẵn)` chỉ
   hơi trên 1/2 (`N=6, n=12`: `793/1458 ~ 0,5439`).
7. **Vòng tròn hoá giết tính chẵn lẻ.** Biến thiên vòng tròn luôn chẵn
   (0 cách gán lẻ trong census), mean nhân đúng `n/(n-1)` so với đường
   thẳng (mỗi cạnh kề có cùng kỳ vọng), nhưng variance tăng thật chứ
   không chỉ theo tỉ lệ mean (`N=6, n=6`: Var `4,5026 -> 5,4992`).
8. **Xác suất không đều: vị trí quan trọng hơn độ tập trung.** Cùng
   `sum p^2 = 13/25`, ô nặng `7/10` ở biên cho `E[d] = 4593/1250 ~ 3,674`
   còn ở giữa cho `6921/1250 ~ 5,537` (`N=4, n=4`); hai ô hỗ trợ tách
   nhau (`1/2, 0, 1/2, 0`) cho `E[d] = 6`, Var `= 1`, so với hai ô kề
   nhau `E[d] = 7/2` — cùng độ tập trung, hình học biên quyết định.
9. **Chế độ dày hội tụ về chuẩn từ phía nào tuỳ `n`.**
   `E|X-Y|` exact so với `2*sqrt(N/(pi*n))` (vì `Var(X-Y) = 2N/n` đúng
   exact): tại `N=320` tỉ số là `0,99922` (`n=2`), `0,99941` (`n=5`),
   `0,99843` (`n=10`); ở `N=5, n=10` tỉ số chỉ `0,87907` — xấp xỉ chuẩn
   tệ nhất đúng ở vùng thưa mà đa thức `1/n` mô tả exact.

## Chạy

```bash
python3 -m unittest discover -s tests   # 24 test
python3 -m benchmarks.bench             # 10 bảng census
```

## Giới hạn

- Chỉ đọc abstract; không tái lập Poissonization/nghịch đảo hệ số, khai
  triển xác suất ô không đều theo xác suất ô lớn nhất, hay phát biểu mẫu
  số nguyên tố lẻ của hệ số variance trong bài báo.
- Census hữu hạn (`N <= 8` cho đa thức, defect `N <= 7`): các công thức
  hệ số là kiểm chứng trên census, không phải chứng minh cho mọi `N`.
- Chế độ dày chỉ so mean của một cạnh với xấp xỉ chuẩn, không xét phân
  phối giới hạn của toàn bộ `d`.

## English summary

Exact-arithmetic lab for the discrete total variation
`d = sum |x_{i+1} - x_i|` of a multinomial histogram (`N` labelled balls,
`n` cells), inspired by the abstract of arXiv:2612.39104 (abstract only;
the author's proof is not reproduced). A cell-by-cell DP counts all
`n^N` assignments exactly; rational interpolation in `x = 1/n` verifies
on census that the mean/second moment are degree-`N` polynomials and the
variance degree `2N`, with mean top coefficient
`(-1)^N * 2N * Catalan(N-1)`, variance top coefficient its negative
square, and all variance coefficients integral for `N <= 8`. In the
sparse regime `n > N` each defect probability `P(2N - d = j)` is a
degree-`N` polynomial whose lowest term sits at `x^ceil(j/2)` with
leading coefficient `L(N, N-k)` (unsigned Lah) for even defect `2k` and
`2(N-k+1) * L(N, N-k+1)` for odd defect `2k-1`; extrapolating these
polynomials to `n <= N` fails at nearly every point (50/50 for `N=5`).
Second-moment coefficients divided by `8*C(N,k)` are exact integer
quadratics in `N`. Also covered: occupied runs vs defect, the cyclic
variant (always even, mean scaled by `n/(n-1)`), unequal cell
probabilities (position beats concentration), and the dense-regime
normal approximation. Standard library only; 24 tests, 10 benchmark
tables.
