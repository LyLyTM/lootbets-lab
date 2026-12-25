# lootbets-lab

Kiểm định cược leave-one-out (leave-one-out betting) trên quan sát
nhị phân, mô phỏng exact ở quy mô nhỏ: kiểm định exact-size tối ưu
(UMP) không phụ thuộc thứ tự mẫu, xây dựng tường minh các cược
leave-one-out thực hiện nó, và khoảng tin cậy Clopper–Pearson
ngẫu nhiên hoá thu được bằng nghịch đảo.

**English summary.** Exact laboratory for leave-one-out betting tests
on binary observations, self-formalised from the abstract of Orabona
(arXiv:2612.40567). An order-independent exact-size test of
`H0: p <= mu0` depends only on the sum `S = k` through rejection
probabilities `phi(k)`; the UMP test is the Neyman–Pearson threshold
test with randomisation `gamma` at one boundary point
(`n=10, mu0=1/2, alpha=1/20`: `k*=8, gamma=67/75`; `n=20`: `k*=14,
gamma=38411/48450`), verified against the exact LP optimum at 555
alternative/settings combinations with 0 mismatches. Its wealth
`W(k) = phi(k)/alpha` admits an explicit symmetric leave-one-out
betting representation `W(x) = 1 + Σ_i beta_{S-x_i} (x_i - mu0)`:
the bets `beta_t` are solved exactly by a triangular recursion, the
closing equation holds iff `E_{mu0}[W] = 1`, and all bets are
positive in every census case, peaking at or just below the rejection
threshold (`beta_max = 5.38` at `t=7` for `n=10`, falling to `2.40`
at `n=50`). Randomisation is worth a lot at small `n`: the best
deterministic threshold test at `n=10` has size `0.0107` instead of
`0.05` and power `0.376` instead of `0.646` at `p=0.8`. Calibrated
on Bernoulli data, the test stays valid — and strictly conservative
— under mean-preserving contraction: for ternary `{0, 1/2, 1}`
observations with mean `1/2`, rejection rises monotonically with
spread `q = P(0) = P(1)` from `0` at `q=0` to exactly `alpha` at
the Bernoulli extreme `q=1/2`. Inverting the tests gives a
randomised Clopper–Pearson lower bound with exact `95%` coverage
(standard CP: `95.2–98.9%`) and `1.0–7.0%` smaller expected width,
the saving shrinking with `n`. Pure standard library; 22 unit
tests; benchmark of 10 tables in about 34 seconds.

## Nguồn và phạm vi

- Bài báo: Francesco Orabona, *Leave-One-Out Testing by Betting*,
  arXiv:2612.40567 (nộp 24/12/2026),
  https://arxiv.org/abs/2612.40567
- Chỉ đọc abstract của bài báo trên. Abstract khẳng định: cược
  leave-one-out (cược cho mỗi quan sát dùng mọi quan sát còn lại,
  chỉ ràng buộc tài sản cuối) cho mọi kiểm định exact-size không
  phụ thuộc thứ tự mẫu khi quan sát nằm trong khoảng biết trước;
  LOOT-Bets có exact size, worst-case power tốt nhất, admissible
  duy nhất trong lớp cược leave-one-out, tối ưu trên quan sát nhị
  phân, đơn điệu theo mức ý nghĩa, không mạnh lên khi thêm nhiễu
  bảo toàn trung bình; nghịch đảo của nó cho khoảng tin cậy exact
  coverage tổng quát hoá Clopper–Pearson ngẫu nhiên hoá, bề rộng
  trung bình nhỏ hơn ba phương pháp hiện đại trong cả 63 thiết lập
  mô phỏng `n=10..10^5` của tác giả.
- Lab này **không** tái lập công thức cược LOOT-Bets, chứng minh
  admissibility hay mô phỏng của bài báo. Nó tự hình thức hoá
  trường hợp nhị phân từ nguyên lý đầu tiên: kiểm định UMP
  Neyman–Pearson ngẫu nhiên hoá, biểu diễn cược leave-one-out đối
  xứng của tài sản `phi/alpha`, và nghịch đảo Clopper–Pearson
  ngẫu nhiên hoá một phía. Mọi đại lượng kiểm định/cược tính exact
  bằng `Fraction`; riêng đầu mút khoảng tin cậy là số thực tìm bằng
  chia đôi (bisection).

## Phát hiện chính (exact, trừ đầu mút khoảng)

- **UMP = ngưỡng + ngẫu nhiên hoá một điểm:** `phi(k)=1` trên
  `k*`, `gamma` tại `k*`, `0` dưới; size đúng `alpha` exact mọi
  census (`n=5..30`, `mu0 ∈ {1/5, 3/10, 1/2}`,
  `alpha ∈ {1/100, 1/20, 1/10}`), và khớp tối ưu LP exact
  (knapsack phân số theo tỉ số hợp lý) tại 555/555 cặp
  thiết lập–phương án. `phi` đơn điệu theo `alpha` từng điểm
  (0 vi phạm census), khớp khẳng định đơn điệu của abstract.
- **Ngẫu nhiên hoá chịu lực ở `n` nhỏ:** kiểm định ngưỡng xác định
  tốt nhất tại `n=10, mu0=1/2, alpha=0,05` chỉ có size
  `11/1024 ≈ 0,0107`, power tại `p=0,8` là `0,376` so `0,646` của
  bản ngẫu nhiên hoá; tại `n=30` khe gần đóng (size xác định
  `0,0494`, power `0,9744` so `0,9746`) vì khối lượng biên nhỏ dần.
  Bác bỏ xác định `{W >= 1/alpha}` từ cùng tài sản đúng bằng kiểm
  định không ngẫu nhiên hoá — phần thắng nằm ở ngẫu nhiên hoá tại
  biên, không ở tài sản.
- **Cược leave-one-out tường minh:** với cược đối xứng
  `beta_t` chỉ phụ thuộc tổng của các quan sát còn lại, hệ
  `W(k) = 1 + k·beta_{k-1}(1-mu0) − (n−k)·mu0·beta_k` là tam giác:
  giải đệ quy từ `k=0` (`beta_0 = 1/(n·mu0)` khi `W(0)=0`), phương
  trình đóng `k=n` tự khớp exact (dư 0 mọi census) đúng vì
  `E_{mu0}[W]=1`. Mọi `beta_t > 0` trong census; hình dạng tăng
  rồi giảm, đỉnh tại hoặc ngay dưới ngưỡng bác bỏ (`n=10`: đỉnh `5,378` tại
  `t=7=k*−1`; `n=20`: `3,642` tại `t=13=k*−1`; `n=50`: `2,404` tại
  `t=31=k*`, khi `gamma` rất nhỏ), `beta` cuối `= (1/alpha − 1)/(n(1-mu0))`.
- **Co bảo toàn trung bình làm yếu kiểm định:** quan sát tam phân
  `{0, 1/2, 1}` trung bình `1/2`, `P(0)=P(1)=q`: xác suất bác bỏ
  của kiểm định hiệu chuẩn nhị phân tăng đơn điệu theo `q`, từ `0`
  tại `q=0` (mọi quan sát `=1/2`) tới đúng `alpha` tại cực trị
  Bernoulli `q=1/2` (`n=20`: `0,0032 / 0,0128 / 0,0270 / 0,0500`
  tại `q=0,1/0,2/0,4/0,5` — dãy đầy đủ trong benchmark) — chiều
  ngược của khẳng định "thêm nhiễu bảo toàn trung bình không làm
  mạnh lên" trong abstract, ở dạng exact.
- **Clopper–Pearson ngẫu nhiên hoá:** cận dưới `L(k,u)` giải
  `P_L(S>k) + u·P_L(S=k) = alpha`; `u=1` là CP chuẩn. Coverage của
  `[L,1]` tại `alpha=0,05`: bản ngẫu nhiên hoá `0,9498–0,9501`
  mọi `n ∈ {10,20,50}`, `p ∈ {0,3; 0,5; 0,7}` (exact theo cấu
  trúc, sai số lưới `u`), CP chuẩn `0,9520–0,9893`. Bề rộng kỳ vọng
  nhỏ hơn `1,0–7,0%`, tiết kiệm lớn nhất ở `n` nhỏ/`p` lớn
  (`n=10, p=0,7`: `7,0%`) và co dần theo `n` (`n=50`: `1,0–2,3%`).
- **Ablation phụ thuộc thứ tự:** kiểm định chỉ dùng quan sát đầu
  (bác bỏ với xác suất `2·alpha` khi `x_1=1`, exact size tại
  `mu0=1/2`) có power `2·alpha·p ≤ 0,08` tại `p=0,8` so `0,646`
  của UMP — tính không phụ thuộc thứ tự không tốn power, nó là
  nơi power nằm.

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test
python3 -m benchmarks.bench             # 10 bảng, ~34 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Việc tiếp (v0.2)

Đọc toàn văn đối chiếu công thức cược LOOT-Bets/chuẩn hoá tài sản
cuối và chứng minh admissibility; quan sát bị chặn tổng quát
`[0,1]` (worst-case power qua phân phối cực trị, cược không đối
xứng); khoảng hai phía và bề rộng so ba phương pháp của bài báo ở
`n` lớn; cược leave-one-out khi cận trên không biết; dạng đóng của
`beta_t` và giới hạn `beta_max` khi `n→∞`.

## Giấy phép

MIT — xem `LICENSE`.
