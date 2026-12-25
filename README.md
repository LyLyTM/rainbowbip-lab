# rainbowbip-lab

Điều kiện **số cạnh cho tính Hamilton cầu vồng trong hệ đồ thị hai phía
cân bằng** — phòng thí nghiệm **exact**, thư viện chuẩn Python thuần.

> English summary: exact laboratory on edge-size conditions for rainbow
> Hamiltonian paths and Hamiltonian connectivity in balanced bipartite
> graph systems (Zou--You--Zhang, arXiv:2612.40209, abstract only).
> A system is 2n-1 bipartite graphs on the same bipartition |X|=|Y|=n;
> a rainbow Hamiltonian path uses each member exactly once. The authors
> claim thresholds n^2-2n+2 (path, some member connected), n^2-n (path,
> unconditional) and n^2-n+1 (connectivity), with all exceptional
> collections characterised. At n=3 this lab classifies the exceptions
> at all three thresholds exactly, by hitting-set search over missing
> edges: at 6 edges/member the only path exceptions are the 6
> synchronised systems with one vertex isolated in every member; at 5
> edges/member with a connected member there are exactly 45, all with
> identical members (36 with three pendant vertices, 9 twin-pendant);
> at 7 edges/member the connectivity exceptions are exactly the 36
> synchronised systems K_{3,3} minus any 2 edges. Above each threshold
> the search proves no exception exists at n=3, and connectivity above
> threshold is also proved at n=4 (15,405 search nodes). Synchronisation
> is load-bearing: rotating the extremal missing pattern through the
> members instead of repeating it restores the path/connectivity at
> n=3,4,5. The per-member condition is far from necessary: one member
> with a single edge and the rest complete still has a rainbow path
> (connectivity fails for exactly that edge's endpoint pair), and one
> member that is just a perfect matching already gives full
> connectivity; two members sharing their only edge kill the path even
> though the union graph is complete.

## Nguồn cảm hứng và phạm vi

Bài báo: *Edge-Size Conditions for Rainbow Hamiltonian Properties in
Balanced Bipartite Graph Systems* (Run Zou, Lihua You, Xiaoxue Zhang,
arXiv:2612.40209, nộp 24/12/2026). Lab này **chỉ đọc abstract**, không
đọc toàn văn. Abstract định nghĩa hệ `G = {G_1, ..., G_{2n-1}}` các đồ
thị hai phía cùng phân hoạch `|X| = |Y| = n`, đường cầu vồng dùng cạnh
từ các thành viên phân biệt, và khẳng định: với `n ≥ 3` có đường
Hamilton cầu vồng khi mỗi `G_i` có ít nhất `n^2-2n+2` cạnh (nếu một
thành viên liên thông) hoặc ít nhất `n^2-n` cạnh (không giả thiết); với
`n ≥ 2` có tính liên thông Hamilton cầu vồng khi mỗi `G_i` có ít nhất
`n^2-n+1` cạnh; cả ba trường hợp đều đặc trưng mọi hệ ngoại lệ (khẳng
định của tác giả; lab không tái lập chứng minh, danh sách ngoại lệ gốc
cần toàn văn).

Lab hình thức hoá "liên thông Hamilton cầu vồng" là: với mọi `x ∈ X`,
`y ∈ Y` có đường Hamilton cầu vồng từ `x` tới `y` (định nghĩa chính
xác của bài báo cần toàn văn). Mỗi thành viên là một mặt nạ bit `n^2`
bit; DP exact trên (mặt nạ đỉnh, mặt nạ thành viên, đỉnh cuối) đếm và
kiểm tra đường cầu vồng; census đầy đủ `n=2` (4.096 hệ) và hệ thành
viên đồng nhất `n=3` (512 đồ thị); tìm kiếm hitting-set trên các cạnh
thiếu (mỗi đường Hamilton + một song ánh cạnh↔thành viên là một
clause phải bị "đánh trúng") để chứng minh không có ngoại lệ trên
ngưỡng và liệt kê nghiệm tại ngưỡng.

## Phát hiện chính

- **`n=3`: phân loại trọn cả ba ngưỡng.** Mọi hệ ngoại lệ đều chứa một
  nghiệm branching của bài toán hitting (đi theo lựa chọn của chính
  nó), và các nghiệm tại ngưỡng đều bão hoà giới hạn cạnh thiếu, nên
  liệt kê branching là liệt kê đầy đủ:
  - Đường, ngưỡng vô điều kiện 6 cạnh/thành viên: đúng **6 hệ ngoại
    lệ** — mọi thành viên đồng nhất và cùng cô lập một đỉnh (một quỹ
    đạo đối xứng). Tại 7 cạnh/thành viên: 0 ngoại lệ (676 nút tìm
    kiếm, 4.320 clause).
  - Đường, ngưỡng có thành viên liên thông 5 cạnh/thành viên: 567
    nghiệm branching, trong đó đúng **45 hệ có thành viên liên
    thông**, tất cả thành viên đồng nhất và bão hoà: 36 hệ có ba đỉnh
    bậc 1 (dãy bậc 3,2,2,1,1,1) và 9 hệ "sinh đôi treo" (hai đỉnh cùng
    phía bậc 1 chung một đỉnh kề duy nhất, dãy bậc 3,3,1,1,1,1).
  - Liên thông, ngưỡng 7 cạnh/thành viên: mỗi cặp đầu mút có 16 hệ
    ngoại lệ, hợp trên 9 cặp là đúng **36 hệ** — mọi hệ đồng nhất
    `K_{3,3}` trừ bất kỳ 2 cạnh nào. Tại 8 cạnh/thành viên: 0 ngoại
    lệ. Đáng chú ý: thiếu 2 cạnh rời nhau (không đỉnh bậc 1 nào) vẫn
    hỏng liên thông tại `n=3`.
- **`n=2` census trọn 4.096 hệ.** Ngoại lệ liên thông tại ngưỡng 3
  cạnh/thành viên: đúng 4 hệ đồng nhất `K_{2,2}` trừ một cạnh. Dưới
  ngưỡng (min 2 cạnh) vẫn còn 888/1.206 hệ liên thông Hamilton cầu
  vồng; ngoại lệ đường tại min 2 cạnh chỉ 6 hệ.
- **Đồng bộ là chịu lực.** Ba họ cực trị đồng nhất chạm đúng ba ngưỡng
  mọi `n=2..7`: cô lập một đỉnh (`n^2-n` cạnh, không đường), sinh đôi
  treo (`n^2-2n+2`, liên thông, không đường), cột treo (`n^2-n+1`, có
  đường nhưng liên thông chỉ đạt các cặp đầu mút chứa đỉnh treo). Xoay
  cùng mẫu cạnh thiếu qua các thành viên thay vì lặp lại đồng bộ thì
  đường và liên thông quay lại đầy đủ tại `n=3,4,5` — vật cản là sự
  đồng bộ giữa các thành viên, không phải độ thưa từng thành viên.
- **Điều kiện từng thành viên xa mới cần thiết.** Một thành viên chỉ
  có 1 cạnh, còn lại đầy đủ: vẫn có đường cầu vồng, liên thông hỏng
  đúng một cặp đầu mút (chính hai đầu của cạnh đó, `n^2-1/n^2` cặp
  đạt). Một thành viên chỉ là matching hoàn hảo: liên thông đầy đủ.
  Nhưng hai thành viên cùng chung cạnh duy nhất thì mất đường dù hợp
  đồ thị là đầy đủ — tính phân biệt thành viên là chịu lực. Một thành
  viên rỗng, hoặc chỉ có `2n-2` thành viên, thì không thể có đường.
- **Thành viên đồng nhất `n=4`.** Thiếu 3 cạnh (ngưỡng liên thông 13):
  528/560 hệ liên thông Hamilton, 32 hệ hỏng đúng là các mẫu có một
  đỉnh bậc 1. Thiếu 4 cạnh (ngưỡng đường 12): chỉ 8/1.820 hệ mất
  đường, đúng các mẫu cô lập một đỉnh. Thiếu 6 cạnh (ngưỡng sinh đôi
  10): 7.272/8.008 còn đường nhưng 0 hệ liên thông Hamilton.
- **Trên ngưỡng tại `n=4`.** Tìm kiếm CEGIS (sinh clause từ đường cầu
  vồng hiện tại) chứng minh không có ngoại lệ liên thông tại 14
  cạnh/thành viên (15.405 nút). Ngoại lệ đường tại 13 cạnh/thành viên
  chưa tìm thấy trong giới hạn 20.000 nút — chưa phải chứng minh.
- **Đếm exact hệ đầy đủ.** Số dãy đường Hamilton cầu vồng
  `2·(n!)^2·(2n-1)!`, mỗi cặp đầu mút cố định `((n-1)!)^2·(2n-1)!`,
  khớp DP tại `n=2,3,4` (n=4: 5.806.080 dãy).
- **Hệ ngẫu nhiên gần như không bao giờ là ngoại lệ.** Thiếu ngẫu
  nhiên đúng cap cạnh/thành viên (seed cố định): `n=3` cap 2/3/4 đều
  200/200 có đường, liên thông 200/200, 200/200, 199/200; `n=4` cap
  3/4/6 đều 60/60 cả đường lẫn liên thông — ngoại lệ cần cấu trúc cực
  trị đồng bộ, không phải độ thưa trung bình.

## Cài đặt và chạy

Không cần cài đặt ngoài Python 3.10+ (thư viện chuẩn thuần).

```bash
python3 -m unittest discover -s tests   # 17 test
python3 -m benchmarks.bench             # 10 bảng census/tìm kiếm/họ, ~45 giây
```

## Cấu trúc

- `rainbowbip/core.py` — hệ đồ thị hai phía dạng mặt nạ bit, DP đếm/
  kiểm tra đường Hamilton cầu vồng + ma trận liên thông, ba họ cực trị
  và bản xoay, hệ thành viên yếu, clause hitting-set + liệt kê
  branching, tìm kiếm CEGIS, dạng chuẩn đối xứng, census `n=2` và hệ
  đồng nhất `n=3`.
- `benchmarks/bench.py` — 10 bảng: census `n=2`, phân loại ngưỡng
  `n=3`, census đồng nhất `n=3`, đồng nhất `n=4` theo số cạnh thiếu,
  họ cực trị `n=2..7`, đồng bộ vs xoay, thành viên yếu, đếm hệ đầy đủ,
  hệ ngẫu nhiên, ablation + nỗ lực tìm kiếm `n=4`.
- `tests/test_rainbowbip.py` — 17 test: công thức đếm, census `n=2`,
  phân loại ngưỡng `n=3`, họ cực trị/xoay, thành viên yếu, mẫu hỏng
  đồng nhất `n=4`, CEGIS `n=4`.

## Giới hạn

Chỉ đọc abstract: chứng minh gốc, danh sách hệ ngoại lệ của tác giả và
định nghĩa chính xác "rainbow Hamiltonian connectivity" chưa được đối
chiếu — lab tự hình thức hoá định nghĩa đó như ghi ở trên. Phân loại
đầy đủ dừng ở `n=3` (và census `n=2`); `n=4` mới chứng minh được phía
liên thông trên ngưỡng, phía đường trên ngưỡng còn là tìm kiếm giới
hạn nút. Tại ngưỡng 5 cạnh/thành viên của `n=3`, các hệ ngoại lệ
không có thành viên liên thông là siêu tập của 567 nghiệm branching
và chưa được đếm trọn.

## Giấy phép

MIT — xem `LICENSE`.
