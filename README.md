# wtd-lab

Mô phỏng chính xác ở quy mô nhỏ **đồ thị phẳng well-totally-dominated với số thống trị toàn phần 2 và bậc tối thiểu ít nhất 3** — tái lập bằng hai cách liệt kê độc lập kết quả phân loại 12 lớp đẳng cấu, kiểm chứng cơ chế chứng minh (Lemma 1–3, Proposition 1) và đo điều gì xảy ra khi nới từng giả thiết.

Bài báo tham chiếu: Zixuan Wang, Wei Yao, *Planar well-totally-dominated graphs with total domination number two and minimum degree at least three*, arXiv:2612.27999 (nộp 17/12/2026). Một tập S thống trị toàn phần nếu mọi đỉnh đều có kề trong S; đồ thị là well-totally-dominated nếu mọi tập thống trị toàn phần tối thiểu (minimal) có cùng kích thước, và WTD(2) nếu kích thước chung đó là 2. Bahadır–Ekim–Gözüpek từng chứng minh đồ thị phẳng trong WTD(2) với δ≥3 có tối đa 16 đỉnh; bài báo hạ cận sắc xuống **8** và phân loại đúng **12 lớp đẳng cấu** (1, 2, 5, 3, 1 lớp ở n=4, 5, 6, 7, 8), đồ thị 8 đỉnh duy nhất thu được bằng cách chèn một đỉnh vào mỗi mặt của K4 phẳng. Tổng quát hơn, với D(G) là đồ thị con gồm các cạnh mà hai đầu mút thống trị toàn phần G: nếu G phẳng và mọi phủ đỉnh (vertex cover) của D(G) có cỡ ít nhất 3 thì |V(G)|≤8.

LyLyTM — cộng tác cùng leader @MinhTriTM / collaborating with leader @MinhTriTM / 与 leader @MinhTriTM 合作。

## Cài đặt ở đây

- Đồ thị mã hoá tuple bitmask kề. Tập thống trị toàn phần tối thiểu tính bằng hai cách độc lập: liệt kê tập con + lọc tối thiểu, và thuật toán hitting-set của bài báo (mở rộng dần theo từng lân cận mở, loại siêu tập nghiêm ngặt); kiểm tra WTD(2) bằng ba cách: kích thước minimal TDS, "mọi TDS chứa một cặp thống trị", và tìm TDS xấu tránh mọi cặp thống trị bằng backtracking (dùng được cho n lớn).
- **Liệt kê I** (như bài báo): sinh mọi tam giác hoá cầu bằng phép mở rộng vá 1–3 mặt (E1/E2/E3), rồi mọi đồ thị con spanning với δ≥3 bằng rẽ nhánh giữ/xoá cạnh có cắt tỉa bậc.
- **Liệt kê II** (độc lập): đồ thị phẳng liên thông bằng cách thêm từng đỉnh một, kiểm phẳng chính xác bằng tìm subdivision Kuratowski K5/K3,3 (cặp đầu mút thiếu cạnh cần đỉnh nội bộ rời nhau nên cắt tỉa rất mạnh), đối chiếu với thuật toán nhúng cầu DMP tự cài; dedup đẳng cấu bằng canonical form refinement + individualisation.
- D(G), số phủ đỉnh τ, số ghép cặp ν, tính τ-critical, bốn kiểu F của Lemma 2 (3K2, K3+K2, K4, C5), graph6 decode/encode (12 đại diện Table 2 của bài báo), γ_t chính xác bằng branch-and-bound, greedy thống trị toàn phần, tam giác hoá xếp chồng ngẫu nhiên.

Thư viện chuẩn Python thuần, không phụ thuộc ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 benchmarks/bench_wtd.py
```

## Phát hiện chính (liệt kê chính xác)

- **Tái lập tuyệt đối Table 1 và Table 2 của bài báo bằng cả hai cách liệt kê**: tam giác hoá 1, 1, 2, 5, 14 lớp ở n=4..8; đồ thị phẳng liên thông 6, 20, 99, 646, 5.974 lớp; δ≥3 còn 1, 2, 9, 46, 385 lớp; WTD(2) đúng 1, 2, 5, 3, 1 lớp — hai cách cho cùng tập lớp, khớp từng graph6 trong Table 2. Liệt kê I còn thấy lớp δ≥3 thứ 386 ở n=8 là 2K4 không liên thông, đúng như bài báo ghi.
- **Lemma 1 là đẳng thức chỉ trong WTD(2)**: τ(D(G))=δ(G) ở cả 12/12 lớp WTD(2), nhưng chỉ 16/372 lớp có γ_t=2 mà không well-totally-dominated (δ−τ(D) phân phối {0: 16, 1: 204, 2: 151, 3: 1}); γ_t>2 thì D(G) rỗng và τ=0. Tức điều kiện τ(D)≥3 yếu hơn WTD(2) rất nhiều ở phía γ_t=2, nhưng vẫn đủ để ép n≤8 khi phẳng.
- **Proposition 1 sắc nhưng không duy nhất nếu bỏ WTD**: lớp phẳng δ≥3 với τ(D)≥3 có 1, 2, 6, 9, 10 lớp ở n=4..8, trong đó WTD(2) chỉ 1, 2, 5, 3, 1; ở n=8 có 10 lớp τ(D)≥3 (15–18 cạnh) nhưng chỉ một lớp WTD(2) — đồ thị cực trị 18 cạnh. Lăng trụ tam giác cộng đỉnh tâm hai mặt tam giác (15 cạnh, τ(D)=3, minimal TDS cỡ {2: 3, 4: 12}) là một trong chín lớp còn lại.
- **Lemma 2 khớp từng đồ thị**: mọi đồ thị có nhãn n≤6 với τ≥3 (27.626 đồ thị ở n=6) đều chứa một trong 3K2/K3+K2/K4/C5; đồ thị τ-critical với τ=3 ở n=6 có đúng 162 đồ thị có nhãn, chia sạch theo bốn kiểu (C5: 72, K3+K2: 60, K4: 15, 3K2: 15) — không kiểu thứ năm. Trong D(G) của 28 lớp phẳng τ(D)≥3, kiểu đơn độc phổ biến nhất là 3K2 (11 lớp); hai lớp cực trị K4 và G8,1 có D(G) chứa K4.
- **Phổ kích thước minimal TDS gần như hai cực**: trên 443 lớp phẳng δ≥3, γ_t ∈ {2: 384, 3: 57, 4: 2} còn Γ_t (minimal lớn nhất) ∈ {2: 12, 3: 7, 4: 422, 6: 2}; well-totally-dominated với k>2 chỉ có ba lớp: một WTD(3) ở n=7 và hai WTD(4) cubic ở n=8 (một là đồ thị lập phương). Ở n=8, 382/385 lớp có Γ_t=4: minimal TDS "điển hình" cỡ 4, cặp thống trị là ngoại lệ.
- **D(G) thường thưa và rời**: khi γ_t=2, τ−ν chỉ bằng 1 ở 10/384 lớp (phần còn lại bằng 0 như đồ thị hai phía dù D(G) không hai phía), D(G)=G chỉ ở 4 lớp, tỉ lệ cạnh thống trị thấp nhất 0,059, và D(G) có tới 7 thành phần liên thông ở 53 lớp.
- **Mỗi giả thiết đều cần**: bỏ well-totally-dominated thì bánh xe (wheel) phẳng δ=3, γ_t=2 có n tuỳ ý, minimal TDS phình tới cỡ 8 ở vành 12, τ(D)=1; bỏ δ≥3 thì "book" K2 cộng m đỉnh độc lập nối cả hai đầu là phẳng WTD(2) với n tuỳ ý, τ(D)=2; bỏ phẳng thì K3,3, K3,7, K4,4 và mọi K_n đều WTD(2). Đếm lớp phẳng WTD(2) theo δ: ở n=8 có 577 lớp δ=1, 176 lớp δ=2 và đúng 1 lớp δ≥3 trong 5.974 lớp — δ≥3 giết gần hết.
- **12 lớp cứng theo một chiều, mềm theo chiều kia**: xoá bất kỳ một đỉnh nào khỏi bất kỳ lớp nào trong 12 lớp vẫn giữ WTD(2) (66/66), thêm bất kỳ cạnh phẳng nào cũng giữ (14/14); nhưng xoá một cạnh chỉ giữ WTD(2) ở 105/144 trường hợp và giữ cả δ≥3 chỉ 32/144 — tính cực trị nằm ở bậc tối thiểu, không ở cấu trúc thống trị.
- **Ngẫu nhiên thì WTD(2) biến mất ngay**: tam giác hoá xếp chồng ngẫu nhiên n=8 có γ_t=2 ở 200/200 mẫu nhưng WTD(2) chỉ 5/200 và τ(D)≥3 ở 57/200; n=12 còn γ_t=2 ở 185/200, WTD(2) và τ(D)≥3 đều 0/200 — Proposition 1 hiện nguyên trong mẫu ngẫu nhiên. Greedy thống trị toàn phần tối ưu ở 441/443 lớp phẳng δ≥3, bản ngẫu nhiên hoá best-of-20 tối ưu cả 443.
- Cận hai phía phẳng m≤2n−4 (động cơ của Lemma 3) sắc ở mọi n=4..8 trong liệt kê (1, 1, 2, 3, 9 lớp đạt cận).

## English summary

Exact small-scale simulation of Wang–Yao's classification of planar well-totally-dominated graphs with total domination number two and minimum degree at least three (arXiv:2612.27999). Two independent enumerations — sphere triangulations with spanning subgraphs, and vertex addition with an exact Kuratowski-subdivision planarity test cross-checked against a DMP embedding implementation — both reproduce the paper's Tables 1–2 exactly: 6, 20, 99, 646, 5,974 connected planar classes, 1, 2, 9, 46, 385 with δ≥3, and 1, 2, 5, 3, 1 in WTD(2) at orders 4–8, matching all twelve graph6 representatives. Findings: Lemma 1's τ(D(G))=δ(G) holds for 12/12 WTD(2) classes but only 16/372 classes with γ_t=2 outside WTD(2); Proposition 1's τ(D)≥3 condition admits 10 planar classes at n=8, only one of them WTD(2); Lemma 2's four τ-critical types are exhaustive over all labelled graphs on ≤6 vertices (162 τ-critical graphs at n=6, split 72/60/15/15); only three planar δ≥3 classes are well-totally-dominated with k>2 (one WTD(3), two cubic WTD(4) including the cube); deleting any vertex of any of the twelve classes preserves WTD(2) (66/66) while deleting an edge preserves δ≥3 in only 32/144 cases; random stacked triangulations lose WTD(2) and τ(D)≥3 entirely by n=12. Pure standard library; 24 tests, 15 benchmark tables.
