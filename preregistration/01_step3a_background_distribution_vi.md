# Tiền đăng ký — Bước 3a: phân bố nền cho đối chứng mảnh

Viết ngày 15/12/2026, **trước khi gấp bất kỳ job nền nào**. Không sửa sau khi thấy kết quả.

## Câu hỏi

Cặp isoform OsNRAMP6 (`NRAMP6-353` + `s-NRAMP6`) có được AlphaFold-Multimer ghép lại **tốt hơn
mức thường thấy** khi đưa vào hai mảnh tuỳ ý của một protein màng đa xuyên màng tương đương hay
không?

## Bộ nền (đã khoá, 24 protein)

Quy tắc chọn, định trước và tất định:

1. UniProt Swiss-Prot đã duyệt, Viridiplantae (taxon 33090), dài 500–620 aa, có chú giải
   xuyên màng.
2. Giữ protein có **≥ 10 đoạn xuyên màng** được chú giải.
3. Loại protein thuộc họ NRAMP / SLC11, kiểm bằng chú giải SIMILARITY và InterPro của UniProt,
   không đoán theo tên. *(Q6ZG85 NRAT1_ORYSJ lọt vào theo tên nhưng thuộc họ NRAMP TC 2.A.55
   nên đã bị loại và thay bằng ứng viên kế tiếp theo thứ tự.)*
4. Loại tiểu đơn vị của phức hợp bắt buộc nhiều chuỗi (*subunit*, *oxidoreductase chain*,
   *cytochrome c oxidase*, *photosystem*, *ATP synth*): mảnh của chúng có thể kết hợp vì lý do
   sinh học thật, không phải vì tạo tác ghép mảnh đang được đo.
5. Sắp theo |số TM − 12| rồi theo accession, lấy 24 đầu tiên.

Accession: B2CPI6, B5RHV8, B5X0N6, G7KDA1, O23492, O80605, O82811, P23586, Q05085, Q0ILJ3,
Q10R54, Q38954, Q39228, Q39231, Q39232, Q41364, Q494P0, Q4PSF4, Q66GI9, Q66GQ5, Q69JW3, Q6YK44,
Q84MA8, Q8GSG4.

## Hình học cắt

Sao chép đúng tỉ lệ của cặp isoform thật. l-NRAMP6 dài 550 aa; mảnh A = dư 140–453, mảnh B =
dư 1–203. Quy ra tỉ lệ: A = 0,2527–0,8236 chiều dài, B = 0–0,3691, **chồng lấn 0,1164 chiều
dài**. Mỗi protein nền cắt theo đúng ba tỉ lệ đó.

## Chỉ số

Với mỗi job lấy `rank_001`: ipTM, pLDDT giao diện (dư trong 10 Å của chuỗi kia), PAE trung bình
trên cặp dư giao diện, pDockQ2.

## Quy tắc quyết định — khai báo trước

Gọi phân vị của `dim_353_plus_210` trong phân bố 24 giá trị nền là P.

| Kết luận | Điều kiện |
|---|---|
| **Cặp isoform đặc biệt** | P ≥ 90 trên **cả** ipTM **và** pDockQ2 |
| **Không có tín hiệu** | P ≤ 50 trên ipTM **hoặc** trên pDockQ2 |
| **Chưa kết luận được** | mọi trường hợp còn lại; báo phân vị, không diễn giải thêm |

pLDDT giao diện và PAE giao diện báo kèm để mô tả, **không** dùng làm tiêu chí quyết định.

## Dự đoán viết trước

Tôi dự đoán `dim_353_plus_210` sẽ rơi **dưới phân vị 50** trên pDockQ2, tức rơi vào ô "không có
tín hiệu". Ghi dự đoán ở đây để sau này đối chiếu được, dù đúng hay sai.

**Kết quả: dự đoán này SAI.** P = 70,8 trên cả hai chỉ số.

## Quy tắc dừng

Phân tích với số job hoàn tất được, và **quyết định dừng chỉ dựa trên thời gian và tài nguyên
tính toán, không bao giờ dựa trên giá trị đã thấy**. Nếu dưới 15 job nền hoàn tất thì báo là
chưa đủ lực thống kê, không kết luận.

## Vận hành

ColabFold 1.6.3, AlphaFold2-Multimer v3, `--num-recycle 3 --num-models 3 --num-seeds 1
--use-gpu-relax`, GPU T4. Ước tính 2,5–3,5 giờ GPU.

## Hạn chế đã biết

- Protein màng được gấp mà không có màng.
- Phân bố nền chỉ gồm protein thực vật đa xuyên màng 12 TM.
- Một số protein nền có thể tự nhiên tạo nhị phân; điều đó làm nền **cao lên**, tức làm khó hơn
  cho việc kết luận cặp isoform là đặc biệt — thiên lệch bảo thủ ngược chiều giả thuyết.
- n = 24 cho độ phân giải phân vị khoảng 4 điểm phần trăm.

---

## Đính chính sau khi chạy (15/12/2026)

- **Số họ:** bản trên ghi 13 họ; đếm lại từ chú giải SIMILARITY của UniProt cho 24 accession ra
  **12 họ**. Bản thảo dùng 12. Không ảnh hưởng bộ nền, hình học cắt hay kết quả.
- **Thời gian thực tế** ≈ 6,5 giờ GPU T4, không phải 2,5–3,5 giờ. Ước tính ban đầu sai ~2 lần.
- **24/24 job hoàn tất.** 5 job bị máy chủ MSA công cộng bỏ qua lặng lẽ ở lượt đầu, chạy lại vá
  được. Không job nào bị loại vì giá trị của nó.
