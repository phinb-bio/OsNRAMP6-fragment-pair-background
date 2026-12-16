# Ngưỡng khai báo TRƯỚC khi chạy — Bước 3

Khoá trước vòng gấp bước 3, không chỉnh sau khi thấy kết quả.
Kết quả đầy đủ nằm trong bản thảo; tài liệu này chỉ ghi phần khai báo trước.

| Chỉ số | Đạt |
|---|---|
| ipTM (rank_001) | ≥ 0,75 tin cậy · 0,50–0,75 yếu · < 0,50 không đạt |
| pLDDT giao diện (dư trong 10 Å của chuỗi kia) | ≥ 70 |
| PAE liên chuỗi, trung bình trên cặp dư giao diện | ≤ 10 Å |
| Cα N91 (chuỗi mang TM1) – S260 (chuỗi mang TM6) | ≤ 9 Å (đơn phân l-NRAMP6: 6,0 Å) |

## Hai điều kiện vô hiệu hoá, viết trước

| Job | Điều kiện | Hệ quả nếu xảy ra |
|---|---|---|
| `neg_210_plus_PIP2` | ipTM phải < 0,50 | nếu không, **cả vòng chạy vô hiệu** |
| `ctrl_split_275` | ipTM phải < 0,75 | nếu ≥ 0,75 thì **phép thử chính mất sức thuyết phục** |

## Điều đã thực sự xảy ra

`ctrl_split_275` đạt ipTM = 0,773 ⇒ **điều kiện vô hiệu hoá thứ hai đã kích hoạt**.
Đây là lý do nghiên cứu chuyển từ câu hỏi sinh học sang câu hỏi phương pháp, và là lý do
bước 3a tồn tại.
