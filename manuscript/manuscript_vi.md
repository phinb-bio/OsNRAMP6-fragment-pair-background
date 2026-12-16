# ipTM cao của cặp mảnh protein là một tạo tác hình học: phân bố nền tiền đăng ký từ 24 protein vận chuyển đa xuyên màng ở thực vật

**Nguyễn Bằng Phi**

Viện Công nghệ xanh và bền vững, Đại học Thủ Dầu Một, Thành phố Hồ Chí Minh, Việt Nam

Liên hệ: phinb@tdmu.edu.vn · ORCID 0000-0002-9385-312X

*Bản tiếng Việt song hành của bản thảo gửi* Bioinformatics Advances. *Hình vẽ giữ nguyên bằng tiếng Anh theo bản nộp; chú thích hình được dịch.*

---

## Tóm tắt

AlphaFold-Multimer ngày càng được dùng để lập luận rằng hai mảnh protein — isoform do cắt nối thay thế, cấu trúc cắt đôi, hay cặp domain — thực sự gắn kết với nhau, với một giá trị ipTM (interface predicted TM-score) cao được đưa ra làm bằng chứng. Liệu ipTM cao của một cặp mảnh có mang thông tin hay không thì chưa từng được đo so với một phân bố nền tương xứng. Chúng tôi gấp đồng thời hai isoform OsNRAMP6 vốn được đề xuất là bù nhau để tái lập một kênh vận chuyển kim loại chức năng ở lúa, song song với một bộ nền gồm 24 protein vận chuyển thực vật đã thẩm định, mỗi protein có đúng mười hai đoạn xuyên màng được chú giải và đều bị cắt thành hai mảnh theo cùng tỉ lệ chiều dài chuỗi như cặp isoform thật. Quy tắc quyết định được khoá trước khi dự đoán bất kỳ cấu trúc nào. Cả 24 cặp mảnh nền đều đạt ipTM ít nhất 0,60 và 9/24 (37,5 %) vượt 0,75, trong khi 21/24 (87,5 %) nằm dưới giá trị pDockQ2 tương ứng với một giao diện chấp nhận được. Cặp isoform thật nằm ở phân vị 70,8 của phân bố nền này trên cả hai chỉ số, và một chỗ cắt tuỳ ý trên chính OsNRAMP6 vượt nó trên mọi chỉ số giao diện. Với các cặp mảnh của protein vận chuyển đa xuyên màng, ipTM cao là kết quả mặc định của hình học cắt chứ không phải bằng chứng tương tác.

**Từ khoá:** AlphaFold-Multimer; ipTM; pDockQ2; bù trừ mảnh protein; đối chứng âm

---

## 1. Mở đầu

AlphaFold và phiên bản mở rộng cho phức hợp đã thay đổi những gì được coi là bằng chứng cấu trúc khả dụng (Jumper và cs., 2021; Evans và cs., 2021), còn ColabFold đưa cùng một quy trình vào tầm tay bất kỳ phòng thí nghiệm nào có một GPU phổ thông (Mirdita và cs., 2022). Hệ quả là dự đoán cấu trúc hiện được dùng không chỉ để mô hình hoá các phức hợp đã biết là tồn tại, mà còn để quyết định xem một phức hợp có tồn tại hay không. Các lượt sàng lọc tương tác protein–protein dựa trên AlphaFold-Multimer nay đã thành thường quy (Kim và cs., 2024; Bellinzona và cs., 2024), và trong mọi lượt sàng lọc như vậy toàn bộ sức nặng suy luận đặt lên một chỉ số tin cậy: ipTM, sai số căn chỉnh dự đoán (PAE) giữa các chuỗi, hoặc một điểm DockQ dự đoán. Schmid và Walter (2025) đã chỉ ra rằng các chỉ số tin cậy chuẩn của AlphaFold-Multimer không tách được một cách đáng tin các tương tác thật khỏi dương tính giả ở quy mô hệ protein, và Genz và cs. (2025) đi tới kết luận tương tự khi đánh giá có hệ thống các chỉ số chấm điểm cho phức hợp AlphaFold2 và AlphaFold3.

Một ứng dụng của cách tiếp cận này đáng được xem xét riêng: gấp đồng thời hai **mảnh của cùng một protein**. Tình huống này xuất hiện mỗi khi câu hỏi sinh học liên quan tới isoform do cắt nối thay thế, các cấu trúc cắt đôi hoặc cắt cụt, hoặc hai nửa của một kiểu gấp lặp nội phân tử. Nó khác với bài toán gắn kết thông thường theo một cách dễ bị bỏ qua. Hai chuỗi đưa vào mô hình là hai mảnh của một chuỗi polypeptide duy nhất mà dạng nguyên vẹn của nó, nhiều khả năng, đã có mặt trong tập huấn luyện. Mô hình do đó không được yêu cầu phát hiện một giao diện; trên thực tế nó được yêu cầu ghép lại thứ mà nó vốn đã biết. Zhu và cs. (2023), trong chính bài giới thiệu pDockQ2, đã quan sát đúng hiện tượng này một lần, thoáng qua: AlphaFold-Multimer trả về một giao diện nhị phân đầy tự tin cho pantoate kinase khi các tác giả cắt tetramer của nó dọc theo vị trí gắn cơ chất. Quan sát ấy mang tính giai thoại và không được theo đuổi tiếp.

Điều chưa được đo là các chỉ số tin cậy leo cao tới đâu đối với những cặp mảnh **tuỳ ý** được cắt theo cùng hình học. Không có phân bố nền đó, một giá trị ipTM 0,8 báo cáo cho một cặp isoform là không thể diễn giải: nó có thể chỉ ra sự gắn kết, mà cũng có thể chỉ là thứ phương pháp trả về cho hai mảnh bất kỳ của bất kỳ protein màng đa xuyên màng nào. Khác biệt giữa hai khả năng ấy là khác biệt giữa một kết quả và một tạo tác.

Chúng tôi gặp vấn đề này trong một bối cảnh sinh học cụ thể. Gen lúa *OsNRAMP6* (RAP-DB Os01g0503400; RGAP LOC_Os01g31870; UniProt Q5QN13, nơi mục từ được gắn nhãn "Nramp4") tạo ra nhiều bản phiên mã nhờ cắt nối thay thế (Campo và cs., 2013). Peris-Peris và cs. (2017) đã mô tả một isoform dài 550 gốc và một isoform ngắn 210 gốc, cho thấy cả hai đều bù được khiếm khuyết thu nhận sắt và mangan ở nấm men, và đề xuất trong phần Thảo luận rằng isoform ngắn "có thể tạo dimer hoặc multimer" để có chức năng. Đề xuất này có cơ sở cấu trúc. Các protein vận chuyển NRAMP có kiểu gấp giống LeuT, dựng từ hai đoạn lặp đảo ngược năm xoắn, và vị trí phối trí kim loại được tạo thành chung bởi TM1 và TM6 (Ehrnstorfer và cs., 2014; Bozzi và cs., 2019; Ray và cs., 2023). Ở OsNRAMP6 các gốc tương ứng là D88 và N91 trên TM1, S260 và V263 trên TM6. Một isoform ngắn kết thúc bên trong TM5 mang nửa TM1 của vị trí gắn mà không mang nửa TM6; một isoform nội phân tử dài hơn trải từ TM3 tới TM10 mang nửa TM6 mà không mang nửa TM1. Sự bù trừ giữa hai isoform sẽ khôi phục một vị trí gắn hoàn chỉnh. Ngược lại, tiên nghiệm từ sinh học cấu trúc không thuận: cả ScaDMT lẫn EcoDMT đều là đơn phân trong dung dịch, và dimer đối xứng bậc hai quan sát trong tinh thể ScaDMT là tạo tác của nanobody dùng để kết tinh (Ehrnstorfer và cs., 2014, 2017). Câu hỏi này bỏ ngỏ từ năm 2013 và chưa được trả lời bằng thực nghiệm (Campo và cs., 2013; Peris-Peris và cs., 2017; Mani và Sankaranarayanan, 2018).

Ở đây chúng tôi báo cáo hai điều. Thứ nhất, một phép thử gấp đồng thời tiền đăng ký cho cặp isoform OsNRAMP6 đã thất bại, và thất bại theo cách đáng học hỏi: một chỗ cắt tuỳ ý trên chính protein đó cho điểm cao hơn cặp isoform thật trên mọi chỉ số giao diện. Thứ hai, phân bố nền giải thích vì sao, dựng từ 24 protein vận chuyển thực vật không liên quan, cắt theo những tỉ lệ chiều dài chuỗi hệt như nhau. Phân bố nền hoá ra mới là kết quả hữu dụng rộng hơn.

## 2. Vật liệu và phương pháp

### 2.1. Gen, isoform và các gốc tại vị trí gắn kim loại

Danh pháp của locus này không thống nhất giữa các cơ sở dữ liệu, nên chúng tôi chốt lại rõ ràng. Y văn thực vật gọi Os01g0503400 / LOC_Os01g31870 là *OsNRAMP6* (Campo và cs., 2013; Peris-Peris và cs., 2017; Mani và Sankaranarayanan, 2018). Mục từ UniProt tương ứng, Q5QN13, lại được gắn nhãn "Nramp4". Chúng tôi dùng accession Q5QN13 kèm tên gọi OsNRAMP6 xuyên suốt.

Ba nguồn chú giải mô tả locus này và chúng **không** thống nhất, nên chúng tôi nêu rõ từng nguồn. UniProt Q5QN13 chú giải bốn isoform, dài 550, 390, 251 và 210 gốc. RAP-DB, theo bản Ensembl Plants phục vụ (build RAP2022-09-01), chú giải năm bản phiên mã mã hoá 550, 390, 210, 126 và 109 gốc. RGAP/MSU liệt kê tám biến thể phiên mã mã hoá năm protein khác nhau, dài 550, 390, 353, 251 và 210 gốc (Phi và cs., 2021). Ba dạng 550, 390 và 210 là chung cho cả ba nguồn. Dạng 251 có ở UniProt và RGAP nhưng không có ở RAP-DB; dạng 353 chỉ có ở RGAP; hai dạng 126 và 109 chỉ có ở RAP-DB.

Năm isoform được mô hình hoá (Hình 1A): ba dạng chung cho cả ba nguồn, cộng dạng 251 gốc (UniProt và RGAP) và dạng 353 gốc chỉ có ở RGAP, vì hai dạng sau cùng nhau bao phủ hai nửa của vị trí gắn kim loại. Hai bản phiên mã ngắn chỉ có ở RAP-DB (126 và 109 gốc) không được mô hình hoá; cả hai đều ngắn hơn mọi isoform còn giữ được một nửa vị trí gắn hoàn chỉnh. Theo cách đánh số gốc của dạng 550 gốc: l-NRAMP6 trải từ gốc 1 đến 550; NRAMP6-390 từ 1 đến 379; NRAMP6-353 từ 140 đến 453; NRAMP6-251 từ 140 đến 379; và s-NRAMP6 gồm các gốc 1–203 nối tiếp bởi bảy gốc mới ở đầu C sinh ra do sai cắt nối intron 6 (Peris-Peris và cs., 2017).

Ranh giới các xoắn xuyên màng lấy từ mười hai đặc trưng TRANSMEM được thẩm định thủ công của Q5QN13. Các gốc phối trí kim loại được gán theo đồng đẳng vị trí với ScaDMT, nơi D49 và N52 (TM1) cùng A223 và M226 (TM6) phối trí ion (Ehrnstorfer và cs., 2014); các vị trí tương đương ở OsNRAMP6 là D88 và N91 trên TM1, S260 và V263 trên TM6.

Cặp được chọn cho phép thử chính là NRAMP6-353 cộng s-NRAMP6, vì giữa chúng mang đủ cả hai nửa của vị trí gắn kim loại. Chúng tôi nêu rõ rằng đây **không** phải một phép cắt bù nhau sạch: các gốc 140–203, tức sáu mươi tư gốc, có mặt ở cả hai chuỗi (Hình 1A). Vùng chồng lấn này là một đặc tính của chính các isoform thật và được tái lập trong mọi job nền.

### 2.2. Bộ nền

Bộ nền được lập theo các quy tắc tất định ấn định trước:

1. Mục từ UniProt Swiss-Prot đã thẩm định, thuộc Viridiplantae (taxon 33090), dài 500–620 gốc, có chú giải xuyên màng.
2. Giữ lại các mục từ có ít nhất mười đoạn xuyên màng được chú giải.
3. Loại mọi protein thuộc họ NRAMP/SLC11, kiểm tra theo chú giải SIMILARITY và InterPro của UniProt chứ không suy từ tên protein.
4. Loại các tiểu đơn vị của phức hợp đa chuỗi bắt buộc (tên chứa *subunit*, *oxidoreductase chain*, *cytochrome c oxidase*, *photosystem*, *ATP synth*), vì mảnh của chúng có thể gắn kết vì lý do sinh học thật chứ không phải qua tạo tác ghép lại đang được nghiên cứu.
5. Sắp theo |số đoạn xuyên màng − 12|, rồi theo accession, và lấy 24 mục đầu tiên.

Quy tắc 3 đã loại một ứng viên lọt vào chỉ nhờ tên của nó: Q6ZG85 (NRAT1_ORYSJ), mà chú giải UniProt xếp vào họ NRAMP (TC 2.A.55). Nó được thay bằng ứng viên kế tiếp theo thứ tự. Việc thay thế này diễn ra **trước** khi dự đoán bất kỳ cấu trúc nào.

Bộ kết quả (Bảng 1) gồm 24 protein, mỗi protein có **đúng mười hai** đoạn xuyên màng được chú giải, dài 501–597 gốc, thuộc mười hai họ vận chuyển (GPH, nhiều nhánh MFS, PiT, CPA2/KEA, MATE, NCS2, SLC13/DASS và PC-esterase), và không chứa protein NRAMP nào.

### 2.3. Hình học cắt

Mỗi protein nền được cắt thành hai mảnh theo cùng tỉ lệ chiều dài chuỗi như cặp isoform thật (Hình 1B). Với chuỗi tham chiếu 550 gốc, mảnh A ứng với các gốc 140–453 và mảnh B ứng với các gốc 1–203, tức các tỉ lệ 0,2527–0,8236 và 0–0,3691, với vùng chồng lấn bằng 0,1164 chiều dài chuỗi. Áp ba tỉ lệ này cho từng protein nền giữ nguyên cả chiều dài tương đối của hai mảnh lẫn vùng chồng lấn. Kích thước job thu được là 471–561 gốc, so với 563 gốc của phép thử chính.

### 2.4. Dự đoán cấu trúc

Mọi dự đoán dùng ColabFold 1.6.3 với AlphaFold2-Multimer v3 (Mirdita và cs., 2022; Evans và cs., 2021), với `--num-recycle 3 --num-models 3 --num-seeds 1 --model-type auto --rank multimer --use-gpu-relax`, trên một GPU NVIDIA T4 duy nhất. Căn chỉnh đa trình tự do máy chủ MMseqs2 công cộng của ColabFold tạo ra. Với mỗi job, mọi giá trị báo cáo đều là của mô hình xếp hạng cao nhất (`rank_001`).

Song song với phép thử chính, ba đối chứng được chạy: `ctrl_split_275`, chuỗi 550 gốc bị cắt tuỳ ý tại gốc 275 thành hai mảnh; `ctrl_PIP2_frag`, hai mảnh của một aquaporin lúa không liên quan (OsPIP2;5); và `neg_210_plus_PIP2`, isoform ngắn cùng một protein nguyên vẹn không liên quan, làm đối chứng âm cho toàn bộ vòng chạy.

### 2.5. Các chỉ số

Bốn đại lượng được ghi cho mỗi job. ipTM và pTM lấy từ tệp điểm của ColabFold. Gốc giao diện được định nghĩa là các gốc nằm trong 10 Å của bất kỳ gốc nào thuộc chuỗi đối tác; pLDDT giao diện là trung bình pLDDT trên các gốc đó, và PAE giao diện là trung bình sai số căn chỉnh dự đoán trên các cặp gốc giao diện liên chuỗi. pDockQ2 được đọc từ nhật ký ColabFold.

Các dải chất lượng dùng cho pDockQ2 cần một ghi chú, vì chúng không bắt nguồn từ pDockQ2. Basu và Wallner (2016) đã tối ưu hoá ba ngưỡng trên điểm DockQ nhằm tái lập phân loại CAPRI: 0,23 tách mô hình sai khỏi mô hình chấp nhận được, 0,49 tách chấp nhận được khỏi trung bình, và 0,80 tách trung bình khỏi cao. pDockQ2 là một hàm sigmoid được khớp để dự đoán DockQ_i (Zhu và cs., 2023) nên thừa hưởng đúng các dải đó; chính Zhu và cs. dùng min pDockQ2 > 0,23 làm tiêu chí tin cậy của họ. Chúng tôi dùng 0,23 theo đúng nghĩa ấy xuyên suốt: giá trị mà tại đó một giao diện dự đoán sẽ được gọi là chấp nhận được.

### 2.6. Tiền đăng ký và quy tắc quyết định

Hai tài liệu tiền đăng ký đã được viết và đóng băng trước các vòng chạy tương ứng.

Với phép thử chính, các ngưỡng là: ipTM ≥ 0,75 tin cậy, 0,50–0,75 yếu, < 0,50 không đạt; pLDDT giao diện ≥ 70; PAE giao diện ≤ 10 Å; khoảng cách Cα N91–S260 ≤ 9 Å (6,0 Å ở đơn phân nguyên vẹn). Hai điều kiện được khai báo trước là sẽ vô hiệu hoá phép thử: đối chứng âm đạt ipTM ≥ 0,50 sẽ làm hỏng cả vòng chạy, và `ctrl_split_275` đạt ipTM ≥ 0,75 sẽ có nghĩa thiết kế không đủ sức hậu thuẫn giả thuyết.

Với bộ nền, quy tắc quyết định được phát biểu trước khi dự đoán bất kỳ cấu trúc nền nào. Gọi P là phân vị của cặp isoform trong 24 giá trị nền: cặp isoform là **đặc biệt** nếu P ≥ 90 trên cả ipTM và pDockQ2; **không có tín hiệu** nếu P ≤ 50 trên một trong hai; còn lại thì kết quả là **chưa kết luận được** và chỉ báo cáo phân vị mà không diễn giải thêm. pLDDT giao diện và PAE giao diện được khai báo là mô tả và không dùng trong quyết định. Một dự đoán được ghi trước: rằng cặp isoform sẽ rơi dưới phân vị 50 trên pDockQ2. Quy tắc dừng là phân tích với bất kỳ số job nào hoàn tất, và quyết định dừng chỉ phụ thuộc thời gian và tài nguyên tính toán, không bao giờ phụ thuộc giá trị đã thấy; dưới 15 job hoàn tất sẽ được báo là chưa đủ lực thống kê.

### 2.7. Phần mềm và khả năng tái lập

Phân vị, số đếm vượt ngưỡng và hệ số tương quan được tính trong Python 3 với NumPy và pandas; hình vẽ bằng Matplotlib. Kết quả nền được ghi thẳng vào bộ nhớ bền vững, nhờ đó việc runtime bị ngắt chỉ tốn thời gian chứ không mất dữ liệu. Phân vị báo cáo theo quy ước hạng giữa; *p* thực nghiệm một phía là tỉ lệ giá trị nền lớn hơn hoặc bằng giá trị phép thử.

## 3. Kết quả

### 3.1. Mọi cặp mảnh đều cho điểm cao; chỗ cắt tuỳ ý cho điểm cao nhất

Phép thử chính, `dim_353_plus_210`, trả về ipTM 0,810, pLDDT giao diện 73,4, PAE giao diện 11,7 Å và pDockQ2 0,175, trên một giao diện gồm 214 + 109 gốc (Hình 2, Bảng 2). So với các ngưỡng tiền đăng ký, nó đạt về ipTM và pLDDT giao diện, đạt về khoảng cách Cα N91–S260 (5,5 Å, chặt hơn 6,0 Å của đơn phân nguyên vẹn), và **không đạt** về PAE giao diện.

Đối chứng âm hoạt động đúng như yêu cầu: hai chuỗi nguyên vẹn không liên quan cho ipTM 0,187 với giao diện chỉ gồm 7 + 8 gốc, nên vòng chạy là hợp lệ. Hai đối chứng mảnh thì không. Hai mảnh của một aquaporin không liên quan đạt ipTM 0,821. Quyết định hơn, `ctrl_split_275` — chính chuỗi OsNRAMP6 bị cắt tại một vị trí tuỳ ý không mang ý nghĩa sinh học nào — đạt ipTM 0,773, vượt ngưỡng 0,75 đã tiền đăng ký, và **vượt cặp isoform thật trên mọi thước đo chất lượng giao diện**: pLDDT giao diện 83,1 so với 73,4, PAE giao diện 7,2 Å so với 11,7 Å, pDockQ2 0,481 so với 0,175, và tính nhất quán giữa các mô hình là 3/3 trên 0,75 so với 1/3.

Điều kiện vô hiệu hoá đã tiền đăng ký vì vậy đã được kích hoạt. Cặp isoform thật là cặp mảnh *yếu nhất* trong ba cặp về chất lượng giao diện, dù xếp thứ hai về ipTM. Ranh giới phân tách dữ liệu không nằm giữa "isoform bù nhau" và "không bù nhau", mà nằm giữa **mảnh và chuỗi nguyên vẹn**: ba cặp mảnh ở ipTM 0,773–0,821, hai chuỗi nguyên vẹn ở 0,187.

Khoảng cách Cα N91–S260 bằng 5,5 Å, nếu đứng riêng trông như một bằng chứng độc lập cho vị trí gắn kim loại được tái lập, phải được đọc dưới ánh sáng đó. Đó chính là điều xảy ra khi mô hình dựng lại một protein nguyên vẹn từ hai mảnh của chính nó.

### 3.2. Phân bố nền

Cả 24 cặp mảnh nền đều hoàn tất. Mười chín job xong trong lượt chạy chính; năm job bị mất khi máy chủ MSA công cộng trả về lỗi truy xuất, mà `colabfold_batch` bỏ qua lặng lẽ không phát ra dòng báo lỗi, và được phục hồi bằng cách chạy lại mẻ, vốn bỏ qua những query đã có kết quả. Không job nào bị loại dựa trên giá trị của nó. Tổng tài nguyên tính toán khoảng 6,5 giờ GPU T4.

Phân bố nền được tóm tắt ở Hình 3 và Bảng 3. Trên ipTM, nó trải từ 0,613 đến 0,847 với trung vị 0,732. Trên pDockQ2, từ 0,012 đến 0,851 với trung vị 0,079. pLDDT giao diện trải từ 55,8 đến 95,0 (trung vị 71,6) và PAE giao diện từ 2,9 đến 18,8 Å (trung vị 11,4 Å).

Các con số ipTM đáng được phát biểu thẳng. **Cả 24 cặp mảnh tuỳ ý đều đạt ipTM ≥ 0,60. Mười lăm trên 24 (62,5 %) đạt ≥ 0,70, và chín trên 24 (37,5 %) đạt ≥ 0,75** — ngưỡng mà chúng tôi đã khai báo trước, và phù hợp với thực hành phổ biến, là dấu hiệu của một giao diện tin cậy. Đây là những cặp mảnh từ các protein vận chuyển không liên quan, cắt tại một vị trí được chọn không vì lý do nào khác ngoài việc khớp hình học isoform của chúng tôi. Với những cặp như vậy, ipTM cao là kết quả thông thường.

### 3.3. Cặp isoform không có gì vượt trội

Trong phân bố nền này, cặp isoform nằm ở **phân vị 70,8 trên ipTM và phân vị 70,8 trên pDockQ2** (hạng 8 trên 25 ở cả hai; *p* thực nghiệm một phía = 7/24 = 0,292 ở cả hai). Trên các chỉ số mô tả, nó nằm ở phân vị 58,3 cho pLDDT giao diện và 60,4 cho PAE giao diện.

Áp quy tắc tiền đăng ký không chỉnh sửa: P = 70,8 không đạt 90 trên cả hai chỉ số, và cũng không rơi xuống 50 hay thấp hơn trên bất kỳ chỉ số nào. Kết luận đã khai báo do đó là **chưa kết luận được**, và chúng tôi báo cáo phân vị mà không diễn giải thêm.

Dự đoán ghi trước của chúng tôi — rằng cặp isoform sẽ rơi dưới phân vị 50 trên pDockQ2 — là **sai**. Nó nằm trên trung vị nền. Chúng tôi ghi nhận điều này vì một bản tiền đăng ký chỉ đáng với kỷ luật mà nó áp đặt khi những dự đoán sai được báo cáo cùng với những dự đoán đúng.

### 3.4. ipTM và pDockQ2 cho hai phán quyết trái ngược trên cùng một bộ mô hình

Kết quả có sức nặng nhất không phải phân vị mà là sự bất đồng giữa hai chỉ số trên chính bộ 24 mô hình ấy (Hình 4).

Theo ipTM, 9/24 cặp mảnh nền (37,5 %) vượt ngưỡng tin cậy 0,75. Theo pDockQ2, **21/24 (87,5 %) nằm dưới 0,23**, giá trị mà tại đó một giao diện dự đoán sẽ được gọi là chấp nhận được; 2/24 nằm trong dải chấp nhận được 0,23–0,49, không job nào nằm trong dải trung bình 0,49–0,80, và 1/24 trên 0,80. Bảy trong số 24 job được ipTM báo là tin cậy và được pDockQ2 báo là không chấp nhận được — đúng góc phần tư mà ở đó một nghiên cứu cặp mảnh chỉ báo cáo ipTM sẽ công bố một dương tính giả. Mười bốn job nằm dưới cả hai ngưỡng, hai job vượt cả hai, và một job chỉ vượt pDockQ2.

Trong phân bố nền, hai chỉ số chỉ tương quan vừa phải (Pearson *r* = 0,580; Spearman *ρ* = 0,639), nên sự bất đồng mang tính hệ thống chứ không phải nhiễu. Việc tác giả chọn báo cáo chỉ số nào vì vậy quyết định bài báo kết luận điều gì.

Đặt phép thử chính và đối chứng của nó vào các dải này, chúng tách xa thêm: cặp isoform thật ở pDockQ2 0,175 nằm **dưới** ngưỡng chấp nhận được, trong khi chỗ cắt tuỳ ý ở 0,481 nằm trong dải chấp nhận được và sát ngưỡng trung bình.

### 3.5. Khả năng tái lập

Các giá trị then chốt ổn định qua hai vòng chạy độc lập trên các runtime và ngày khác nhau. Phép thử chính cho ipTM từng mô hình là 0,810 / 0,722 / 0,669 ở vòng cuối so với 0,811 / 0,723 / 0,698 ở vòng trước; đối chứng âm cho 0,187 / 0,181 / 0,154 so với 0,182 / 0,181 / 0,162. Khoảng cách giữa 0,19 và 0,8 vì vậy là thật chứ không phải nhiễu lấy mẫu.

Các dự đoán đơn phân, chạy riêng, cho pLDDT 94,1 và pTM 0,867 với NRAMP6-353; 93,4 và 0,839 với NRAMP6-251; 86,6 và 0,798 với NRAMP6-390; và 79,1 và 0,550 với s-NRAMP6: isoform ngắn là isoform gấp kém chắc chắn nhất trong bộ.

## 4. Thảo luận

### 4.1. Vì sao tạo tác này xuất hiện

Lời giải thích không bí ẩn. AlphaFold2 và biến thể cho phức hợp được huấn luyện trên các cấu trúc nguyên vẹn, và kiểu gấp l-NRAMP6 nguyên vẹn — cũng như kiểu gấp của cả 24 protein nền — đều hiện diện trong phân bố huấn luyện đó, trực tiếp hoặc qua các đồng đẳng gần. Đưa cho mô hình hai mảnh của một protein như vậy là đặt ra một bài toán mà nó thừa sức giải: không phải "hai chuỗi này có gắn nhau không?" mà "hai mảnh này vốn từ đâu ra?". Giao diện thu được chính là phần lõi bên trong của protein. Hình học của nó đúng, độ tin cậy cục bộ dự đoán của nó cao, và không điều nào trong đó là bằng chứng rằng hai mảnh gắn kết với nhau như hai phân tử riêng biệt *in vivo*.

Zhu và cs. (2023) đã thấy một trường hợp đơn lẻ của hiện tượng này khi một tetramer bị cắt dọc vị trí hoạt động được trả về như một dimer đầy tự tin. Đóng góp của chúng tôi là cho thấy hành vi ấy không phải ngoại lệ mà là điển hình, lượng hoá nó so với một phân bố nền tương xứng, và chỉ ra rằng hai chỉ số tin cậy được dùng rộng rãi nhất bất đồng với nhau về nó theo một chiều có hệ thống.

### 4.2. Ý nghĩa cho thực hành

Ba khuyến nghị được rút ra.

Thứ nhất, **mọi nghiên cứu dùng độ tin cậy của một cặp mảnh gấp đồng thời làm bằng chứng tương tác đều phải báo cáo một phân bố nền được tạo ra với cùng hình học cắt.** Các cặp protein nguyên vẹn ngẫu nhiên, vốn là đối chứng âm thông dụng trong sàng lọc tương tác dựa trên AlphaFold, không phục vụ mục đích này: như đối chứng âm của chúng tôi cho thấy, hai chuỗi nguyên vẹn không liên quan cho điểm quanh 0,19, cách rất xa dải của các cặp mảnh. Giả thuyết không phù hợp không phải "các protein không liên quan" mà là "những mảnh tuỳ ý của một protein cùng lớp".

Thứ hai, **chỉ riêng ipTM là không đủ cho các cặp mảnh, và pDockQ2 nên được báo cáo bên cạnh nó.** Trên phân bố nền của chúng tôi, hai chỉ số này bất đồng ở 8/24 mô hình và sẽ hậu thuẫn những kết luận trái ngược ở 7 trong số đó. Điều này không chứng minh rằng pDockQ2 đúng còn ipTM sai — chúng tôi không có cấu trúc thực nghiệm cho những cặp mảnh nhân tạo này nên không có chuẩn đối chiếu — nhưng nó chứng minh rằng một chỉ số đơn lẻ không thể gánh sức nặng suy luận mà các nghiên cứu cặp mảnh thường xuyên đặt lên nó.

Thứ ba, **một đối chứng cắt tuỳ ý trên chính protein đang nghiên cứu là rẻ và có sức chẩn đoán cao.** Trong trường hợp của chúng tôi, chỉ một job bổ sung, `ctrl_split_275`, đã đủ để cho thấy thiết kế không thể phân biệt giả thuyết với tạo tác. Nó tốn khoảng mười lăm phút GPU.

### 4.3. Ý nghĩa cho OsNRAMP6

Kết quả của chúng tôi không phải bằng chứng chống lại giả thuyết bù trừ. Nó là bằng chứng rằng gấp đồng thời không thể kiểm định giả thuyết ấy. Giả thuyết do Peris-Peris và cs. (2017) nêu ra vẫn còn bỏ ngỏ, như nó vẫn bỏ ngỏ từ khi được đặt ra lần đầu, và tiên nghiệm cấu trúc từ các NRAMP vi khuẩn đơn phân (Ehrnstorfer và cs., 2014, 2017) tiếp tục nghiêng về phía phủ định. Trả lời nó sẽ cần những bằng chứng mà gấp đồng thời không cung cấp được: đồng biểu hiện hai isoform trong cùng tế bào và mô, sự bảo toàn của sự kiện sai cắt nối intron 6 trong họ Hoà thảo, và một phép đo tương tác trực tiếp như bổ trợ huỳnh quang lưỡng phân tử (BiFC). Chúng tôi lưu ý rằng lớp điều hoà quanh locus này đã được biết là không bảo toàn — miR7695 chỉ phát hiện được ở *Oryza*, và trong *O. sativa* chỉ ở japonica (Campo và cs., 2013) — nên câu hỏi về sự bảo toàn phải được đặt ra cho chính sự kiện cắt nối chứ không phải cho lớp điều hoà miRNA của nó.

### 4.4. Hạn chế

Bộ nền gồm 24 protein, cho độ phân giải phân vị khoảng bốn điểm phần trăm; một bộ lớn hơn sẽ thu hẹp khoảng tin cậy của mọi tỉ lệ mà chúng tôi báo cáo. Toàn bộ protein nền là protein vận chuyển đa xuyên màng ở thực vật với đúng mười hai đoạn xuyên màng, được chọn khớp có chủ ý với đối tượng nghiên cứu, nên các giá trị định lượng không nên ngoại suy sang protein tan hay protein đa domain mà không có một phân bố nền riêng tương ứng. Mọi protein đều được gấp mà không có màng, một hạn chế mà bộ nền và phép thử cùng chịu như nhau, nên so sánh tương đối vẫn đứng vững dù các giá trị tuyệt đối thì không. Một số protein nền có thể oligomer hoá tự nhiên; điều đó sẽ làm nền **cao lên** và do đó khiến việc kết luận cặp isoform là đặc biệt trở nên *khó hơn* chứ không dễ hơn — một thiên lệch bảo thủ ngược chiều giả thuyết. Cuối cùng, kết quả của chúng tôi áp dụng cho AlphaFold2-Multimer; liệu AlphaFold3 (Abramson và cs., 2024) và các mô hình liên quan có hành xử tương tự hay không là một câu hỏi mở và có thể kiểm định.

## 5. Kết luận

Với các cặp mảnh gấp đồng thời của protein vận chuyển màng đa xuyên màng, ipTM cao là thứ phương pháp trả về theo mặc định. Trong một phân bố nền gồm 24 protein vận chuyển thực vật không liên quan, cắt theo những tỉ lệ chiều dài chuỗi khớp nhau, mọi cặp đều đạt ipTM ≥ 0,60 và hơn một phần ba vượt ngưỡng tin cậy quy ước 0,75, trong khi gần chín phần mười nằm dưới giá trị pDockQ2 tương ứng với một giao diện chấp nhận được. Hai chỉ số do đó cho hai phán quyết trái ngược trên cùng một bộ mô hình. Cặp isoform OsNRAMP6, vốn là động cơ của phân tích này, không có gì vượt trội trong phân bố nền ấy, và một chỗ cắt tuỳ ý trên chính protein đó còn cho điểm cao hơn. Điểm tin cậy của cặp mảnh, báo cáo mà không kèm một phân bố nền tương xứng, không thể phân biệt sự tương tác với sự ghép lại.

## Khả năng tiếp cận dữ liệu

Bộ nền đã khoá, các tài liệu tiền đăng ký, toàn bộ notebook ColabFold kể cả những bản đã bị thay thế, bảng chỉ số giao diện đầy đủ cho từng job và các hình của bản thảo đều có tại https://github.com/phinb-bio/OsNRAMP6-fragment-pair-background (CC BY 4.0). Mọi trình tự protein lấy từ UniProt theo các accession liệt kê ở Bảng 1.

## Sử dụng trí tuệ nhân tạo

Claude (Anthropic) được dùng để hỗ trợ viết mã cho quy trình dự đoán, trích xuất chỉ số, phân tích thống kê và tạo hình, cũng như hỗ trợ soạn thảo và biên tập văn bản bản thảo. Mọi kết quả tính toán đều do các script lưu kèm dữ liệu tạo ra; tác giả đã kiểm chứng toàn bộ giá trị số, đối chiếu mọi tài liệu trích dẫn với nguồn gốc, và chịu trách nhiệm hoàn toàn về nội dung.

## Tài trợ

[Sẽ bổ sung.]

## Xung đột lợi ích

Không có.

## Tài liệu tham khảo

Abramson,J. et al. (2024) Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature*, **630**, 493–500. doi:10.1038/s41586-024-07487-w

Basu,S. and Wallner,B. (2016) DockQ: a quality measure for protein–protein docking models. *PLOS ONE*, **11**, e0161879. doi:10.1371/journal.pone.0161879

Bellinzona,G. et al. (2024) Accelerating protein–protein interaction screens with reduced AlphaFold-Multimer sampling. *bioRxiv* preprint. doi:10.1101/2024.06.07.597882

Bozzi,A.T. et al. (2019) Structures in multiple conformations reveal distinct transition metal and proton pathways in an Nramp transporter. *eLife*, **8**, e41124. doi:10.7554/eLife.41124

Bryant,P. et al. (2022) Improved prediction of protein–protein interactions using AlphaFold2. *Nature Communications*, **13**, 1265. doi:10.1038/s41467-022-28865-w (xem thêm Author Correction, doi:10.1038/s41467-022-29480-5)

Campo,S. et al. (2013) Identification of a novel microRNA (miRNA) from rice that targets an alternatively spliced transcript of the *Nramp6* (*Natural resistance-associated macrophage protein 6*) gene involved in pathogen resistance. *New Phytologist*, **199**, 212–227. doi:10.1111/nph.12292

Ehrnstorfer,I.A. et al. (2014) Crystal structure of a SLC11 (NRAMP) transporter reveals the basis for transition-metal ion transport. *Nature Structural & Molecular Biology*, **21**, 990–996. doi:10.1038/nsmb.2904

Ehrnstorfer,I.A. et al. (2017) Structural and mechanistic basis of proton-coupled metal ion transport in the SLC11/NRAMP family. *Nature Communications*, **8**, 14033. doi:10.1038/ncomms14033

Evans,R. et al. (2021) Protein complex prediction with AlphaFold-Multimer. *bioRxiv* preprint. doi:10.1101/2021.10.04.463034

Genz,L.R. et al. (2025) Assessing scoring metrics for AlphaFold2 and AlphaFold3 protein complex predictions. *Protein Science*, **34**, e70327. doi:10.1002/pro.70327

Jumper,J. et al. (2021) Highly accurate protein structure prediction with AlphaFold. *Nature*, **596**, 583–589. doi:10.1038/s41586-021-03819-2

Kim,A.-R. et al. (2024) Enhanced protein–protein interaction discovery via AlphaFold-Multimer. *bioRxiv* preprint. doi:10.1101/2024.02.19.580970

Mani,A. and Sankaranarayanan,K. (2018) In silico analysis of natural resistance-associated macrophage protein (NRAMP) family of transporters in rice. *The Protein Journal*, **37**, 237–247. doi:10.1007/s10930-018-9773-y

Mirdita,M. et al. (2022) ColabFold: making protein folding accessible to all. *Nature Methods*, **19**, 679–682. doi:10.1038/s41592-022-01488-1

Phi,N.B. et al. (2021) Expression profiles of OsNramp6 transcript variants involving in Magnaporthe oryzae resistance and non-resistance of Vietnamese rice cultivars. *European Journal of Plant Pathology*. doi:10.1007/s10658-021-02375-9  <!-- TODO: volume va so trang -->

Peris-Peris,C. et al. (2017) Two NRAMP6 isoforms function as iron and manganese transporters and contribute to disease resistance in rice. *Molecular Plant-Microbe Interactions*, **30**, 385–398. doi:10.1094/MPMI-01-17-0005-R

Ray,S. et al. (2023) High-resolution structures with bound Mn2+ and Cd2+ map the metal import pathway in an Nramp transporter. *eLife*, **12**, e84006. doi:10.7554/eLife.84006

Schmid,E.W. and Walter,J.C. (2025) Predictomes, a classifier-curated database of AlphaFold-modeled protein–protein interactions. *Molecular Cell*, **85**, 1216–1232.e5. doi:10.1016/j.molcel.2025.01.034

Zhu,W. et al. (2023) Evaluation of AlphaFold-Multimer prediction on multi-chain protein complexes. *Bioinformatics*, **39**, btad424. doi:10.1093/bioinformatics/btad424

---

## Chú thích hình

**Hình 1. Các isoform OsNRAMP6 và hình học cắt áp cho bộ nền.**
(**A**) Năm isoform được xem xét, vẽ theo cách đánh số gốc của dạng 550 gốc. Các hộp là mười hai xoắn xuyên màng đã thẩm định thủ công của UniProt Q5QN13; mỗi isoform chỉ hiện những xoắn mà khoảng gốc của nó bao phủ. Hai isoform được gấp đồng thời trong phép thử chính được làm nổi. Vạch phía trên đánh dấu các gốc phối trí kim loại D88 và N91 (TM1) cùng S260 và V263 (TM6), gán theo đồng đẳng vị trí với ScaDMT. Dải tô đánh dấu các gốc 140–203, có mặt ở cả hai chuỗi được gấp. (**B**) Cùng phép cắt đó biểu diễn theo tỉ lệ chiều dài chuỗi: mảnh A trải 0,2527–0,8236 và mảnh B trải 0–0,3691, với vùng chồng lấn 0,1164. Mỗi protein trong 24 protein nền đều được cắt tại đúng các tỉ lệ này.

**Hình 2. Phép thử chính và ba đối chứng trên bốn chỉ số giao diện.**
Giá trị lấy từ mô hình rank_001 của mỗi job ColabFold. Đường đứt nét đánh dấu các ngưỡng khai báo trước khi chạy: ipTM 0,75, pLDDT giao diện 70, PAE giao diện 10 Å, và pDockQ2 0,23. Với PAE giao diện thì thấp hơn là tốt hơn; với ba chỉ số còn lại thì cao hơn là tốt hơn. Chỗ cắt tuỳ ý trên OsNRAMP6 tại gốc 275 vượt cặp isoform thật ở cả bốn chỉ số.

**Hình 3. Cặp isoform trong phân bố nền.**
Chấm xám là 24 job cặp mảnh nền; vạch dọc đậm là trung vị nền. Đường liền đánh dấu cặp isoform thật, đường đứt nét đánh dấu chỗ cắt tuỳ ý trên OsNRAMP6 tại gốc 275. (**A**) ipTM. (**B**) pDockQ2. Đối chứng âm không được vẽ: với ipTM 0,187 và pDockQ2 0,013, nó nằm dưới khoảng nền trên cả hai trục.

**Hình 4. ipTM và pDockQ2 cho hai phán quyết trái ngược trên cùng 24 mô hình.**
Mỗi chấm xám là một job cặp mảnh nền. Đường đứt nét dọc là ngưỡng tin cậy ipTM 0,75 khai báo trước khi chạy; đường đứt nét ngang là pDockQ2 0,23, ngưỡng "chấp nhận được" của CAPRI mà pDockQ2 thừa hưởng từ DockQ. Cột tô là vùng mà ipTM sẽ báo là tin cậy. Bảy trong 24 job nền được ipTM gọi là tin cậy và được pDockQ2 gọi là không chấp nhận được.


## Bảng

**Bảng 1.** Hai mươi bốn protein vận chuyển nền. Tất cả đều có đúng mười hai đoạn xuyên màng được thẩm định thủ công trong UniProt và không protein nào thuộc họ NRAMP/SLC11. Viết tắt tên họ, theo chú giải SIMILARITY của UniProt: MFS, siêu họ chất tạo thuận chính (PHS, đồng vận chuyển phosphate:H+; SP, cổng đường; NNP, cổng nitrate/nitrite; NaAC, đồng vận chuyển natri/anion); GPH, đồng vận chuyển cation glycoside–pentoside–hexuronide; CPA2, đối vận chuyển cation hoá trị một:proton 2; PiT, vận chuyển phosphate vô cơ; SLC13/DASS; MATE, đẩy đa kháng khuẩn; NCS2, đồng vận chuyển nucleobase:cation 2; PC-esterase.

| Accession | Protein (tên UniProt) | Loài | Dài | TM | Họ |
|---|---|---|---|---|---|
| B2CPI6 | Inorganic phosphate transporter 4 | *Petunia hybrida* | 529 | 12 | MFS — PHS |
| B5RHV8 | Inorganic phosphate transporter 4 | *Lotus japonicus* | 528 | 12 | MFS — PHS |
| B5X0N6 | K(+) efflux antiporter 6 | *Arabidopsis thaliana* | 597 | 12 | CPA2 — KEA |
| G7KDA1 | Inorganic phosphate transporter 8 | *Medicago truncatula* | 557 | 12 | MFS — PHS |
| O23492 | Inositol transporter 4 | *Arabidopsis thaliana* | 582 | 12 | MFS — SP |
| O80605 | Sucrose transporter SUC3 | *Arabidopsis thaliana* | 594 | 12 | GPH |
| O82811 | High-affinity nitrate transporter 2.1 | *Arabidopsis thaliana* | 530 | 12 | MFS — NNP |
| P23586 | Sugar transporter 1 | *Arabidopsis thaliana* | 522 | 12 | MFS — SP |
| Q05085 | Protein NRT1/ PTR FAMILY 6.3 | *Arabidopsis thaliana* | 590 | 12 | POT/PTR |
| Q0ILJ3 | Sucrose transporter SUT2 | *Oryza sativa* | 501 | 12 | GPH |
| Q10R54 | Sucrose transporter SUT1 | *Oryza sativa* | 538 | 12 | GPH |
| Q38954 | Inorganic phosphate transporter 2-1, chloroplastic | *Arabidopsis thaliana* | 587 | 12 | PiT |
| Q39228 | Sugar transporter 4 | *Arabidopsis thaliana* | 514 | 12 | MFS — SP |
| Q39231 | Sucrose transporter SUC2 | *Arabidopsis thaliana* | 512 | 12 | GPH |
| Q39232 | Sucrose transporter SUC1 | *Arabidopsis thaliana* | 513 | 12 | GPH |
| Q41364 | Dicarboxylate transporter 1, chloroplastic | *Spinacia oleracea* | 569 | 12 | SLC13/DASS |
| Q494P0 | Inorganic phosphate transporter 1-7 | *Arabidopsis thaliana* | 535 | 12 | MFS — PHS |
| Q4PSF4 | Protein DETOXIFICATION 52 | *Arabidopsis thaliana* | 508 | 12 | MATE |
| Q66GI9 | Probable anion transporter 4, chloroplastic | *Arabidopsis thaliana* | 533 | 12 | MFS — NaAC |
| Q66GQ5 | Protein REDUCED WALL ACETYLATION 3 | *Arabidopsis thaliana* | 540 | 12 | PC-esterase |
| Q69JW3 | Sucrose transporter SUT5 | *Oryza sativa* | 535 | 12 | GPH |
| Q6YK44 | Sucrose transporter SUT4 | *Oryza sativa* | 595 | 12 | GPH |
| Q84MA8 | Adenine/guanine permease AZG2 | *Arabidopsis thaliana* | 530 | 12 | NCS2 — Azg |
| Q8GSG4 | Inorganic phosphate transporter 4 | *Medicago truncatula* | 528 | 12 | MFS — PHS |

**Bảng 2.** Phép thử chính và ba đối chứng. Mọi giá trị lấy từ mô hình rank_001.

| Job | ipTM | pLDDT giao diện | PAE giao diện (Å) | pDockQ2 | Gốc giao diện |
|---|---|---|---|---|---|
| Cặp isoform (NRAMP6-353 + s-NRAMP6) | 0.810 | 73.4 | 11.7 | 0.175 | 214 + 109 |
| Cắt tuỳ ý OsNRAMP6 tại gốc 275 | 0.773 | 83.1 | 7.2 | 0.481 | 179 + 178 |
| Cặp mảnh không liên quan (OsPIP2;5) | 0.821 | 79.3 | 10.1 | 0.184 | 78 + 114 |
| Đối chứng âm (s-NRAMP6 + OsPIP2;5 nguyên vẹn) | 0.187 | 63.8 | 18.2 | 0.013 | 7 + 8 |

**Bảng 3.** Phân bố nền và vị trí của cặp isoform trong đó (n = 24). Phân vị theo quy ước hạng giữa. ipTM và pDockQ2 là hai chỉ số quyết định đã tiền đăng ký; pLDDT giao diện và PAE giao diện được khai báo là mô tả.

| Chỉ số | Nền: nhỏ nhất | Trung vị | Lớn nhất | Cặp isoform | Phân vị |
|---|---|---|---|---|---|
| ipTM | 0.613 | 0.732 | 0.847 | 0.810 | 70.8 |
| pDockQ2 | 0.012 | 0.079 | 0.851 | 0.175 | 70.8 |
| pLDDT giao diện | 55.8 | 71.5 | 95.0 | 73.4 | 58.3 |
| PAE giao diện (Å) | 2.9 | 11.4 | 18.8 | 11.7 | 60.4 |

## Tài liệu bổ sung

**Bảng bổ sung S1.** Chỉ số giao diện từng job cho cả 24 job cặp mảnh nền.

| Accession | ipTM | pDockQ2 | pLDDT giao diện | PAE giao diện (Å) |
|---|---|---|---|---|
| B2CPI6 | 0.736 | 0.0735 | 70.4 | 11.4 |
| B5RHV8 | 0.748 | 0.0594 | 70.2 | 11.4 |
| B5X0N6 | 0.673 | 0.0396 | 65.4 | 16.9 |
| G7KDA1 | 0.788 | 0.1720 | 75.7 | 10.2 |
| O23492 | 0.694 | 0.0548 | 67.5 | 12.0 |
| O80605 | 0.613 | 0.0456 | 68.5 | 12.8 |
| O82811 | 0.836 | 0.2200 | 75.5 | 10.7 |
| P23586 | 0.671 | 0.0430 | 63.8 | 13.3 |
| Q05085 | 0.683 | 0.0532 | 64.7 | 13.8 |
| Q0ILJ3 | 0.763 | 0.0597 | 71.0 | 11.7 |
| Q10R54 | 0.716 | 0.2080 | 78.0 | 9.4 |
| Q38954 | 0.637 | 0.0914 | 72.4 | 9.5 |
| Q39228 | 0.677 | 0.0663 | 65.4 | 12.1 |
| Q39231 | 0.814 | 0.1670 | 75.0 | 11.3 |
| Q39232 | 0.839 | 0.2150 | 76.7 | 11.0 |
| Q41364 | 0.843 | 0.8510 | 95.0 | 2.9 |
| Q494P0 | 0.729 | 0.0347 | 67.6 | 13.3 |
| Q4PSF4 | 0.847 | 0.3780 | 80.8 | 8.3 |
| Q66GI9 | 0.715 | 0.0272 | 61.9 | 16.0 |
| Q66GQ5 | 0.646 | 0.0117 | 55.8 | 18.8 |
| Q69JW3 | 0.811 | 0.1220 | 73.8 | 11.4 |
| Q6YK44 | 0.662 | 0.2350 | 77.1 | 9.1 |
| Q84MA8 | 0.815 | 0.2070 | 75.6 | 9.9 |
| Q8GSG4 | 0.745 | 0.0840 | 72.1 | 11.1 |

## Hình

*Khi nộp bài, bốn hình được tải lên thành bốn tệp ảnh riêng; ở đây chúng được chèn lại để tiện xem.*

![](fig1_isoforms_cut_geometry.png)

**Hình 1**

![](fig2_step3_metrics.png)

**Hình 2**

![](fig3_background_distribution.png)

**Hình 3**

![](fig4_metric_discordance.png)

**Hình 4**

---

---

# GHI CHÚ CHO TÁC GIẢ — XOÁ TRƯỚC KHI NỘP

**1. Tình trạng đã đọc của tài liệu tham khảo.** Trong các tài liệu được trích, hai bài đã đọc toàn văn trong quá trình chuẩn bị bản thảo này: Zhu và cs. (2023) và Basu & Wallner (2016). Peris-Peris và cs. (2017) và Campo và cs. (2013) đã đọc toàn văn ở giai đoạn trước của đề tài (xem ghi chú dự án). Những bài còn lại đã được xác định danh tính, DOI đã đối chiếu với Crossref và tóm tắt đã đọc, nhưng **chưa đọc toàn văn** khi soạn bản thảo: Jumper và cs. (2021), Evans và cs. (2021), Mirdita và cs. (2022), Bryant và cs. (2022), Ehrnstorfer và cs. (2014, 2017), Bozzi và cs. (2019), Ray và cs. (2023), Mani & Sankaranarayanan (2018), Kim và cs. (2024), Bellinzona và cs. (2024), Schmid & Walter (2025), Genz và cs. (2025), Abramson và cs. (2024). **Hãy đọc từng bài trước khi nộp** và xác nhận nhận định gán cho nó đúng là điều nó nói.

**2. Tuyên bố tính mới.** Phát biểu rằng chưa có công trình nào công bố phân bố nền cho cặp mảnh với hình học cắt khớp nhau chỉ dựa trên hai lượt tìm có chủ đích, **không phải** một lượt rà soát hệ thống có nhật ký truy vấn. Hãy chạy một lượt rà soát hệ thống trước khi nộp.

**3. Lực thống kê.** n = 24 là điểm yếu nhất của bài và là chỗ người phản biện sẽ đánh đầu tiên. Bộ ứng viên đã có sẵn 124 protein đã sàng; mở rộng lên n = 50–60 tốn thêm khoảng 7 giờ GPU T4 và sẽ thu hẹp mọi khoảng tin cậy. Nếu mở rộng, phải khai báo việc mở rộng **trước** khi chạy và phân tích lại toàn bộ.

**4. Đề xuất bổ sung.** Thêm khoảng tin cậy nhị thức cho mọi tỉ lệ đã báo cáo (37,5 %, 87,5 %, …) sẽ làm bài mạnh lên đáng kể và không tốn gì.

**5. Sai lệch đã sửa.** Tài liệu tiền đăng ký bước 3a ghi bộ nền trải 13 họ vận chuyển. Số đếm đã xác minh từ chú giải họ của UniProt là **12**. Bản thảo dùng 12.

**6. Còn phải bổ sung.** Phần Tài trợ; cân nhắc có thêm đồng tác giả hay không; URL kho GitHub cuối cùng và DOI của nó nếu lưu trữ trên Zenodo.

**7. Về hình vẽ.** Bốn hình đang ở tiếng Anh theo yêu cầu của bản nộp quốc tế. Nếu cần bản hình tiếng Việt cho báo cáo trong nước, script vẽ đã lưu và có thể sinh lại.
