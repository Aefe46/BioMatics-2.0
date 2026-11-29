# BioMatics Otomasyon

Bir protein dizisi veriyorsun. Sistem veritabanında **HMMER** ile akrabalarını arıyor, güvenilir olanları seçiyor, **BioMatics**'e veriyor ve hizalamayı gösteriyor. Daha önce elle yapılan "dizileri bul, FASTA'ya koy, `input.fasta` yap, çalıştır, çıktıyı taşı" işinin hepsi tek adımda yapılıyor.

```
sorgu dizisi → HMMER araması → sonuç tablosu → süzme → dizileri çekme → input.fasta → BioMatics → hizalama + rapor
```

## Kurulum

Linux gerekiyor (Ubuntu, Windows'ta WSL ya da okul sunucusu). HMMER Windows'ta doğrudan çalışmıyor.

```bash
cd otomasyon
bash kurulum.sh             # HMMER, Python paketleri, BioMatics (reponun kökündeki kodu derler)
bash kurulum.sh swissprot   # ayrıca Swiss-Prot'u indirir (~90 MB, açılınca ~280 MB)
```

Swiss-Prot'u elle indirmek istersen: `uniprot_sprot.fasta.gz` dosyasını UniProt FTP'den (knowledgebase/complete) indir, açıp `veri/` klasörüne koy.

## Kullanım

**Arayüz:**
```bash
python3 app.py                 # tarayıcıda http://127.0.0.1:5000
python3 app.py --host 0.0.0.0  # sunucuda; ağdaki diğer bilgisayarlar sunucu-adresi:5000 ile açar
```
`veri/` klasörüne konan her `.fasta` dosyası arayüzde veritabanı olarak seçilebilir.

**Komut satırı:**
```bash
python3 pipeline.py sorgu.fasta --db veri/uniprot_sprot.fasta
python3 pipeline.py sorgu.fasta --db veri/uniprot_sprot.fasta --arac jackhmmer --max-dizi 30
python3 pipeline.py --help     # bütün ayarlar
```

Her çalıştırma `runs/<tarih>_<sorgu>/` altında kendi klasörüne yazılır.

| Dosya | Ne |
|---|---|
| `hizalama_sorgu_basta.fasta` | Hizalama, sorgu en üstte |
| `final_msa.fasta`, `final_msa.a3m` | BioMatics'in ham çıktıları |
| `input.fasta` | BioMatics'e verilen diziler (sorgu ilk sırada) |
| `rapor.txt`, `rapor.json` | Hangi ayarla, hangi komutla ne bulundu, ne seçildi, ne kadar sürdü |
| `hmmer_isabetler.tbl` | HMMER'in ham sonuç tablosu |
| `durum.json` | Arayüzün ilerlemeyi okuduğu dosya |

## Ayarlar ve nedenleri

| Ayar | Varsayılan | Neden |
|---|---|---|
| Araç | `phmmer` | Tek tur, hızlı. `jackhmmer` bulduklarıyla modeli güncelleyip tekrar arar, uzak akrabaları da bulur ama daha yavaştır. |
| E-değeri eşiği | `1e-5` | "Bu benzerlik tesadüf mü?" ölçüsü. Küçük olan daha kesin. |
| En fazla dizi | `20` | BioMatics yavaş: 20 dizi, 150 harf yaklaşık 40 saniye. |
| Uzunluk aralığı | sorgunun 0,5–2 katı | Çok kısa parçalar ve çok uzun, başka bölgeler içeren proteinler hizalamayı bozar. |

Süzgeç sırası: E-değeri, veritabanında var mı, sorgunun kendisi mi, aynı dizi daha önce alındı mı, BioMatics'in tanımadığı harf (X, U, B, Z) var mı, uzunluk, sınır doldu mu. Arayüzdeki tabloda her dizinin neden seçildiği ya da elendiği yazar.

## Tasarım kararları

- **Her iş kendi klasöründe.** BioMatics hep `input.fasta`'yı okuyup hep aynı adlarla yazıyor. Ortak sunucuda iki iş aynı klasörde çalışırsa birbirini ezer.
- **İşler tek kuyrukta sırayla.** BioMatics işlemcinin hepsini kullanıyor; iki iş aynı anda çalışırsa ikisi de yavaşlar.
- **Dizileri Biopython ile çekiyoruz** (`SeqIO.index_db`). HMMER'in `esl-sfetch` aracı Ubuntu paketinde gelmiyor. İndeks ilk çalıştırmada `veri/<db>.idx.sqlite` olarak bir kez kurulur.
- **Doğrulama.** BioMatics bittikten sonra her satırdan boşluklar silinince girdideki dizinin aynen geri geldiği kontrol edilir. Gelmezse arayüzde uyarı çıkar.
- **Sorgu en üstte.** BioMatics çıktı sırasını karıştırıyor; `hizalama_sorgu_basta.fasta` sorguyu başa alır.
- **Her şey kayıtlı.** `rapor.json` çalıştırılan HMMER komutunu ve bütün ayarları tutar, böylece her sonuç tekrar üretilebilir.

## Bilinen sınırlar

- Test için gelen `veri/ornek_db.fasta`, HMMER'in örnek verisinden yapıldı: 45 globin ve karşılaştırma için 136 alakasız protein (kinaz, fn3). Gerçek kullanım için Swiss-Prot ya da UniRef90 gerekir.
- Hizalamanın kalitesi BioMatics'e ait. Bu yazılım doğru dizileri toplayıp BioMatics'e doğru biçimde veriyor; BioMatics'in puanlamasındaki sorunlar ayrı bir iş.
- Çok benzeyen dizileri eleme (CD-HIT gibi) henüz yok; şimdilik sadece birebir aynı diziler eleniyor.
- Arayüzde kullanıcı girişi yok. Sunucuda herkese açmadan önce düşünülmeli.
