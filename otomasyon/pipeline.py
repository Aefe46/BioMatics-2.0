"""
BioMatics otomasyon hattı (pipeline).

Elle yapılan işi sırayla yapar:
  1. Sorgu dizisini oku
  2. HMMER (phmmer ya da jackhmmer) ile veritabanında akrabaları ara
  3. Sonuç tablosunu (tblout) oku
  4. Süz: E-değeri, kendisi, garip harfler, uzunluk, kopyalar, en fazla N dizi
  5. Seçilen dizileri veritabanı dosyasından çek
  6. Her çalıştırma için ayrı bir klasör aç, input.fasta'yı yaz (sorgu en başta)
  7. BioMatics'i o klasörde çalıştır
  8. Ne yapıldığını rapor.json ve rapor.txt olarak kaydet

Komut satırından kullanım:
  python3 pipeline.py sorgu.fasta --db veri/uniprot_sprot.fasta
  python3 pipeline.py --help   (tüm ayarlar)
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime

from Bio import SeqIO

BURADA = os.path.dirname(os.path.abspath(__file__))

# Varsayılan ayarlar. Kodun içine gömmek yerine hepsi burada toplanıyor,
# komut satırından ya da arayüzden değiştirilebiliyor.
VARSAYILAN = {
    "db": os.path.join(BURADA, "veri", "ornek_db.fasta"),
    "biomatics": os.path.join(BURADA, "bin", "biomatics"),
    "runs_dir": os.path.join(BURADA, "runs"),
    "arac": "phmmer",          # phmmer: tek tur, hızlı. jackhmmer: tekrarlı, uzak akrabaları da bulur
    "jackhmmer_tur": 3,
    "evalue": 1e-5,            # bundan büyük E-değerli isabetler "tesadüf olabilir" diye atılır
    "max_dizi": 20,            # BioMatics yavaş; sorgu hariç en fazla bu kadar akraba
    "min_uzunluk_orani": 0.5,  # sorgunun yarısından kısa diziler atılır
    "max_uzunluk_orani": 2.0,  # sorgunun iki katından uzun diziler atılır
    "cpu": os.cpu_count() or 1,
    "biomatics_calistir": True,
    "biomatics_zaman_asimi": 3600,  # saniye
}

# BioMatics'in tanıdığı 20 amino asit. X, U, B, Z gibi harfler tanınmıyor.
STANDART_HARFLER = set("ACDEFGHIKLMNPQRSTVWY")

ADIMLAR = [
    ("oku", "Sorgu dizisi okunuyor"),
    ("ara", "HMMER ile akrabalar aranıyor"),
    ("tablo", "Sonuç tablosu okunuyor"),
    ("suz", "İsabetler süzülüyor"),
    ("cek", "Diziler veritabanından çekiliyor"),
    ("yaz", "input.fasta hazırlanıyor"),
    ("biomatics", "BioMatics hizalıyor"),
    ("rapor", "Rapor yazılıyor"),
]


class HatDurumu:
    """Çalıştırmanın durumunu durum.json dosyasında tutar.
    Arayüz bu dosyayı okuyarak ilerlemeyi gösterir."""

    def __init__(self, klasor):
        self.yol = os.path.join(klasor, "durum.json")
        self.veri = {
            "durum": "bekliyor",  # bekliyor, calisiyor, bitti, hata
            "adimlar": [{"kod": k, "ad": a, "durum": "bekliyor", "not": ""} for k, a in ADIMLAR],
            "hata": None,
            "baslangic": None,
            "bitis": None,
        }
        self.kaydet()

    def kaydet(self):
        gecici = self.yol + ".tmp"
        with open(gecici, "w", encoding="utf-8") as f:
            json.dump(self.veri, f, ensure_ascii=False, indent=2)
        os.replace(gecici, self.yol)  # yarım yazılmış dosya okunmasın diye

    def adim(self, kod, durum, not_=""):
        for a in self.veri["adimlar"]:
            if a["kod"] == kod:
                a["durum"] = durum
                if not_:
                    a["not"] = not_
        self.kaydet()


# ---------------------------------------------------------------- 1. oku

def sorguyu_oku(metin):
    """Kullanıcının yapıştırdığı metinden tek bir dizi çıkarır.
    Başlık satırı (>...) varsa adını alır, yoksa 'sorgu' der."""
    metin = metin.strip().lstrip("﻿")
    if not metin:
        raise ValueError("Dizi boş.")
    satirlar = metin.splitlines()
    ad = "sorgu"
    if satirlar[0].startswith(">"):
        ad = satirlar[0][1:].strip().split()[0] if satirlar[0][1:].strip() else "sorgu"
        satirlar = satirlar[1:]
        if any(s.startswith(">") for s in satirlar):
            raise ValueError("Birden fazla dizi var. Tek bir sorgu dizisi verin.")
    dizi = re.sub(r"\s+", "", "".join(satirlar)).upper()
    if not dizi:
        raise ValueError("Başlık var ama dizi yok.")
    yabanci = sorted(set(dizi) - set("ABCDEFGHIKLMNPQRSTUVWXYZ*"))
    if yabanci:
        raise ValueError(f"Dizide protein harfi olmayan karakterler var: {''.join(yabanci)}")
    dizi = dizi.rstrip("*")
    if len(dizi) < 10:
        raise ValueError("Dizi çok kısa (en az 10 harf olmalı).")
    return guvenli_ad(ad), dizi


def guvenli_ad(ad):
    """Swiss-Prot adı 'sp|P68871|HBB_HUMAN' ise 'P68871' yapar. Dosya ve FASTA başlığı için güvenli hale getirir."""
    parcalar = ad.split("|")
    if len(parcalar) >= 3 and parcalar[0] in ("sp", "tr"):
        ad = parcalar[1]
    return re.sub(r"[^A-Za-z0-9_.-]", "_", ad)[:40] or "sorgu"


# ---------------------------------------------------------------- 2. ara

def hmmer_calistir(sorgu_dosyasi, ayar, klasor):
    """phmmer ya da jackhmmer'ı çalıştırır, sonuç tablosunun yolunu döndürür.
    Elle yazdığımız komutun aynısını Python'dan çağırıyoruz."""
    tablo = os.path.join(klasor, "hmmer_isabetler.tbl")
    cikti = os.path.join(klasor, "hmmer_cikti.txt")
    komut = [ayar["arac"], "--tblout", tablo, "--noali", "--cpu", str(ayar["cpu"]),
             "-E", str(ayar["evalue"]), "-o", cikti]
    if ayar["arac"] == "jackhmmer":
        komut += ["-N", str(ayar["jackhmmer_tur"])]
    komut += [sorgu_dosyasi, ayar["db"]]
    sonuc = subprocess.run(komut, capture_output=True, text=True)
    if sonuc.returncode != 0:
        raise RuntimeError(f"{ayar['arac']} hata verdi:\n{sonuc.stderr.strip()}")
    return tablo, " ".join(komut)


# ---------------------------------------------------------------- 3. tablo

def tabloyu_oku(tablo):
    """HMMER'in --tblout dosyasını okur.
    '#' ile başlayan satırlar açıklama. Diğer her satır bir isabet:
    1. sütun hedefin adı, 5. sütun tüm dizi için E-değeri, 6. sütun puan."""
    isabetler = []
    gorulen = set()
    with open(tablo) as f:
        for satir in f:
            if satir.startswith("#") or not satir.strip():
                continue
            s = satir.split()
            ad = s[0]
            if ad in gorulen:  # jackhmmer'da aynı hedef bir kez yazılır ama yine de güvenli olalım
                continue
            gorulen.add(ad)
            isabetler.append({
                "ad": ad,
                "evalue": float(s[4]),
                "puan": float(s[5]),
                "aciklama": " ".join(s[18:]) if len(s) > 18 else "",
            })
    isabetler.sort(key=lambda h: h["evalue"])  # en kesin akrabalar en üstte
    return isabetler


# ---------------------------------------------------------------- 4-5. süz ve çek

def veritabani_indeksi(db):
    """Veritabanını bir kez indeksler, sonra ada göre anında dizi getirir.
    Telefon rehberine alfabetik sekme takmak gibi. İndeks diske yazılır,
    bir sonraki çalıştırmada yeniden kurulmaz."""
    indeks = db + ".idx.sqlite"
    return SeqIO.index_db(indeks, db, "fasta")


def suz_ve_cek(isabetler, sorgu_ad, sorgu_dizi, ayar):
    """Her isabete 'secildi' ya da elenme nedenini yazar ve seçilenlerin dizilerini döndürür."""
    db = veritabani_indeksi(ayar["db"])
    L = len(sorgu_dizi)
    gorulen_diziler = {sorgu_dizi}
    secilenler = []

    for h in isabetler:
        h["durum"] = ""
        if h["evalue"] > ayar["evalue"]:
            h["durum"] = "E-değeri yüksek"
            continue
        kayit = db.get(h["ad"])
        if kayit is None:
            h["durum"] = "veritabanında bulunamadı"
            continue
        dizi = str(kayit.seq).upper()
        h["uzunluk"] = len(dizi)
        if guvenli_ad(h["ad"]) == sorgu_ad:
            h["durum"] = "sorgunun kendisi"
            continue
        if dizi in gorulen_diziler:
            h["durum"] = "aynı dizi zaten var" if dizi != sorgu_dizi else "sorgunun kendisi"
            continue
        garip = set(dizi) - STANDART_HARFLER
        if garip:
            h["durum"] = f"tanınmayan harf: {''.join(sorted(garip))}"
            continue
        if len(dizi) < ayar["min_uzunluk_orani"] * L:
            h["durum"] = "çok kısa"
            continue
        if len(dizi) > ayar["max_uzunluk_orani"] * L:
            h["durum"] = "çok uzun"
            continue
        if len(secilenler) >= ayar["max_dizi"]:
            h["durum"] = "sınır doldu"
            continue
        h["durum"] = "seçildi"
        gorulen_diziler.add(dizi)
        secilenler.append((guvenli_ad(h["ad"]), dizi))

    db.close()
    return secilenler


# ---------------------------------------------------------------- 6. yaz

def fasta_yaz(yol, kayitlar, satir=60):
    with open(yol, "w") as f:
        for ad, dizi in kayitlar:
            f.write(f">{ad}\n")
            for i in range(0, len(dizi), satir):
                f.write(dizi[i:i + satir] + "\n")


def yeni_klasor(ayar, sorgu_ad):
    """Her çalıştırma kendi klasöründe olur. BioMatics hep aynı adla
    dosya yazdığı için iki iş aynı klasörde çalışırsa birbirini ezer."""
    zaman = datetime.now().strftime("%Y-%m-%d_%H%M%S")
    klasor = os.path.join(ayar["runs_dir"], f"{zaman}_{sorgu_ad}")
    os.makedirs(klasor, exist_ok=False)
    return klasor


# ---------------------------------------------------------------- 7. BioMatics

def biomatics_calistir(klasor, ayar):
    """BioMatics input.fasta'yı bulunduğu klasörde aradığı için onu iş klasörünün içinde çalıştırıyoruz."""
    exe = ayar["biomatics"]
    if not os.path.isfile(exe):
        raise RuntimeError(f"BioMatics bulunamadı: {exe}. README'deki derleme adımına bakın.")
    ortam = dict(os.environ, OMP_NUM_THREADS=str(ayar["cpu"]))
    with open(os.path.join(klasor, "biomatics_konsol.txt"), "w") as log:
        sonuc = subprocess.run([exe], cwd=klasor, stdout=log, stderr=subprocess.STDOUT,
                               env=ortam, timeout=ayar["biomatics_zaman_asimi"])
    if sonuc.returncode != 0:
        raise RuntimeError("BioMatics hata ile bitti. Ayrıntı: biomatics_konsol.txt")
    hizalama = os.path.join(klasor, "final_msa.fasta")
    if not os.path.isfile(hizalama):
        raise RuntimeError("BioMatics çalıştı ama final_msa.fasta üretmedi.")
    return hizalama


def hizalamayi_dogrula(hizalama, girdiler):
    """Güvenlik kontrolü: hizalamadaki her satırdan boşlukları silince
    girdideki dizi aynen geri gelmeli. Gelmezse BioMatics bir harfi kaybetmiş demektir."""
    cikti = {r.id: str(r.seq) for r in SeqIO.parse(hizalama, "fasta")}
    sorunlar = []
    for ad, dizi in girdiler:
        if ad not in cikti:
            sorunlar.append(f"{ad} çıktıda yok")
        elif cikti[ad].replace("-", "") != dizi:
            sorunlar.append(f"{ad} dizisi değişmiş")
    return sorunlar


def sorguyu_basa_al(hizalama, sorgu_ad):
    """BioMatics çıktının sırasını karıştırıyor. A3M gibi biçimlerde ilk satır
    sorgu kabul edildiği için sorguyu en başa alan bir kopya yazıyoruz."""
    kayitlar = [(r.id, str(r.seq)) for r in SeqIO.parse(hizalama, "fasta")]
    kayitlar.sort(key=lambda k: k[0] != sorgu_ad)
    yol = os.path.join(os.path.dirname(hizalama), "hizalama_sorgu_basta.fasta")
    with open(yol, "w") as f:
        for ad, dizi in kayitlar:
            f.write(f">{ad}\n{dizi}\n")
    return yol


# ---------------------------------------------------------------- 8. rapor

def rapor_yaz(klasor, rapor):
    with open(os.path.join(klasor, "rapor.json"), "w", encoding="utf-8") as f:
        json.dump(rapor, f, ensure_ascii=False, indent=2)
    a = rapor["ayarlar"]
    s = rapor["sayilar"]
    satirlar = [
        "BioMatics otomasyon raporu",
        "==========================",
        f"Tarih            : {rapor['tarih']}",
        f"Sorgu            : {rapor['sorgu']['ad']} ({rapor['sorgu']['uzunluk']} harf)",
        f"Veritabanı       : {a['db']}",
        f"Arama aracı      : {a['arac']}" + (f" ({a['jackhmmer_tur']} tur)" if a['arac'] == 'jackhmmer' else ""),
        f"HMMER komutu     : {rapor.get('hmmer_komutu', '')}",
        f"E-değeri eşiği   : {a['evalue']}",
        f"Uzunluk aralığı  : sorgunun {a['min_uzunluk_orani']} ile {a['max_uzunluk_orani']} katı",
        f"En fazla dizi    : {a['max_dizi']}",
        "",
        f"Bulunan isabet   : {s['isabet']}",
        f"Seçilen akraba   : {s['secilen']}",
        f"BioMatics'e giden: {s['secilen'] + 1} dizi (sorgu dahil)",
        "",
        "Süreler (saniye):",
    ]
    for k, v in rapor["sureler"].items():
        satirlar.append(f"  {k:<10} {v:.1f}")
    if rapor.get("dogrulama"):
        satirlar += ["", "Doğrulama sorunları:"] + [f"  - {x}" for x in rapor["dogrulama"]]
    if rapor.get("hata"):
        satirlar += ["", f"HATA: {rapor['hata']}"]
    with open(os.path.join(klasor, "rapor.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(satirlar) + "\n")


# ---------------------------------------------------------------- hepsini birleştir

def hatti_calistir(sorgu_metni, ayar=None, klasor=None):
    """Bütün adımları sırayla çalıştırır. Klasör verilmezse yenisini açar.
    Hata olursa durum.json'a ve rapora yazar, sonra hatayı yukarı iletir."""
    ayar = {**VARSAYILAN, **(ayar or {})}
    sorgu_ad, sorgu_dizi = sorguyu_oku(sorgu_metni)
    if klasor is None:
        klasor = yeni_klasor(ayar, sorgu_ad)
    durum = HatDurumu(klasor)
    durum.veri.update(durum="calisiyor", baslangic=time.time(), sorgu=sorgu_ad)
    durum.kaydet()

    rapor = {
        "tarih": datetime.now().isoformat(timespec="seconds"),
        "sorgu": {"ad": sorgu_ad, "uzunluk": len(sorgu_dizi), "dizi": sorgu_dizi},
        "ayarlar": {k: ayar[k] for k in ("db", "arac", "jackhmmer_tur", "evalue", "max_dizi",
                                         "min_uzunluk_orani", "max_uzunluk_orani", "cpu")},
        "sayilar": {"isabet": 0, "secilen": 0},
        "sureler": {},
        "isabetler": [],
    }
    simdiki = None
    try:
        simdiki = "oku"
        sorgu_dosyasi = os.path.join(klasor, "sorgu.fasta")
        fasta_yaz(sorgu_dosyasi, [(sorgu_ad, sorgu_dizi)])
        durum.adim("oku", "bitti", f"{sorgu_ad}, {len(sorgu_dizi)} harf")

        simdiki = "ara"
        durum.adim("ara", "calisiyor")
        t = time.time()
        tablo, komut = hmmer_calistir(sorgu_dosyasi, ayar, klasor)
        rapor["hmmer_komutu"] = komut
        rapor["sureler"]["arama"] = time.time() - t
        durum.adim("ara", "bitti", f"{rapor['sureler']['arama']:.1f} sn")

        simdiki = "tablo"
        isabetler = tabloyu_oku(tablo)
        rapor["sayilar"]["isabet"] = len(isabetler)
        durum.adim("tablo", "bitti", f"{len(isabetler)} isabet")
        if not isabetler:
            raise RuntimeError("Hiç akraba bulunamadı. E-değeri eşiğini büyütmeyi ya da daha büyük bir veritabanı kullanmayı deneyin.")

        simdiki = "suz"
        durum.adim("suz", "calisiyor", "veritabanı indeksi hazırlanıyor (ilk seferde uzun sürebilir)")
        t = time.time()
        secilenler = suz_ve_cek(isabetler, sorgu_ad, sorgu_dizi, ayar)
        rapor["sureler"]["suzme"] = time.time() - t
        rapor["isabetler"] = isabetler
        rapor["sayilar"]["secilen"] = len(secilenler)
        durum.adim("suz", "bitti", f"{len(secilenler)} akraba seçildi")
        durum.adim("cek", "bitti", f"{len(secilenler)} dizi")
        if not secilenler:
            raise RuntimeError("Süzgeçten hiç dizi geçmedi. Ayarları gevşetmeyi deneyin.")

        simdiki = "yaz"
        girdiler = [(sorgu_ad, sorgu_dizi)] + secilenler  # sorgu en başta
        fasta_yaz(os.path.join(klasor, "input.fasta"), girdiler)
        durum.adim("yaz", "bitti", f"{len(girdiler)} dizi")
        rapor_yaz(klasor, rapor)  # BioMatics uzun sürerse ara rapor dursun

        simdiki = "biomatics"
        if ayar["biomatics_calistir"]:
            durum.adim("biomatics", "calisiyor")
            t = time.time()
            hizalama = biomatics_calistir(klasor, ayar)
            rapor["sureler"]["biomatics"] = time.time() - t
            rapor["dogrulama"] = hizalamayi_dogrula(hizalama, girdiler)
            sorguyu_basa_al(hizalama, sorgu_ad)
            durum.adim("biomatics", "bitti", f"{rapor['sureler']['biomatics']:.1f} sn")
        else:
            durum.adim("biomatics", "atlandi", "ayarlarda kapalı")

        simdiki = "rapor"
        rapor_yaz(klasor, rapor)
        durum.adim("rapor", "bitti")
        durum.veri.update(durum="bitti", bitis=time.time())
        durum.kaydet()
        return klasor

    except Exception as e:
        rapor["hata"] = str(e)
        rapor_yaz(klasor, rapor)
        if simdiki:
            durum.adim(simdiki, "hata")
        durum.veri.update(durum="hata", hata=str(e), bitis=time.time())
        durum.kaydet()
        raise


def main():
    p = argparse.ArgumentParser(description="Bir protein dizisinin akrabalarını HMMER ile bulup BioMatics ile hizalar.")
    p.add_argument("sorgu", help="Tek dizili FASTA dosyası")
    p.add_argument("--db", default=VARSAYILAN["db"], help="Aranacak veritabanı (FASTA)")
    p.add_argument("--biomatics", default=VARSAYILAN["biomatics"], help="BioMatics programının yolu")
    p.add_argument("--runs-dir", default=VARSAYILAN["runs_dir"], help="Çalıştırma klasörlerinin açılacağı yer")
    p.add_argument("--arac", choices=["phmmer", "jackhmmer"], default=VARSAYILAN["arac"])
    p.add_argument("--tur", type=int, default=VARSAYILAN["jackhmmer_tur"], help="jackhmmer tur sayısı")
    p.add_argument("--evalue", type=float, default=VARSAYILAN["evalue"])
    p.add_argument("--max-dizi", type=int, default=VARSAYILAN["max_dizi"])
    p.add_argument("--min-oran", type=float, default=VARSAYILAN["min_uzunluk_orani"])
    p.add_argument("--max-oran", type=float, default=VARSAYILAN["max_uzunluk_orani"])
    p.add_argument("--cpu", type=int, default=VARSAYILAN["cpu"])
    p.add_argument("--biomatics-yok", action="store_true", help="Sadece dizileri topla, BioMatics'i çalıştırma")
    a = p.parse_args()

    ayar = {
        "db": a.db, "biomatics": a.biomatics, "runs_dir": a.runs_dir, "arac": a.arac,
        "jackhmmer_tur": a.tur, "evalue": a.evalue, "max_dizi": a.max_dizi,
        "min_uzunluk_orani": a.min_oran, "max_uzunluk_orani": a.max_oran, "cpu": a.cpu,
        "biomatics_calistir": not a.biomatics_yok,
    }
    with open(a.sorgu) as f:
        metin = f.read()
    try:
        klasor = hatti_calistir(metin, ayar)
    except Exception as e:
        print(f"HATA: {e}", file=sys.stderr)
        sys.exit(1)
    print(open(os.path.join(klasor, "rapor.txt"), encoding="utf-8").read())
    print(f"Sonuçlar: {klasor}")


if __name__ == "__main__":
    main()
