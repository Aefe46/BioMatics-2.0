"""
BioMatics otomasyonu için web arayüzü.

Çalıştırma:
  python3 app.py                 -> http://127.0.0.1:5000
  python3 app.py --host 0.0.0.0  -> sunucuda, ağdaki diğer bilgisayarlar da açabilsin diye

İşler tek bir kuyrukta sırayla çalışır. BioMatics işlemciyi tamamen kullandığı için
iki işi aynı anda çalıştırmak ikisini de yavaşlatır.
"""

import argparse
import glob
import json
import os
import queue
import re
import threading
import time
import traceback

from flask import Flask, abort, jsonify, redirect, render_template, request, send_from_directory, url_for
from Bio import SeqIO

import pipeline

app = Flask(__name__)
AYAR = dict(pipeline.VARSAYILAN)
VERI_KLASORU = os.path.join(pipeline.BURADA, "veri")

is_kuyrugu = queue.Queue()


def isci():
    while True:
        klasor, metin, ayar = is_kuyrugu.get()
        try:
            pipeline.hatti_calistir(metin, ayar, klasor)
        except Exception:
            traceback.print_exc()  # hata zaten durum.json'a yazıldı
        finally:
            is_kuyrugu.task_done()


def veritabanlari():
    """veri/ klasöründeki FASTA dosyaları (indeks dosyaları hariç)."""
    dosyalar = []
    for yol in sorted(glob.glob(os.path.join(VERI_KLASORU, "*.fasta")) + glob.glob(os.path.join(VERI_KLASORU, "*.fa"))):
        if "sorgu" in os.path.basename(yol):
            continue
        dosyalar.append({"yol": yol, "ad": os.path.basename(yol),
                         "boyut_mb": os.path.getsize(yol) / 1e6})
    if AYAR["db"] not in [d["yol"] for d in dosyalar] and os.path.isfile(AYAR["db"]):
        dosyalar.insert(0, {"yol": AYAR["db"], "ad": os.path.basename(AYAR["db"]),
                            "boyut_mb": os.path.getsize(AYAR["db"]) / 1e6})
    return dosyalar


def klasor_yolu(is_id):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", is_id):
        abort(404)
    yol = os.path.join(AYAR["runs_dir"], is_id)
    if not os.path.isdir(yol):
        abort(404)
    return yol


def json_oku(yol):
    try:
        with open(yol, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, json.JSONDecodeError):
        return None


def gecmis_isler(limit=15):
    isler = []
    if not os.path.isdir(AYAR["runs_dir"]):
        return isler
    for ad in sorted(os.listdir(AYAR["runs_dir"]), reverse=True)[:limit]:
        d = json_oku(os.path.join(AYAR["runs_dir"], ad, "durum.json")) or {}
        r = json_oku(os.path.join(AYAR["runs_dir"], ad, "rapor.json")) or {}
        isler.append({
            "id": ad,
            "sorgu": d.get("sorgu") or r.get("sorgu", {}).get("ad", "?"),
            "durum": d.get("durum", "?"),
            "secilen": r.get("sayilar", {}).get("secilen"),
            "tarih": ad[:17].replace("_", " "),
        })
    return isler


@app.route("/")
def ana_sayfa():
    ornek = open(os.path.join(VERI_KLASORU, "ornek_sorgu_HBB_HUMAN.fasta")).read()
    return render_template("index.html", dbler=veritabanlari(), ayar=AYAR, isler=gecmis_isler(),
                           ornek=ornek, hata=request.args.get("hata"), metin="")


@app.route("/baslat", methods=["POST"])
def baslat():
    metin = request.form.get("dizi", "")
    dosya = request.files.get("dosya")
    if dosya and dosya.filename:
        metin = dosya.read().decode("utf-8", errors="replace")

    def geri(hata):
        return render_template("index.html", dbler=veritabanlari(), ayar=AYAR, isler=gecmis_isler(),
                               ornek=open(os.path.join(VERI_KLASORU, "ornek_sorgu_HBB_HUMAN.fasta")).read(),
                               hata=hata, metin=metin), 400

    try:
        sorgu_ad, _ = pipeline.sorguyu_oku(metin)
    except ValueError as e:
        return geri(str(e))

    izinli_db = {d["yol"] for d in veritabanlari()}
    db = request.form.get("db", AYAR["db"])
    if db not in izinli_db:
        return geri("Geçersiz veritabanı seçimi.")
    try:
        ayar = {
            **AYAR,
            "db": db,
            "arac": request.form.get("arac", "phmmer") if request.form.get("arac") in ("phmmer", "jackhmmer") else "phmmer",
            "jackhmmer_tur": max(1, min(10, int(request.form.get("tur", AYAR["jackhmmer_tur"])))),
            "evalue": float(request.form.get("evalue", AYAR["evalue"])),
            "max_dizi": max(1, min(500, int(request.form.get("max_dizi", AYAR["max_dizi"])))),
            "min_uzunluk_orani": float(request.form.get("min_oran", AYAR["min_uzunluk_orani"])),
            "max_uzunluk_orani": float(request.form.get("max_oran", AYAR["max_uzunluk_orani"])),
            "biomatics_calistir": request.form.get("biomatics") == "on",
        }
    except ValueError:
        return geri("Ayarlardan biri sayı değil.")

    os.makedirs(ayar["runs_dir"], exist_ok=True)
    klasor = pipeline.yeni_klasor(ayar, sorgu_ad)
    with open(os.path.join(klasor, "durum.json"), "w", encoding="utf-8") as f:
        json.dump({"durum": "sirada", "sorgu": sorgu_ad, "adimlar": [], "kuyruk": is_kuyrugu.qsize()}, f)
    is_kuyrugu.put((klasor, metin, ayar))
    return redirect(url_for("is_sayfasi", is_id=os.path.basename(klasor)))


@app.route("/is/<is_id>")
def is_sayfasi(is_id):
    klasor_yolu(is_id)
    return render_template("is.html", is_id=is_id)


@app.route("/api/is/<is_id>")
def is_durumu(is_id):
    klasor = klasor_yolu(is_id)
    durum = json_oku(os.path.join(klasor, "durum.json")) or {"durum": "bilinmiyor", "adimlar": []}
    rapor = json_oku(os.path.join(klasor, "rapor.json"))
    cevap = {"durum": durum, "rapor": rapor, "simdi": time.time()}
    hizalama = os.path.join(klasor, "hizalama_sorgu_basta.fasta")
    if durum.get("durum") == "bitti" and os.path.isfile(hizalama):
        cevap["hizalama"] = [{"ad": r.id, "dizi": str(r.seq)} for r in SeqIO.parse(hizalama, "fasta")]
    cevap["dosyalar"] = [f for f in INDIRILEBILIR if os.path.isfile(os.path.join(klasor, f))]
    return jsonify(cevap)


INDIRILEBILIR = ["hizalama_sorgu_basta.fasta", "final_msa.fasta", "final_msa.a3m", "input.fasta",
                 "rapor.txt", "rapor.json", "hmmer_isabetler.tbl", "hmmer_cikti.txt",
                 "biomatics_konsol.txt", "msa_debug.log"]


@app.route("/dosya/<is_id>/<ad>")
def dosya(is_id, ad):
    if ad not in INDIRILEBILIR:
        abort(404)
    return send_from_directory(klasor_yolu(is_id), ad, as_attachment=request.args.get("indir") == "1",
                               mimetype="text/plain")


def main():
    p = argparse.ArgumentParser(description="BioMatics otomasyon arayüzü")
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=5000)
    p.add_argument("--db", default=AYAR["db"], help="Varsayılan veritabanı")
    p.add_argument("--biomatics", default=AYAR["biomatics"])
    p.add_argument("--runs-dir", default=AYAR["runs_dir"])
    p.add_argument("--cpu", type=int, default=AYAR["cpu"])
    a = p.parse_args()
    AYAR.update(db=os.path.abspath(a.db), biomatics=os.path.abspath(a.biomatics),
                runs_dir=os.path.abspath(a.runs_dir), cpu=a.cpu)
    threading.Thread(target=isci, daemon=True).start()
    print(f"Arayüz: http://{a.host}:{a.port}")
    app.run(host=a.host, port=a.port, debug=False, threaded=True)


if __name__ == "__main__":
    main()
