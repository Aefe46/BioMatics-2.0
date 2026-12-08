#!/usr/bin/env bash
# BioMatics otomasyonu için kurulum (Ubuntu / WSL / okul sunucusu).
# Hiçbir veritabanı indirilmez: veriler çalışırken UniProt API'sinden istenir.
# Kullanım: bash kurulum.sh
set -euo pipefail
cd "$(dirname "$0")"

echo "== 1/2 Python paketleri"
python3 -m pip install -q -r requirements.txt 2>/dev/null || python3 -m pip install -q --break-system-packages -r requirements.txt

echo "== 2/2 BioMatics 2.0 ve 1.0"
# BioMatics kaynak kodu bu klasörün bir üstünde (reponun kökü); 1.0 ise ../biomatics_1.0 içinde
OMP=-fopenmp
echo 'int main(){}' | g++ -x c++ - -fopenmp -o /dev/null 2>/dev/null || OMP=""
derle() {  # derle <kaynak klasörü> <çıktı>
  local kaynak=$1 cikti=$2
  if [[ -x $cikti ]]; then echo "$cikti zaten var"; return; fi
  if [[ ! -f $kaynak/main_final_syntax_ok.cpp ]]; then
    echo "BioMatics kaynak kodu bulunamadı ($kaynak). Bu klasör BioMatics-2.0 reposunun içinde olmalı." >&2
    exit 1
  fi
  mkdir -p bin
  g++ -O3 -DNDEBUG -std=c++17 $OMP "$kaynak/main_final_syntax_ok.cpp" "$kaynak/blosum62.cpp" -I"$kaynak" -o "$cikti"
  echo "$cikti hazır"
}
derle .. bin/biomatics
derle ../biomatics_1.0 bin/biomatics-1.0

echo
echo "Kurulum tamam. Arayüz için: python3 app.py   (sonra tarayıcıda http://127.0.0.1:5000)"
