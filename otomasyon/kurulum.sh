#!/usr/bin/env bash
# BioMatics otomasyonu için kurulum (Ubuntu / WSL / okul sunucusu).
# Kullanım: bash kurulum.sh            -> araçları kurar, BioMatics'i derler
#           bash kurulum.sh swissprot  -> ayrıca Swiss-Prot'u indirir (yaklaşık 90 MB, açılınca ~280 MB)
set -euo pipefail
cd "$(dirname "$0")"

echo "== 1/4 HMMER"
if ! command -v phmmer >/dev/null 2>&1; then
  if command -v apt-get >/dev/null 2>&1 && sudo -n true 2>/dev/null; then
    sudo apt-get update -qq && sudo apt-get install -y -qq hmmer
  elif command -v conda >/dev/null 2>&1; then
    conda install -y -c bioconda hmmer
  else
    echo "HMMER kurulamadı. 'sudo apt install hmmer' ya da 'conda install -c bioconda hmmer' deneyin." >&2
    exit 1
  fi
fi
phmmer -h | sed -n 2p

echo "== 2/4 Python paketleri"
python3 -m pip install -q -r requirements.txt 2>/dev/null || python3 -m pip install -q --break-system-packages -r requirements.txt

echo "== 3/4 BioMatics"
if [[ ! -x bin/biomatics ]]; then
  # BioMatics kaynak kodu bu klasörün bir üstünde (reponun kökü)
  KAYNAK=..
  mkdir -p bin
  OMP=-fopenmp
  echo 'int main(){}' | g++ -x c++ - -fopenmp -o /dev/null 2>/dev/null || OMP=""
  g++ -O3 -DNDEBUG -std=c++17 $OMP $KAYNAK/main_final_syntax_ok.cpp $KAYNAK/blosum62.cpp \
      -I$KAYNAK -o bin/biomatics
fi
echo "bin/biomatics hazır"

echo "== 4/4 Veritabanı"
if [[ "${1:-}" == "swissprot" && ! -f veri/uniprot_sprot.fasta ]]; then
  curl -L -o veri/uniprot_sprot.fasta.gz \
    https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
  gunzip veri/uniprot_sprot.fasta.gz
fi
ls -lh veri/*.fasta

echo
echo "Kurulum tamam. Arayüz için: python3 app.py   (sonra tarayıcıda http://127.0.0.1:5000)"
