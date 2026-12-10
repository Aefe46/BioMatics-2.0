"""
blosum62_table.py - matrisi blosum62.h / blosum62.cpp'den çekip alt-üçgen ısı haritası çizer.

Kullanım:  python blosum62_table.py [--dir <blosum62.h'nin klasörü>] [--similarity] [--out x.png]
Gerekli:   g++, numpy, matplotlib
"""
import argparse, os, subprocess, tempfile
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

DRIVER = r'''
#include "blosum62.h"
#include <cstdio>
void logDebug(const std::string&) {}
void logError(const std::string&) {}
void logInfo(const std::string&) {}
int main() {
    auto m = getRealBlosumLogOddsMatrix();
    for (char c : AA) std::printf("%c ", c);
    std::printf("\n");
    for (auto& row : m) { for (double v : row) std::printf("%.17g ", v); std::printf("\n"); }
}
'''

def load_matrix(src_dir):
    with tempfile.TemporaryDirectory() as tmp:
        cpp, exe = os.path.join(tmp, "d.cpp"), os.path.join(tmp, "d")
        open(cpp, "w").write(DRIVER)
        subprocess.run(["g++", "-std=c++17", "-I", src_dir, cpp,
                        os.path.join(src_dir, "blosum62.cpp"), "-o", exe], check=True)
        lines = subprocess.run([exe], capture_output=True, text=True, check=True).stdout.splitlines()
    return lines[0].split(), np.array([[float(x) for x in l.split()] for l in lines[1:]])

def plot(aa, m, out, title):
    n = len(aa)
    data = np.ma.array(m, mask=np.triu(np.ones_like(m, bool), k=1))
    norm = TwoSlopeNorm(vmin=min(m.min(), -1e-9), vcenter=0, vmax=max(m.max(), 1e-9))
    cmap = plt.get_cmap("RdYlGn").copy(); cmap.set_bad("white")
    fig, ax = plt.subplots(figsize=(12, 11))
    im = ax.imshow(data, cmap=cmap, norm=norm)
    for i in range(n):
        for j in range(i + 1):
            ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center", fontsize=7)
    ax.set_xticks(range(n)); ax.set_xticklabels(aa)
    ax.set_yticks(range(n)); ax.set_yticklabels(aa)
    ax.xaxis.tick_top(); ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    fig.colorbar(im, ax=ax, shrink=0.6, label="Skor")
    ax.set_title(title, pad=30)
    fig.savefig(out, dpi=200, bbox_inches="tight")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--similarity", action="store_true", help="işareti çevir (+ = benzer)")
    ap.add_argument("--out", default="blosum62_table.png")
    a = ap.parse_args()
    aa, m = load_matrix(a.dir)
    if a.similarity: m = -m
    plot(aa, m, a.out, "getRealBlosumLogOddsMatrix()" + (" (-maliyet)" if a.similarity else ""))
    print("Kaydedildi:", a.out)
