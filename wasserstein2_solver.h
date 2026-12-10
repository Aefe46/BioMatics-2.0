#pragma once
// ===========================================================================
// 2-Wasserstein (W2) mesafesi, BLOSUM62 benzerlik skorları üzerinden.
//
// Genel fikir:
//   blosum62 den alınan benzerlik değerlerini kullanarak, fonksiyona verilen 2 dağılım(aminoasit dizisinin Counter ı) arasındaki taşıma maliyeti ölçülür.
//   bu taşıma maliyeti solveTransport() fonksiyonuyla çözülür, bu fonksiyon çalışırken 2 aminoasit in birbirine dönüşümünün maliyetine ihtiyaç duyar.
//   Aminoasitlerin birbirine dönüşümünün maliyeti c_ij, bu 2 amionasit arasındaki mesafenin karesi olarak tanımlanır. c_ij = d_ij ** 2
//   2 Aminoasit arasındaki mesafe d_ij = bu 2 aminoasitin arasındaki fark olarak tanımlanır ve hesabında blosum62 tablosu kullaılır
//   d_ij = (S[i]-S[j]) olarak verilebilir fakat bu gösterim anlamsızdır çünkü S matrisi(blosum62), 2 matrisin 
//   birbirine dönüşümünü verdiğinden dolayı 2 boyutludur. bundan ötürü denklemde iki tarafın da karesi alınarak
//   d_ij ** 2 = (S[i][i] ** 2) - 2 * S[i][j] + (S[j][j] ** 2) olarak formülüne ulaşılır
//   ana formül ise = c_ij = d_ij ** 2 = (S[i][i] ** 2) - 2 * S[i][j] + (S[j][j] ** 2)
//   getW2GroundCost fonksiyonu c değerlerini hesaplar ve döndürür
//   getW2GroundDistance fonksiyonu getW2GroundCost fonksiyonundan aldığı c değerlerini karekökünü kullaranak d değerlerini hesaplar ve döndürür
//   
//  blosum62 değerleri S[i][j] olarak gösterilir değer > 0 ise benzerlik < 0 ise tam tersi
//  c_ij = i den j ye cost d_ij i ve j arasındaki mesafe, c_ij = d_ij ** 2 
// 
// ===========================================================================
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <string>
#include "blosum62.h"

void logError(const std::string& message);   // projede tanımlı

// Hata durumunda döndürülen sentinel değer. Normal W2 sonuçları 0..~5 arasında
// olduğu için 1e6 ile karışmaz; çağıran taraf bunu kontrol etmelidir.
constexpr double EMD_ERROR = 1e6;

inline const std::vector<std::vector<double>>& getW2GroundCost() {
    static const std::vector<std::vector<double>> C = [] {
        const auto& S = getRealBlosumLogOddsMatrix();
        const int N = static_cast<int>(AA.size()); //21

        // Gap harfinin ('-') indeksini bul; sıra AA dizisine göre değişebilir.
        // gap harfinin indeksi önemli çünkü gap harfi için c değeri en kötü değere eşitlenecek (??? soru)
        int gap = -1;
        for (int i = 0; i < N; ++i) if (AA[i] == '-') gap = i;

        std::vector<std::vector<double>> c(N, std::vector<double>(N, 0.0));
        double maxc = 0.0;   // en büyük amino asit-amino asit maliyeti (gap için lazım)

        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                if (i == gap || j == gap) continue;
                c[i][j] = std::max(0.0, S[i][i] + S[j][j] - 2.0 * S[i][j]); // formüle göre cost hesaplama
                maxc = std::max(maxc, c[i][j]);
            }

        for (int i = 0; i < N; ++i) if (i != gap) c[i][gap] = c[gap][i] = maxc;
        return c;
    }();
    return C;
}

//c değerine göre d hesaplama karekök ile
inline const std::vector<std::vector<double>>& getW2GroundDistance() {
    static const std::vector<std::vector<double>> D = [] {
        auto d = getW2GroundCost();
        for (auto& r : d) for (auto& v : r) v = std::sqrt(v);
        return d;
    }();
    return D;
}

// ---------------------------------------------------------------------------
// // 2) Optimal taşıma problemi (solveTransport):
//   Bu fonksiyon, iki dağılımın (kaynak a ve hedef b) birbirine dönüştürülmesinin en ucuz yolunu bulur.
//   Kaynaktaki her aminoasit sahip olduğu kütlenin tamamını göndermek, hedefteki her aminoasit de
//   ihtiyacı olan kütlenin tamamını almak zorundadır. Kütlenin bir aminoasitten diğerine taşınması
//   c_ij kadar maliyetlidir ve amaç toplam maliyeti en aza indirmektir. Bunun için problem bir çizge
//   olarak kurulur: kütle S noktasından çıkar, kaynak harflerden hedef harflere geçer ve T noktasında biter.
//   Her turda S'den T'ye giden o anki en ucuz yol bulunur, bu yoldan gönderilebilecek kadar kütle
//   gönderilir ve tüm kütle taşınana kadar bu işlem tekrarlanır. Yalnızca kütlesi olan harfler
//   çizgeye alındığı için problem küçük kalır (bir sütunda genelde 2-4 harf).
//
//   Yöntemin sonucu gerçekten optimaldir, çünkü her harfin kütlesi tamamen taşınır ve verilen kararlar geri alınabilir.
//   Her kenarın bir de "ters kenarı" vardır; bu sayede önceden gönderilmiş bir kütle sonradan
//   daha ucuz bir yere yönlendirilebilir. Sadece en ucuz hücreyi doldurup ilerleyen (greedy) bir yöntem
//   erken verdiği kararı düzeltemediği için yanlış sonuç verebilir, bu yöntem ise vermez.
//   Ters kenarların maliyeti negatif olduğundan en ucuz yolu bulmak için Dijkstra yerine
//   negatif maliyetlerle de doğru çalışan Bellman-Ford algoritması kullanılır.
// ---------------------------------------------------------------------------
inline double solveTransport(const std::vector<double>& a, const std::vector<double>& b,
                             const std::vector<std::vector<double>>& cost) {
    const double EPS = 1e-13;   // bundan küçük kütle/kapasite "yok" sayılır

    // --- Destek kümeleri: sadece kütlesi > 0 olan harfler -------------------
    // I[x] = x. kaynak düğümünün gerçek harf indeksi, J[y] = y. hedef düğümü için aynısı.
    std::vector<int> I, J;
    for (int i = 0; i < (int)a.size(); ++i) if (a[i] > EPS) I.push_back(i);
    for (int j = 0; j < (int)b.size(); ++j) if (b[j] > EPS) J.push_back(j);
    const int n1 = (int)I.size(), n2 = (int)J.size();

    // Düğüm numaraları:  0 = S,  1..n1 = kaynak harfler,
    //                    n1+1..n1+n2 = hedef harfler,  V-1 = T
    const int V = n1 + n2 + 2, S = 0, T = V - 1;

    // cap: kenarın kalan kapasitesi,  cst: kenarın birim maliyeti.
    // V*V'lik matrisler 1 boyutlu vektörde tutulur; at(u,v) = (u,v) hücresinin indeksi.
    std::vector<double> cap((size_t)V * V, 0.0), cst((size_t)V * V, 0.0);
    auto at = [V](int u, int v) { return (size_t)u * V + v; };

    // S -> kaynak harfler, hedef harfler -> T kenarları
    for (int x = 0; x < n1; ++x) cap[at(S, 1 + x)] = a[I[x]];
    for (int y = 0; y < n2; ++y) cap[at(1 + n1 + y, T)] = b[J[y]];

    // kaynak -> hedef kenarları (+ ters kenarları)
    for (int x = 0; x < n1; ++x)
        for (int y = 0; y < n2; ++y) {
            const int u = 1 + x, v = 1 + n1 + y;
            cap[at(u, v)] = 2.0;                       // "sınırsız": toplam kütle 1 olduğu için 2 yeter
            cst[at(u, v)] = cost[I[x]][J[y]];          // ileri kenar maliyeti
            cst[at(v, u)] = -cost[I[x]][J[y]];         // ters kenar: gönderileni geri çekince maliyet düşer
            // (ters kenarın kapasitesi 0 başlar; ancak kütle gönderilince açılır)
        }

    const double INF = std::numeric_limits<double>::infinity();
    double total = 0.0;   // şu ana kadar biriken toplam taşıma maliyeti
    double sent = 0.0;    // şu ana kadar taşınan toplam kütle (hedef: 1.0)

    // Ana döngü: her turda 1 "en ucuz artırıcı yol" bul ve kütle gönder.
    // it < 10000: sayısal sorunlarda sonsuz döngüye girmemek için emniyet sınırı.
    for (int it = 0; it < 10000 && sent < 1.0 - 1e-12; ++it) {

        // --- En ucuz yolu bul: Bellman-Ford ---------------------------------
        // dist[v] = S'den v'ye bilinen en ucuz maliyet, prev[v] = o yoldaki bir önceki düğüm.
        // Ters kenarların maliyeti negatif olabildiği için Dijkstra yerine
        // Bellman-Ford kullanılır (negatif kenarlarla çalışır).
        std::vector<double> dist(V, INF);
        std::vector<int> prev(V, -1);
        dist[S] = 0.0;
        for (int r = 0; r < V; ++r) {                  // en fazla V-1 tur yeter
            bool changed = false;
            for (int u = 0; u < V; ++u) {
                if (dist[u] == INF) continue;          // u'ya henüz ulaşılamadı
                for (int v = 0; v < V; ++v)
                    // Kenar u->v'de kapasite kaldıysa ve u üzerinden v'ye
                    // daha ucuz gidiliyorsa güncelle. "+ 1e-12": float
                    // yuvarlama hatasıyla sonsuz iyileştirme döngüsünü engeller.
                    if (cap[at(u, v)] > EPS && dist[v] > dist[u] + cst[at(u, v)] + 1e-12) {
                        dist[v] = dist[u] + cst[at(u, v)];
                        prev[v] = u;
                        changed = true;
                    }
            }
            if (!changed) break;                       // iyileşme kalmadı, erken çık
        }
        if (dist[T] == INF) break;                     // T'ye yol yok: gönderilecek kütle kalmadı

        // --- Bu yoldan ne kadar kütle gönderilebilir? -------------------------
        // Yoldaki en dar kenar (darboğaz) belirler. Yol T'den S'ye prev[] ile geri izlenir.
        double f = INF;
        for (int v = T; v != S; v = prev[v]) f = std::min(f, cap[at(prev[v], v)]);

        // --- Kütleyi gönder: ileri kenarın kapasitesi azalır, ters kenarınki artar
        for (int v = T; v != S; v = prev[v]) {
            cap[at(prev[v], v)] -= f;
            cap[at(v, prev[v])] += f;                  // ters kenar açılır: ileride geri alınabilir
        }

        // Yolun birim maliyeti dist[T]; f kadar kütle taşıdık.
        total += f * dist[T];
        sent += f;
    }
    return total;   // = min Σ f_ij * cost_ij
}

inline double calculateW2(const std::vector<double>& dist1, const std::vector<double>& dist2) {
    const size_t N = AA.size();

    // --- Boyut kontrolü ---
    if (dist1.size() != N || dist2.size() != N) {
        logError("calculateW2: gecersiz boyut");
        return EMD_ERROR;
    }

    // --- Girdi doğrulama + toplamları hesapla ---
    // Kopya alınır, çünkü aşağıda yerinde normalize edeceğiz.
    std::vector<double> f1 = dist1, f2 = dist2;
    double s1 = 0.0, s2 = 0.0;
    for (size_t i = 0; i < N; ++i) {
        // !(x >= 0) hem negatifi hem NaN'ı yakalar (NaN ile her karşılaştırma false verir).
        if (!(f1[i] >= 0.0) || !(f2[i] >= 0.0) || !std::isfinite(f1[i]) || !std::isfinite(f2[i])) {
            logError("calculateW2: negatif/NaN/Inf girdi");
            return EMD_ERROR;
        }
        s1 += f1[i]; s2 += f2[i];
    }
    if (s1 <= 0.0 || s2 <= 0.0) {                      // boş dağılım normalize edilemez
        logError("calculateW2: sifir toplam");
        return EMD_ERROR;
    }

    // --- Normalizasyon: toplamları 1 yap (iki dağılımın toplam kütlesi eşit olmalı) ---
    // değerleri toplamları 1 olan frekanslar haline getir
    for (auto& v : f1) v /= s1;
    for (auto& v : f2) v /= s2;

    // --- Optimal taşıma maliyeti (c = d^2 ile) ve karekök ---
    const double w2sq = solveTransport(f1, f2, getW2GroundCost());
    return std::sqrt(std::max(0.0, w2sq));             // max(0, ...): sayısal gürültüye karşı koruma
}