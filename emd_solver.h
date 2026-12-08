#pragma once
#include <vector>
#include <cmath>
#include <numeric>
#include <limits>
#include <stdexcept>
#include <iostream>
#include "blosum62.h"

// Forward declarations for logging functions
void logDebug(const std::string& message);
void logError(const std::string& message);
void logInfo(const std::string& message);

// Sentinel value used to indicate an error/invalid distance
constexpr double EMD_ERROR = 1e6;

/**
 * Order p of the Wasserstein distance used everywhere: 1 (W1, Earth Mover's
 * Distance) or 2 (W2). Set once at startup from the --wasserstein option.
 */
inline int WASSERSTEIN_ORDER = 1;

/**
 * Exact optimal transport cost between two histograms with equal total mass:
 *     min  sum_ij flow[i][j] * cost[i][j]
 *     s.t. sum_j flow[i][j] = a[i],  sum_i flow[i][j] = b[j],  flow >= 0.
 * Solved with successive shortest paths (Bellman-Ford on the residual graph),
 * restricted to the bins where a or b is non-zero. Any real costs are allowed.
 */
inline double optimalTransportCost(const std::vector<double>& a,
                                   const std::vector<double>& b,
                                   const std::vector<std::vector<double>>& cost) {
    const double EPS = 1e-12;
    const double INF = std::numeric_limits<double>::infinity();

    std::vector<int> src, dst;  // support bins
    for (size_t i = 0; i < a.size(); ++i) if (a[i] > EPS) src.push_back(static_cast<int>(i));
    for (size_t j = 0; j < b.size(); ++j) if (b[j] > EPS) dst.push_back(static_cast<int>(j));
    const int k = static_cast<int>(src.size());
    const int m = static_cast<int>(dst.size());
    if (k == 0 || m == 0) return 0.0;

    std::vector<double> supply(k), demand(m);
    for (int i = 0; i < k; ++i) supply[i] = a[src[i]];
    for (int j = 0; j < m; ++j) demand[j] = b[dst[j]];
    std::vector<std::vector<double>> c(k, std::vector<double>(m));
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < m; ++j)
            c[i][j] = cost[src[i]][dst[j]];
    std::vector<std::vector<double>> flow(k, std::vector<double>(m, 0.0));

    // Residual graph nodes: supply nodes 0..k-1, demand nodes k..k+m-1.
    // Edge supply i -> demand j: cost c[i][j], unlimited capacity.
    // Edge demand j -> supply i: cost -c[i][j], capacity flow[i][j].
    double total = 0.0;
    std::vector<double> dist(k + m);
    std::vector<int> parent(k + m);
    const int maxAugment = 4 * (k + m) * (k + m) + 16;
    for (int iter = 0; iter < maxAugment; ++iter) {
        bool anySupply = false;
        for (int i = 0; i < k; ++i) {
            dist[i] = (supply[i] > EPS) ? 0.0 : INF;
            parent[i] = -1;
            anySupply |= supply[i] > EPS;
        }
        if (!anySupply) break;
        for (int j = 0; j < m; ++j) { dist[k + j] = INF; parent[k + j] = -1; }

        for (int round = 0; round < k + m; ++round) {
            bool changed = false;
            for (int i = 0; i < k; ++i) {
                if (dist[i] == INF) continue;
                for (int j = 0; j < m; ++j) {
                    double nd = dist[i] + c[i][j];
                    if (nd < dist[k + j] - 1e-15) { dist[k + j] = nd; parent[k + j] = i; changed = true; }
                }
            }
            for (int j = 0; j < m; ++j) {
                if (dist[k + j] == INF) continue;
                for (int i = 0; i < k; ++i) {
                    if (flow[i][j] <= EPS) continue;
                    double nd = dist[k + j] - c[i][j];
                    if (nd < dist[i] - 1e-15) { dist[i] = nd; parent[i] = k + j; changed = true; }
                }
            }
            if (!changed) break;
        }

        int target = -1;
        for (int j = 0; j < m; ++j)
            if (demand[j] > EPS && dist[k + j] < INF && (target < 0 || dist[k + j] < dist[k + target]))
                target = j;
        if (target < 0) break;

        // Walk back from the demand node to the supply node that starts the path.
        double amount = demand[target];
        int node = k + target;
        int steps = 0;
        while (parent[node] != -1) {
            if (++steps > k + m) {  // only possible with a numerical cycle; never expected
                logError("Optimal transport: invalid augmenting path");
                return total;
            }
            int prev = parent[node];
            if (node < k) amount = std::min(amount, flow[node][prev - k]);  // backward edge
            node = prev;
        }
        amount = std::min(amount, supply[node]);
        if (amount <= EPS) break;

        supply[node] -= amount;
        demand[target] -= amount;
        node = k + target;
        while (parent[node] != -1) {
            int prev = parent[node];
            if (node >= k) flow[prev][node - k] += amount;  // forward edge prev -> node
            else           flow[node][prev - k] -= amount;  // backward edge cancels flow
            node = prev;
        }
        total += amount * dist[k + target];
    }
    return total;
}

/**
 * Wasserstein-p distance between two distributions over the 21-symbol alphabet,
 * using the BLOSUM62-derived ground distance d of getAminoAcidDistanceMatrix():
 *     W_p = ( min over transport plans of sum flow[i][j] * d(i,j)^p )^(1/p).
 * Inputs are normalized internally. Result lies in [0, 1].
 * Returns EMD_ERROR for invalid input (wrong size, zero or non-finite mass).
 */
inline double wassersteinDistance(const std::vector<double>& dist1,
                                  const std::vector<double>& dist2, int p) {
    const int N = AA_SIZE;
    if (static_cast<int>(dist1.size()) != N || static_cast<int>(dist2.size()) != N) {
        logError("Invalid distribution sizes: dist1=" + std::to_string(dist1.size()) + ", dist2=" + std::to_string(dist2.size()) + ", expected=" + std::to_string(N));
        return EMD_ERROR;
    }
    double sum1 = std::accumulate(dist1.begin(), dist1.end(), 0.0);
    double sum2 = std::accumulate(dist2.begin(), dist2.end(), 0.0);
    if (!(sum1 > 0) || !(sum2 > 0) || !std::isfinite(sum1) || !std::isfinite(sum2)) {
        logError("Distribution with zero or invalid total mass in Wasserstein distance");
        return EMD_ERROR;
    }
    std::vector<double> a(N), b(N);
    for (int i = 0; i < N; ++i) { a[i] = dist1[i] / sum1; b[i] = dist2[i] / sum2; }

    // d^1 and d^2, built once
    static const std::vector<std::vector<double>> cost1 = getAminoAcidDistanceMatrix();
    static const std::vector<std::vector<double>> cost2 = [] {
        auto c = getAminoAcidDistanceMatrix();
        for (auto& row : c) for (auto& v : row) v *= v;
        return c;
    }();

    double transport = optimalTransportCost(a, b, p == 2 ? cost2 : cost1);
    if (transport < 0) transport = 0;  // rounding
    double w = (p == 2) ? std::sqrt(transport) : transport;
    if (!std::isfinite(w)) {
        logError("Invalid Wasserstein result: " + std::to_string(w));
        return EMD_ERROR;
    }
    return w;
}

/**
 * Column dissimilarity used by the alignment: 2 * W_p - 1, with p = WASSERSTEIN_ORDER.
 * Range [-1, 1]: -1 for identical columns, +1 for columns as far apart as possible
 * (the same range and sign convention the 1.0 version used, so the gap penalties
 * keep their scale). Returns EMD_ERROR on invalid input.
 *
 * @param dist1 First distribution (size 21; non-negative; can be unnormalized)
 * @param dist2 Second distribution (size 21; non-negative; can be unnormalized)
 */
inline double calculateEMD(const std::vector<double>& dist1, const std::vector<double>& dist2) {
    double w = wassersteinDistance(dist1, dist2, WASSERSTEIN_ORDER);
    if (w == EMD_ERROR) return EMD_ERROR;
    return 2.0 * w - 1.0;
}
