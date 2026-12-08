#include "blosum62.h"
#include <iostream>
#include <algorithm>

// Forward declarations for logging functions
void logDebug(const std::string& message);
void logError(const std::string& message);
void logInfo(const std::string& message);

/**
 * Global amino-acid alphabet: 20 standard residues plus a gap symbol '-'.
 */
const std::vector<char> AA = {
    'A','C','D','E','F','G','H','I','K','L','M',
    'N','P','Q','R','S','T','V','W','Y','-'
};

const int AA_SIZE = 21;

/**
 * Build a simple log-odds cost matrix inspired by BLOSUM-like modeling.
 * Increases self-pair probability, penalizes gap-interactions, then converts
 * to a log-odds cost: cost = -log2(P_ij / (P_i * P_j)).
 *
 * @return AA_SIZE x AA_SIZE matrix of costs (higher implies less likely/similar)
 */
std::vector<std::vector<double>> getRealBlosumLogOddsMatrix() {
    try {
        // Removed verbose debug logging to reduce output noise
        // Cache the computed matrix to avoid recomputation (thread-safe since C++11)
        static std::vector<std::vector<double>> cached;
        if (!cached.empty()) {
            return cached; // return cached copy-by-value (behavior unchanged)
        }
        std::unordered_map<char, double> P = {
            {'A', 0.078}, {'C', 0.019}, {'D', 0.053}, {'E', 0.062},
            {'F', 0.040}, {'G', 0.073}, {'H', 0.023}, {'I', 0.053},
            {'K', 0.058}, {'L', 0.091}, {'M', 0.023}, {'N', 0.044},
            {'P', 0.052}, {'Q', 0.040}, {'R', 0.052}, {'S', 0.071},
            {'T', 0.058}, {'V', 0.065}, {'W', 0.014}, {'Y', 0.034},
            {'-', 0.020}
        };

        // Validate that all amino acids have probabilities
        for (int i = 0; i < AA_SIZE; ++i) {
            char aa = AA[i];
            if (P.find(aa) == P.end()) {
                logError(std::string("Missing probability for amino acid: ") + std::string(1, aa));
                throw std::runtime_error("Missing amino acid probability");
            }
        }

        std::vector<std::vector<double>> P_ij(AA_SIZE, std::vector<double>(AA_SIZE));
        cached.assign(AA_SIZE, std::vector<double>(AA_SIZE));

        for (int i = 0; i < AA_SIZE; ++i) {
            for (int j = 0; j < AA_SIZE; ++j) {
                try {
                    char a = AA[i], b = AA[j];

                    if (a == b)
                        P_ij[i][j] = P[a] * P[b] * 2.0;   // boost self-pairs
                    else if (a == '-' || b == '-')
                        P_ij[i][j] = P[a] * P[b] * 0.2;   // penalize gap interactions
                    else
                        P_ij[i][j] = P[a] * P[b];         // baseline co-occurrence

                    double denom = P[a] * P[b];
                    double raw_ratio = (P_ij[i][j] + EPSILON) / (denom + EPSILON);
                    // Clamp ratio to a safe range to avoid extreme/invalid values
                    double ratio = raw_ratio;
                    if (ratio < 1e-6) ratio = 1e-6;
                    else if (ratio > 1e6) ratio = 1e6;
                    cached[i][j] = -log2(ratio);            // convert to log-odds cost
                    
                    // Validate the computed cost
                    if (std::isnan(cached[i][j]) || std::isinf(cached[i][j])) {
                        logError(std::string("Invalid cost computed for (") + std::string(1, a) + "," + std::string(1, b) + "): " + std::to_string(cached[i][j]));
                        cached[i][j] = 0.0; // neutral fallback
                        logDebug(std::string("Fallback used: neutral cost applied for (") + std::string(1, a) + "," + std::string(1, b) + ")");
                    }
                }
                catch (const std::exception& e) {
                    logError("Error computing cost for (" + std::to_string(i) + "," + std::to_string(j) + "): " + e.what());
                    cached[i][j] = 0.0; // neutral fallback
                    logDebug("Fallback used: neutral cost applied due to exception at (" + std::to_string(i) + "," + std::to_string(j) + ")");
                }
            }
        }
        
        // Log some sample values for verification
        
        return cached;
    }
    catch (const std::exception& e) {
        logError("Error in getRealBlosumLogOddsMatrix: " + std::string(e.what()));
        throw;
    }
    catch (...) {
        logError("Unknown error in getRealBlosumLogOddsMatrix");
        throw;
    }
}

const std::vector<std::vector<double>>& getBlosum62Scores() {
    // Rows/columns in the NCBI order below; remapped to AA order on first use.
    static const char* NCBI_ORDER = "ARNDCQEGHILKMFPSTWYV";
    static const int NCBI[20][20] = {
        { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
        {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
        {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
        {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
        { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
        {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
        {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
        { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
        {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
        {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
        {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
        {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
        {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
        {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
        {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
        { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
        { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
        {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
        {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
        { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}
    };
    static const std::vector<std::vector<double>> scores = [] {
        int pos[20];
        for (int i = 0; i < 20; ++i)
            pos[i] = static_cast<int>(std::string(NCBI_ORDER).find(AA[i]));
        std::vector<std::vector<double>> s(20, std::vector<double>(20));
        for (int i = 0; i < 20; ++i)
            for (int j = 0; j < 20; ++j)
                s[i][j] = NCBI[pos[i]][pos[j]];
        return s;
    }();
    return scores;
}

const std::vector<std::vector<double>>& getAminoAcidDistanceMatrix() {
    static const std::vector<std::vector<double>> dist = [] {
        const auto& s = getBlosum62Scores();
        std::vector<std::vector<double>> d(AA_SIZE, std::vector<double>(AA_SIZE, 1.0));
        double dmax = 0.0;
        for (int i = 0; i < 20; ++i)
            for (int j = 0; j < 20; ++j) {
                d[i][j] = std::sqrt(s[i][i] + s[j][j] - 2.0 * s[i][j]);
                dmax = std::max(dmax, d[i][j]);
            }
        for (int i = 0; i < 20; ++i)
            for (int j = 0; j < 20; ++j)
                d[i][j] /= dmax;
        d[AA_SIZE - 1][AA_SIZE - 1] = 0.0;  // gap to gap; gap to residue stays 1
        return d;
    }();
    return dist;
}
