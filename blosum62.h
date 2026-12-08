#pragma once
#include <vector>
#include <string>
#include <unordered_map>
#include <cmath>

/**
 * Amino-acid alphabet used throughout (20 residues + gap '-')
 */
extern const std::vector<char> AA;
extern const int AA_SIZE;

constexpr double EPSILON = 1e-4;

/**
 * Construct a BLOSUM-inspired log-odds cost matrix over the AA alphabet.
 * The matrix is derived from background frequencies and simple pair modeling,
 * including a gap symbol '-'. Values approximate dissimilarity (higher = less similar).
 * @return AA_SIZE x AA_SIZE matrix of log-odds costs
 */
std::vector<std::vector<double>> getRealBlosumLogOddsMatrix();

/**
 * The standard BLOSUM62 substitution scores (Henikoff & Henikoff 1992, as
 * distributed by NCBI) for the 20 residues, indexed in AA order.
 * @return 20 x 20 symmetric score matrix (higher = more similar)
 */
const std::vector<std::vector<double>>& getBlosum62Scores();

/**
 * Ground distance between the 21 symbols of AA, used by the Wasserstein solver.
 * For residues a, b: d(a,b) = sqrt(s(a,a) + s(b,b) - 2 s(a,b)) with s = BLOSUM62,
 * divided by the largest such value so residue distances lie in [0, 1].
 * The gap symbol is at distance 1 from every residue and 0 from itself.
 * Properties: d(x,x) = 0, d(x,y) = d(y,x) > 0 for x != y, all values in [0, 1].
 * @return AA_SIZE x AA_SIZE distance matrix
 */
const std::vector<std::vector<double>>& getAminoAcidDistanceMatrix();
