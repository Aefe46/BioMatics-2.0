#include "blosum62.h"

/*
blosum62.h içerisinde bulunan aminoasitlerin birbirine evrimsel olarak yakınlıklarını ölçen 
raw datayı 21x21 boyutunda bir matrise koyar. 
*/

// Tüm işleyişte kullanılan aminoasit listesi ve uzunluğu

const int AA_SIZE = 21;

const std::vector<char> AA = {
    'A','C','D','E','F','G','H','I','K','L','M',
    'N','P','Q','R','S','T','V','W','Y','-'
};

const std::vector<std::vector<double>>& getRealBlosumLogOddsMatrix() {
    static std::vector<std::vector<double>> S;
    if (S.empty()) {
        S.resize(21, std::vector<double>(21));
        for (int i = 0; i < 21; i++) {
            for (int j = 0; j < 21; j++) S[i][j] = BLOSUM62_TABLE[i][j];
        }
    }
    return S;
}