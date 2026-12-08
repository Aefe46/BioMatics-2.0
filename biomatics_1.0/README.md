# BioMatics 1.0

The original BioMatics source, unchanged, as it was before the 2.0 work
(Wasserstein-2, real BLOSUM62, exact optimal transport). It is kept here so
both versions can be run side by side; `otomasyon/kurulum.sh` builds it as
`otomasyon/bin/biomatics-1.0` and the web interface lets you pick 1.0 or 2.0.

Build by hand:

```bash
g++ -O3 -std=c++17 -fopenmp main_final_syntax_ok.cpp blosum62.cpp -o biomatics-1.0
```
