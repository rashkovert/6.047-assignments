---
output:
  pdf_document: default
  html_document: default
---

## Summary of A1: Genomic alignment & dynamic programming

### Overview   
This assignment focuses on implementing key algorithms for genomic sequence alignment using dynamic programming techniques. The main tasks include:

1: Implementing the Needleman-Wunsch algorithm for global alignment.
* Example: Estimating time of divergence between HoxA13 and HoxD13 genes.
  
2: Linear-time (1e6-bp) alignment via the Karp-Rabin algorithm
* Exercise: Optimizing under varied hashing lengths, techniques


## 1: Needleman-Wunsch Algorithm for Global Alignment

![Needleman-Wunsch Results](1_1/NW_default.png) 

The Needleman-Wunsch algorithm was implemented to perform global alignment of two sequences. The algorithm constructs a scoring matrix based on match, mismatch, and gap penalties, and then traces back to find the optimal alignment.

Match score: +3
Gap penalty: -4
Transition penalty: -1
Transversion penalty: -2

To estimate genetic divergence of HoxA13 and HoxD13 genes (knowing mouse HoxA13 and human HoxA13 diverged ~70 million years ago), we aligned genetic sequences, modifying scoring to minimize a distance metric:
Match score: 0
Gap penalty: -7
Transition penalty: -4
Transversion penalty: -5

Estimated Divergence Time (MYA) = (Alignment Score / 530) * 70 is linearly extrapolated, given Mouse HoxA13 vs Human HoxA13 divergence time of 70 MYA with an alignment score of 530.

### Results:
| Species Pair             | Score | Estimated Divergence Time (MYA) |
|--------------------------|-------|----------------------------------|
| Mouse HoxA13 vs Human HoxA13 |  530 | 70|
| Mouse HoxD13 vs Human HoxD13  |  786 |
| Mouse HoxD13 vs Human HoxA13 |  3080 | 407|
| Mouse HoxD13 vs Mouse HoxA13  |  3051 | 403|
| Human HoxD13 vs Human HoxA13  |  3080 | 407|

So, my estimate would be 406MYA between HoxA13 and HoxD13 genes.


**Assumptions:** To linearly extrapolate divergence times, I assumed that mutation rate holds as a linear function of time, which is a simplification that neglects variation evolutionary pressure and associated mutation rates between different genes and species.

## 2: Alignment by Sequence Hashing
To map much longer sequences (in less than quadratic time), Karp-Rabin was applied on varied hash lengths. 

Below demonstrates the sensitivity-specificity trade-off with hashed length: 

![Exact 30mers](1_2/exact30mers.jpg)
![Exact 100mers](1_2/exact100mers.jpg)

Heuristics based upon neglecting x adjacent characters (bases) can beat the above sensativity-specificity trade-off:

![2x 60mers](1_2/2nd_60.jpg)
![3x 90mers](1_2/3rd_90.jpg)
![4x 120mers](1_2/4th_120.jpg)

