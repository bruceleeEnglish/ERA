| method | dataset | cells | a narrower configuration is faster in | largest gain |
|---|---|---|---|---|
| caq | DEEP-256 | 16 | 1 | 1.01 (k = 100, B4, recall 0.8: 3 against 4 bits) |
| caq | DEEP-96 (10M) | 16 | 0 | 1.00 (k = 100, B5, recall 0.95: 5 against 5 bits) |
| caq | GIST | 19 | 3 | 1.05 (k = 100, B4, recall 0.8: 3 against 4 bits) |
| caq | MSMARCO-1M | 36 | 14 | 1.14 (k = 10, B5, recall 0.8: 3 against 5 bits) |
| caq | OpenAI-1536 | 29 | 9 | 1.05 (k = 10, B5, recall 0.8: 3 against 5 bits) |
| lib | DEEP-256 | 16 | 4 | 1.05 (k = 100, B5, recall 0.8: 3 against 5 bits) |
| lib | DEEP-96 (10M) | 19 | 1 | 1.01 (k = 100, B5, recall 0.8: 5 against 6 bits) |
| lib | GIST | 19 | 6 | 1.08 (k = 100, B5, recall 0.8: 3 against 5 bits) |
| lib | MSMARCO-1M | 36 | 12 | 1.06 (k = 100, B4, recall 0.8: 2 against 4 bits) |
| lib | OpenAI-1536 | 31 | 9 | 1.08 (k = 100, B5, recall 0.8: 2 against 5 bits) |
| ours | DEEP-256 | 19 | 3 | 1.03 (k = 100, B5, recall 0.8: 4 against 5 bits) |
| ours | DEEP-96 (10M) | 21 | 0 | 1.00 (k = 100, B5, recall 0.97: 5 against 5 bits) |
| ours | GIST | 27 | 16 | 1.17 (k = 100, B5, recall 0.9: 2 against 5 bits) |
| ours | MSMARCO-1M | 39 | 23 | 1.12 (k = 100, B5, recall 0.9: 2 against 5 bits) |
| ours | OpenAI-1536 | 34 | 22 | 1.14 (k = 100, B5, recall 0.85: 2 against 5 bits) |
| saq | DEEP-256 | 19 | 1 | 1.01 (k = 100, B5, recall 0.8: 4 against 5 bits) |
| saq | DEEP-96 (10M) | 16 | 0 | 1.00 (k = 100, B5, recall 0.95: 5 against 5 bits) |
| saq | GIST | 27 | 10 | 1.10 (k = 100, B5, recall 0.8: 2 against 5 bits) |
| saq | MSMARCO-1M | 39 | 11 | 1.02 (k = 100, B5, recall 0.95: 4 against 5 bits) |
| saq | OpenAI-1536 | 35 | 4 | 1.01 (k = 10, B4, recall 0.8: 3 against 4 bits) |

- ours, the four multi-segment datasets: faster in 64 of 119 cells (51 of 78 at recall <= 0.9), up to 1.17x
- saq, the four multi-segment datasets: faster in 26 of 120 cells (23 of 78 at recall <= 0.9), up to 1.10x
- lib, the four multi-segment datasets: faster in 31 of 102 cells (31 of 75 at recall <= 0.9), up to 1.08x
- caq, the four multi-segment datasets: faster in 27 of 100 cells (25 of 75 at recall <= 0.9), up to 1.14x
