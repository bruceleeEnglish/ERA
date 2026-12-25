## 1. Bytes per vector and highest recall over the nprobe sweep (at nprobe)

| dataset | k | E8Q | RaBitQ-Library, 1 bit | ERA B2 | ERA B3 | ERA B4 | ERA B5 |
|---|---|---|---|---|---|---|---|
| MSMARCO-10M, TREC queries | 10 | 144 B: 0.7806 (1024) |  | 298 B: 0.9223 (1024) |  |  |  |
| MSMARCO-10M, TREC queries | 100 | 144 B: 0.8194 (1024) |  | 298 B: 0.9388 (1024) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 10 | 144 B: 0.7806 (1024) |  | 298 B: 0.9223 (1024) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 144 B: 0.8194 (1024) |  | 298 B: 0.9388 (1024) |  |  |  |
| MSMARCO-10M, held-out passages | 10 | 144 B: 0.8900 (512) |  | 298 B: 0.9582 (512) |  |  |  |
| MSMARCO-10M, held-out passages | 100 | 144 B: 0.8712 (512) |  | 298 B: 0.9592 (512) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 144 B: 0.8900 (512) |  | 298 B: 0.9582 (512) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 144 B: 0.8712 (512) |  | 298 B: 0.9592 (512) |  |  |  |
| MSMARCO-1.25M | 10 | 144 B: 0.7695 (1024) |  | 298 B: 0.9229 (1024) |  |  |  |
| MSMARCO-1.25M | 100 | 144 B: 0.8110 (1024) |  | 298 B: 0.9374 (1024) |  |  |  |
| MSMARCO-2.5M | 10 | 144 B: 0.7873 (1024) |  | 298 B: 0.9234 (1024) |  |  |  |
| MSMARCO-2.5M | 100 | 144 B: 0.8157 (1024) |  | 298 B: 0.9386 (1024) |  |  |  |
| MSMARCO-5M | 10 | 144 B: 0.7784 (1024) |  | 298 B: 0.9215 (1024) |  |  |  |
| MSMARCO-5M | 100 | 144 B: 0.8153 (1024) |  | 298 B: 0.9376 (1024) |  |  |  |
| GIST | 10 | 136 B: 0.6978 (512) | 136 B: 0.6906 (512) | 308 B: 0.9444 (512) |  | 554 B: 0.9812 (512) | 660 B: 0.9880 (512) |
| GIST | 100 | 136 B: 0.7703 (512) | 136 B: 0.7513 (512) | 308 B: 0.9607 (512) |  | 554 B: 0.9862 (512) | 660 B: 0.9901 (512) |
| OpenAI-1536 | 10 | 208 B: 0.8628 (512) | 208 B: 0.8518 (512) | 444 B: 0.9424 (512) | 642 B: 0.9660 (512) | 816 B: 0.9802 (512) | 1008 B: 0.9860 (512) |
| OpenAI-1536 | 100 | 208 B: 0.8620 (512) | 208 B: 0.8510 (512) | 444 B: 0.9475 (512) | 642 B: 0.9645 (512) | 816 B: 0.9712 (512) | 1008 B: 0.9742 (512) |
| DEEP-256 | 10 | 48 B: 0.6342 (64) | 48 B: 0.6066 (64) |  |  | 156 B: 0.9552 (384) | 188 B: 0.9758 (384) |
| DEEP-256 | 100 | 48 B: 0.7152 (256) | 48 B: 0.6904 (256) |  |  | 156 B: 0.9715 (512) | 188 B: 0.9829 (512) |
| DEEP-96 | 10 | 32 B: 0.4924 (24) | 28 B: 0.4064 (16) | 50 B: 0.6994 (256) | 66 B: 0.8938 (256) | 78 B: 0.9452 (256) | 90 B: 0.9688 (256) |
| DEEP-96 | 100 | 32 B: 0.5859 (96) | 28 B: 0.4995 (32) | 50 B: 0.7725 (256) | 66 B: 0.9215 (256) | 78 B: 0.9607 (256) | 90 B: 0.9786 (256) |
| MSMARCO-1M | 10 | 144 B: 0.9182 (512) | 144 B: 0.9114 (512) | 288 B: 0.9710 (512) | 426 B: 0.9872 (512) | 572 B: 0.9936 (512) | 692 B: 0.9948 (512) |
| MSMARCO-1M | 100 | 144 B: 0.8734 (512) | 144 B: 0.8610 (512) | 288 B: 0.9600 (512) | 426 B: 0.9793 (512) | 572 B: 0.9869 (512) | 692 B: 0.9913 (512) |

## 2. QPS at equal recall, and ERA / E8Q

| dataset | k | recall | E8Q | ERA B2 | ERA B3 | ERA B4 | ERA B5 |
|---|---|---|---|---|---|---|---|
| MSMARCO-10M, TREC queries | 10 | 0.4 | 1411 | 1355 (0.96x) |  |  |  |
| MSMARCO-10M, TREC queries | 10 | 0.5 | 1333 | 1330 (1.00x) |  |  |  |
| MSMARCO-10M, TREC queries | 10 | 0.6 | 1113 | 1266 (1.14x) |  |  |  |
| MSMARCO-10M, TREC queries | 10 | 0.7 | 575 | 1137 (1.98x) |  |  |  |
| MSMARCO-10M, TREC queries | 10 | 0.8 | - | 819 |  |  |  |
| MSMARCO-10M, TREC queries | 100 | 0.4 | 1371 | 1232 (0.90x) |  |  |  |
| MSMARCO-10M, TREC queries | 100 | 0.5 | 1292 | 1172 (0.91x) |  |  |  |
| MSMARCO-10M, TREC queries | 100 | 0.6 | 1109 | 1080 (0.97x) |  |  |  |
| MSMARCO-10M, TREC queries | 100 | 0.7 | 711 | 932 (1.31x) |  |  |  |
| MSMARCO-10M, TREC queries | 100 | 0.8 | 97 | 651 (6.72x) |  |  |  |
| MSMARCO-10M, TREC queries | 100 | 0.85 | - | 452 |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 10 | 0.4 | 17955 | 20327 (1.13x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 10 | 0.5 | 17113 | 19817 (1.16x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 10 | 0.6 | 13116 | 18474 (1.41x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 10 | 0.7 | 3644 | 15507 (4.26x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 10 | 0.8 | - | 8973 |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.4 | 17502 | 17922 (1.02x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.5 | 16533 | 16659 (1.01x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.6 | 13511 | 14802 (1.10x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.7 | 5184 | 11609 (2.24x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.8 | 489 | 6089 (12.46x) |  |  |  |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.85 | - | 3509 |  |  |  |
| MSMARCO-10M, held-out passages | 10 | 0.4 | 1421 | 1381 (0.97x) |  |  |  |
| MSMARCO-10M, held-out passages | 10 | 0.5 | 1421 | 1381 (0.97x) |  |  |  |
| MSMARCO-10M, held-out passages | 10 | 0.6 | 1421 | 1381 (0.97x) |  |  |  |
| MSMARCO-10M, held-out passages | 10 | 0.7 | 1366 | 1364 (1.00x) |  |  |  |
| MSMARCO-10M, held-out passages | 10 | 0.8 | 1223 | 1321 (1.08x) |  |  |  |
| MSMARCO-10M, held-out passages | 10 | 0.85 | 1036 | 1278 (1.23x) |  |  |  |
| MSMARCO-10M, held-out passages | 10 | 0.9 | - | 1191 |  |  |  |
| MSMARCO-10M, held-out passages | 100 | 0.4 | 1392 | 1252 (0.90x) |  |  |  |
| MSMARCO-10M, held-out passages | 100 | 0.5 | 1392 | 1252 (0.90x) |  |  |  |
| MSMARCO-10M, held-out passages | 100 | 0.6 | 1364 | 1244 (0.91x) |  |  |  |
| MSMARCO-10M, held-out passages | 100 | 0.7 | 1265 | 1192 (0.94x) |  |  |  |
| MSMARCO-10M, held-out passages | 100 | 0.8 | 996 | 1096 (1.10x) |  |  |  |
| MSMARCO-10M, held-out passages | 100 | 0.85 | 520 | 1006 (1.93x) |  |  |  |
| MSMARCO-10M, held-out passages | 100 | 0.9 | - | 854 |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.4 | 18423 | 19145 (1.04x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.5 | 18423 | 19145 (1.04x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.6 | 18423 | 19145 (1.04x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.7 | 17640 | 18871 (1.07x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.8 | 15440 | 18124 (1.17x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.85 | 11300 | 17335 (1.53x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.9 | - | 15743 |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.4 | 17988 | 16925 (0.94x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.5 | 17988 | 16925 (0.94x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.6 | 17630 | 16785 (0.95x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.7 | 15956 | 15931 (1.00x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.8 | 10618 | 14249 (1.34x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.85 | 3076 | 12270 (3.99x) |  |  |  |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.9 | - | 9121 |  |  |  |
| MSMARCO-1.25M | 10 | 0.4 | 1500 | 1448 (0.96x) |  |  |  |
| MSMARCO-1.25M | 10 | 0.5 | 1470 | 1439 (0.98x) |  |  |  |
| MSMARCO-1.25M | 10 | 0.6 | 1409 | 1420 (1.01x) |  |  |  |
| MSMARCO-1.25M | 10 | 0.7 | 1116 | 1377 (1.23x) |  |  |  |
| MSMARCO-1.25M | 10 | 0.8 | - | 1248 |  |  |  |
| MSMARCO-1.25M | 100 | 0.4 | 1478 | 1389 (0.94x) |  |  |  |
| MSMARCO-1.25M | 100 | 0.5 | 1445 | 1355 (0.94x) |  |  |  |
| MSMARCO-1.25M | 100 | 0.6 | 1386 | 1308 (0.94x) |  |  |  |
| MSMARCO-1.25M | 100 | 0.7 | 1197 | 1234 (1.03x) |  |  |  |
| MSMARCO-1.25M | 100 | 0.8 | 331 | 1067 (3.22x) |  |  |  |
| MSMARCO-1.25M | 100 | 0.85 | - | 910 |  |  |  |
| MSMARCO-2.5M | 10 | 0.4 | 1502 | 1434 (0.95x) |  |  |  |
| MSMARCO-2.5M | 10 | 0.5 | 1466 | 1418 (0.97x) |  |  |  |
| MSMARCO-2.5M | 10 | 0.6 | 1381 | 1389 (1.01x) |  |  |  |
| MSMARCO-2.5M | 10 | 0.7 | 1045 | 1333 (1.28x) |  |  |  |
| MSMARCO-2.5M | 10 | 0.8 | - | 1142 |  |  |  |
| MSMARCO-2.5M | 100 | 0.4 | 1469 | 1346 (0.92x) |  |  |  |
| MSMARCO-2.5M | 100 | 0.5 | 1430 | 1308 (0.91x) |  |  |  |
| MSMARCO-2.5M | 100 | 0.6 | 1346 | 1249 (0.93x) |  |  |  |
| MSMARCO-2.5M | 100 | 0.7 | 1089 | 1151 (1.06x) |  |  |  |
| MSMARCO-2.5M | 100 | 0.8 | 239 | 943 (3.94x) |  |  |  |
| MSMARCO-2.5M | 100 | 0.85 | - | 754 |  |  |  |
| MSMARCO-5M | 10 | 0.4 | 1477 | 1414 (0.96x) |  |  |  |
| MSMARCO-5M | 10 | 0.5 | 1432 | 1395 (0.97x) |  |  |  |
| MSMARCO-5M | 10 | 0.6 | 1279 | 1353 (1.06x) |  |  |  |
| MSMARCO-5M | 10 | 0.7 | 818 | 1253 (1.53x) |  |  |  |
| MSMARCO-5M | 10 | 0.8 | - | 1009 |  |  |  |
| MSMARCO-5M | 100 | 0.4 | 1441 | 1307 (0.91x) |  |  |  |
| MSMARCO-5M | 100 | 0.5 | 1383 | 1259 (0.91x) |  |  |  |
| MSMARCO-5M | 100 | 0.6 | 1244 | 1184 (0.95x) |  |  |  |
| MSMARCO-5M | 100 | 0.7 | 897 | 1042 (1.16x) |  |  |  |
| MSMARCO-5M | 100 | 0.8 | 139 | 798 (5.73x) |  |  |  |
| MSMARCO-5M | 100 | 0.85 | - | 597 |  |  |  |
| GIST | 10 | 0.4 | 1527 | 1486 (0.97x) |  | 1414 (0.93x) | 1388 (0.91x) |
| GIST | 10 | 0.5 | 1463 | 1451 (0.99x) |  | 1374 (0.94x) | 1350 (0.92x) |
| GIST | 10 | 0.6 | 1288 | 1397 (1.08x) |  | 1316 (1.02x) | 1291 (1.00x) |
| GIST | 10 | 0.7 | - | 1322 |  | 1242 | 1209 |
| GIST | 100 | 0.4 | 1454 | 1308 (0.90x) |  | 1201 (0.83x) | 1186 (0.82x) |
| GIST | 100 | 0.5 | 1375 | 1239 (0.90x) |  | 1127 (0.82x) | 1115 (0.81x) |
| GIST | 100 | 0.6 | 1241 | 1159 (0.93x) |  | 1045 (0.84x) | 1036 (0.83x) |
| GIST | 100 | 0.7 | 991 | 1060 (1.07x) |  | 947 (0.96x) | 939 (0.95x) |
| GIST | 100 | 0.8 | - | 941 |  | 831 | 820 |
| OpenAI-1536 | 10 | 0.4 | 934 | 906 (0.97x) | 852 (0.91x) | 803 (0.86x) | 803 (0.86x) |
| OpenAI-1536 | 10 | 0.5 | 932 | 905 (0.97x) | 852 (0.91x) | 803 (0.86x) | 803 (0.86x) |
| OpenAI-1536 | 10 | 0.6 | 919 | 899 (0.98x) | 846 (0.92x) | 796 (0.87x) | 796 (0.87x) |
| OpenAI-1536 | 10 | 0.7 | 891 | 886 (0.99x) | 832 (0.93x) | 783 (0.88x) | 784 (0.88x) |
| OpenAI-1536 | 10 | 0.8 | 761 | 855 (1.12x) | 801 (1.05x) | 749 (0.98x) | 751 (0.99x) |
| OpenAI-1536 | 10 | 0.85 | 444 | 816 (1.84x) | 767 (1.73x) | 712 (1.60x) | 715 (1.61x) |
| OpenAI-1536 | 10 | 0.9 | - | 724 | 698 | 640 | 643 |
| OpenAI-1536 | 100 | 0.4 | 926 | 884 (0.95x) | 828 (0.89x) | 778 (0.84x) | 774 (0.84x) |
| OpenAI-1536 | 100 | 0.5 | 915 | 869 (0.95x) | 813 (0.89x) | 762 (0.83x) | 758 (0.83x) |
| OpenAI-1536 | 100 | 0.6 | 901 | 850 (0.94x) | 792 (0.88x) | 743 (0.82x) | 738 (0.82x) |
| OpenAI-1536 | 100 | 0.7 | 863 | 821 (0.95x) | 762 (0.88x) | 712 (0.83x) | 708 (0.82x) |
| OpenAI-1536 | 100 | 0.8 | 685 | 757 (1.11x) | 699 (1.02x) | 652 (0.95x) | 647 (0.94x) |
| OpenAI-1536 | 100 | 0.85 | 355 | 688 (1.94x) | 635 (1.79x) | 591 (1.66x) | 584 (1.65x) |
| OpenAI-1536 | 100 | 0.9 | - | 572 | 535 | 492 | 488 |
| DEEP-256 | 10 | 0.4 | 5740 |  |  | 5424 (0.94x) | 5389 (0.94x) |
| DEEP-256 | 10 | 0.5 | 5497 |  |  | 5290 (0.96x) | 5262 (0.96x) |
| DEEP-256 | 10 | 0.6 | 4870 |  |  | 5129 (1.05x) | 5110 (1.05x) |
| DEEP-256 | 10 | 0.7 | - |  |  | 4920 | 4888 |
| DEEP-256 | 100 | 0.4 | 5281 |  |  | 4560 (0.86x) | 4466 (0.85x) |
| DEEP-256 | 100 | 0.5 | 5039 |  |  | 4293 (0.85x) | 4197 (0.83x) |
| DEEP-256 | 100 | 0.6 | 4723 |  |  | 4022 (0.85x) | 3930 (0.83x) |
| DEEP-256 | 100 | 0.7 | 3454 |  |  | 3683 (1.07x) | 3594 (1.04x) |
| DEEP-256 | 100 | 0.8 | - |  |  | 3233 | 3139 |
| DEEP-96 | 10 | 0.4 | 7792 | 10074 (1.29x) | 9903 (1.27x) | 9680 (1.24x) | 9938 (1.28x) |
| DEEP-96 | 10 | 0.5 | - | 8744 | 8725 | 8594 | 8877 |
| DEEP-96 | 100 | 0.4 | 7110 | 6265 (0.88x) | 5908 (0.83x) | 5931 (0.83x) | 6042 (0.85x) |
| DEEP-96 | 100 | 0.5 | 5506 | 5377 (0.98x) | 5086 (0.92x) | 5138 (0.93x) | 5227 (0.95x) |
| DEEP-96 | 100 | 0.6 | - | 4484 | 4353 | 4408 | 4491 |
| MSMARCO-1M | 10 | 0.4 | 1511 | 1449 (0.96x) | 1422 (0.94x) | 1371 (0.91x) | 1341 (0.89x) |
| MSMARCO-1M | 10 | 0.5 | 1511 | 1449 (0.96x) | 1422 (0.94x) | 1371 (0.91x) | 1341 (0.89x) |
| MSMARCO-1M | 10 | 0.6 | 1511 | 1449 (0.96x) | 1422 (0.94x) | 1371 (0.91x) | 1341 (0.89x) |
| MSMARCO-1M | 10 | 0.7 | 1510 | 1449 (0.96x) | 1422 (0.94x) | 1371 (0.91x) | 1341 (0.89x) |
| MSMARCO-1M | 10 | 0.8 | 1485 | 1439 (0.97x) | 1415 (0.95x) | 1364 (0.92x) | 1333 (0.90x) |
| MSMARCO-1M | 10 | 0.85 | 1466 | 1432 (0.98x) | 1407 (0.96x) | 1357 (0.93x) | 1326 (0.90x) |
| MSMARCO-1M | 10 | 0.9 | 1344 | 1419 (1.06x) | 1398 (1.04x) | 1348 (1.00x) | 1316 (0.98x) |
| MSMARCO-1M | 10 | 0.95 | - | 1325 | 1352 | 1321 | 1283 |
| MSMARCO-1M | 100 | 0.4 | 1496 | 1408 (0.94x) | 1373 (0.92x) | 1323 (0.88x) | 1279 (0.86x) |
| MSMARCO-1M | 100 | 0.5 | 1491 | 1405 (0.94x) | 1368 (0.92x) | 1318 (0.88x) | 1275 (0.85x) |
| MSMARCO-1M | 100 | 0.6 | 1475 | 1386 (0.94x) | 1347 (0.91x) | 1297 (0.88x) | 1253 (0.85x) |
| MSMARCO-1M | 100 | 0.7 | 1453 | 1362 (0.94x) | 1321 (0.91x) | 1268 (0.87x) | 1224 (0.84x) |
| MSMARCO-1M | 100 | 0.8 | 1365 | 1326 (0.97x) | 1278 (0.94x) | 1225 (0.90x) | 1180 (0.86x) |
| MSMARCO-1M | 100 | 0.85 | 1131 | 1288 (1.14x) | 1239 (1.10x) | 1189 (1.05x) | 1140 (1.01x) |
| MSMARCO-1M | 100 | 0.9 | - | 1211 | 1167 | 1125 | 1068 |

## 3. Recall at equal nprobe, E8Q / RaBitQ-Library at one bit per dimension

| dataset | k | nprobe 8 | 32 | 128 | largest | difference over all nprobe |
|---|---|---|---|---|---|---|
| GIST | 10 | 0.4464 / 0.4440 | 0.6156 / 0.6130 | 0.6882 / 0.6798 | 0.6978 / 0.6906 | +0.0002 to +0.0086 |
| GIST | 100 | 0.3714 / 0.3707 | 0.6173 / 0.6089 | 0.7447 / 0.7285 | 0.7703 / 0.7513 | -0.0001 to +0.0190 |
| OpenAI-1536 | 10 | 0.7224 / 0.7106 | 0.8004 / 0.7856 | 0.8450 / 0.8338 | 0.8628 / 0.8518 | +0.0038 to +0.0148 |
| OpenAI-1536 | 100 | 0.6862 / 0.6815 | 0.7794 / 0.7714 | 0.8346 / 0.8243 | 0.8620 / 0.8510 | +0.0004 to +0.0109 |
| DEEP-256 | 10 | 0.5552 / 0.5374 | 0.6242 / 0.6000 | 0.6334 / 0.6060 | 0.6316 / 0.6042 | +0.0040 to +0.0278 |
| DEEP-256 | 100 | 0.5474 / 0.5393 | 0.6794 / 0.6595 | 0.7127 / 0.6882 | 0.7147 / 0.6900 | +0.0002 to +0.0252 |
| DEEP-96 | 10 | 0.4764 / 0.4016 | 0.4922 / 0.4044 | 0.4918 / 0.4030 | 0.4920 / 0.4020 | +0.0358 to +0.0900 |
| DEEP-96 | 100 | 0.5444 / 0.4797 | 0.5822 / 0.4995 | 0.5852 / 0.4966 | 0.5844 / 0.4935 | +0.0153 to +0.0909 |
| MSMARCO-1M | 10 | 0.8858 / 0.8778 | 0.9078 / 0.8996 | 0.9150 / 0.9084 | 0.9182 / 0.9114 | +0.0040 to +0.0090 |
| MSMARCO-1M | 100 | 0.7815 / 0.7762 | 0.8444 / 0.8349 | 0.8667 / 0.8550 | 0.8734 / 0.8610 | +0.0011 to +0.0126 |

## 4. QPS of ERA in these runs / in the main runs, recall 0.8 to 0.97

| dataset | k | arm | range | geometric mean | same recall at every nprobe |
|---|---|---|---|---|---|
| MSMARCO-10M, TREC queries | 10 | ERA B2 | 0.985 to 0.990 | 0.987 | yes |
| MSMARCO-10M, TREC queries | 100 | ERA B2 | 0.984 to 0.987 | 0.985 | yes |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 10 | ERA B2 | 0.992 to 0.994 | 0.993 | yes |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | ERA B2 | 0.992 to 0.996 | 0.995 | yes |
| MSMARCO-10M, held-out passages | 10 | ERA B2 | 1.005 to 1.009 | 1.007 | yes |
| MSMARCO-10M, held-out passages | 100 | ERA B2 | 1.005 to 1.005 | 1.005 | yes |
| MSMARCO-10M, held-out passages, 16 threads | 10 | ERA B2 | 0.996 to 1.010 | 1.002 | yes |
| MSMARCO-10M, held-out passages, 16 threads | 100 | ERA B2 | 0.995 to 1.009 | 1.001 | yes |
| MSMARCO-1.25M | 10 | ERA B2 | 1.015 to 1.021 | 1.018 | yes |
| MSMARCO-1.25M | 100 | ERA B2 | 1.014 to 1.017 | 1.016 | yes |
| MSMARCO-2.5M | 10 | ERA B2 | 0.993 to 0.997 | 0.995 | yes |
| MSMARCO-2.5M | 100 | ERA B2 | 0.990 to 0.995 | 0.993 | yes |
| MSMARCO-5M | 10 | ERA B2 | 0.983 to 0.994 | 0.990 | yes |
| MSMARCO-5M | 100 | ERA B2 | 0.984 to 0.991 | 0.987 | yes |
| GIST | 10 | ERA B2 | 1.009 to 1.021 | 1.014 | yes |
| GIST | 10 | ERA B4 | 1.016 to 1.028 | 1.020 | yes |
| GIST | 10 | ERA B5 | 1.022 to 1.029 | 1.025 | yes |
| GIST | 100 | ERA B2 | 1.006 to 1.011 | 1.009 | yes |
| GIST | 100 | ERA B4 | 1.004 to 1.014 | 1.011 | yes |
| GIST | 100 | ERA B5 | 1.017 to 1.026 | 1.022 | yes |
| OpenAI-1536 | 10 | ERA B2 | 1.031 to 1.034 | 1.032 | yes |
| OpenAI-1536 | 10 | ERA B3 | 0.999 to 1.008 | 1.002 | yes |
| OpenAI-1536 | 10 | ERA B4 | 0.995 to 0.998 | 0.997 | yes |
| OpenAI-1536 | 10 | ERA B5 | 0.990 to 0.997 | 0.994 | yes |
| OpenAI-1536 | 100 | ERA B2 | 1.028 to 1.033 | 1.031 | yes |
| OpenAI-1536 | 100 | ERA B3 | 1.000 to 1.007 | 1.005 | yes |
| OpenAI-1536 | 100 | ERA B4 | 0.995 to 1.022 | 1.003 | yes |
| OpenAI-1536 | 100 | ERA B5 | 0.994 to 1.002 | 0.999 | yes |
| DEEP-256 | 10 | ERA B4 | 1.006 to 1.013 | 1.010 | yes |
| DEEP-256 | 10 | ERA B5 | 1.003 to 1.006 | 1.004 | yes |
| DEEP-256 | 100 | ERA B4 | 0.999 to 1.008 | 1.003 | yes |
| DEEP-256 | 100 | ERA B5 | 0.995 to 1.004 | 1.000 | yes |
| DEEP-96 | 10 | ERA B3 | 1.009 to 1.020 | 1.014 | yes |
| DEEP-96 | 10 | ERA B4 | 1.015 to 1.047 | 1.030 | yes |
| DEEP-96 | 10 | ERA B5 | 1.027 to 1.035 | 1.030 | yes |
| DEEP-96 | 100 | ERA B3 | 1.021 to 1.049 | 1.036 | yes |
| DEEP-96 | 100 | ERA B4 | 1.017 to 1.062 | 1.041 | yes |
| DEEP-96 | 100 | ERA B5 | 1.038 to 1.049 | 1.042 | yes |
| MSMARCO-1M | 10 | ERA B2 | 0.997 to 1.005 | 1.000 | yes |
| MSMARCO-1M | 10 | ERA B3 | 1.000 to 1.002 | 1.001 | yes |
| MSMARCO-1M | 10 | ERA B4 | 0.998 to 1.000 | 0.999 | yes |
| MSMARCO-1M | 10 | ERA B5 | 0.987 to 0.991 | 0.989 | yes |
| MSMARCO-1M | 100 | ERA B2 | 0.996 to 1.000 | 0.998 | yes |
| MSMARCO-1M | 100 | ERA B3 | 0.997 to 1.002 | 1.000 | yes |
| MSMARCO-1M | 100 | ERA B4 | 1.002 to 1.003 | 1.002 | yes |
| MSMARCO-1M | 100 | ERA B5 | 0.981 to 0.992 | 0.984 | yes |

All: 0.981 to 1.062, geometric mean 1.007.

## 5. Recall levels of the paper that E8Q reaches: its QPS next to the methods of the main run

| dataset | k | recall | budget | E8Q (these runs) | ERA | SAQ | CAQ | RaBitQ-Library |
|---|---|---|---|---|---|---|---|---|
| MSMARCO-10M, TREC queries | 100 | 0.8 | B2 | 97 | 659 | 476 | 364 | 470 |
| MSMARCO-10M, TREC queries | 100 | 0.8 | B3 | 97 | 635 | 473 | 431 | 563 |
| MSMARCO-10M, TREC queries | 100 | 0.8 | B4 | 97 | 606 | 467 | 464 | 543 |
| MSMARCO-10M, TREC queries | 100 | 0.8 | B5 | 97 | 577 | 441 | 477 | 559 |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.8 | B2 | 489 | 6113 | 4172 | 2452 | 2807 |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.8 | B3 | 489 | 5665 | 3994 | 3150 | 3849 |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.8 | B4 | 489 | 5379 | 3850 | 3329 | 4277 |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 0.8 | B5 | 489 | 4830 | 3416 | 3337 | 4344 |
| MSMARCO-10M, held-out passages | 10 | 0.8 | B2 | 1223 | 1312 | 933 | 816 | 1279 |
| MSMARCO-10M, held-out passages | 10 | 0.8 | B3 | 1223 | 1260 | 975 | 862 | 1299 |
| MSMARCO-10M, held-out passages | 10 | 0.8 | B4 | 1223 | 1194 | 977 | 779 | 1277 |
| MSMARCO-10M, held-out passages | 10 | 0.8 | B5 | 1223 | 1182 | 971 | 844 | 1278 |
| MSMARCO-10M, held-out passages | 10 | 0.85 | B2 | 1036 | 1271 | 893 | 779 | 1184 |
| MSMARCO-10M, held-out passages | 10 | 0.85 | B3 | 1036 | 1216 | 934 | 825 | 1223 |
| MSMARCO-10M, held-out passages | 10 | 0.85 | B4 | 1036 | 1148 | 936 | 750 | 1197 |
| MSMARCO-10M, held-out passages | 10 | 0.85 | B5 | 1036 | 1142 | 926 | 808 | 1198 |
| MSMARCO-10M, held-out passages | 100 | 0.8 | B2 | 996 | 1091 | 775 | 706 | 1070 |
| MSMARCO-10M, held-out passages | 100 | 0.8 | B3 | 996 | 1006 | 783 | 750 | 1069 |
| MSMARCO-10M, held-out passages | 100 | 0.8 | B4 | 996 | 945 | 785 | 679 | 1000 |
| MSMARCO-10M, held-out passages | 100 | 0.8 | B5 | 996 | 920 | 770 | 723 | 992 |
| MSMARCO-10M, held-out passages | 100 | 0.85 | B2 | 520 | 1001 | 704 | 637 | 928 |
| MSMARCO-10M, held-out passages | 100 | 0.85 | B3 | 520 | 929 | 715 | 685 | 946 |
| MSMARCO-10M, held-out passages | 100 | 0.85 | B4 | 520 | 872 | 717 | 629 | 890 |
| MSMARCO-10M, held-out passages | 100 | 0.85 | B5 | 520 | 849 | 701 | 670 | 889 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.8 | B2 | 15440 | 18100 | 11418 | 8658 | 16656 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.8 | B3 | 15440 | 17307 | 11539 | 10658 | 17557 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.8 | B4 | 15440 | 16841 | 11657 | 10558 | 17564 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.8 | B5 | 15440 | 16320 | 11166 | 10617 | 16808 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.85 | B2 | 11300 | 17312 | 10875 | 7629 | 13968 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.85 | B3 | 11300 | 16469 | 10776 | 10003 | 15607 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.85 | B4 | 11300 | 15995 | 11086 | 9819 | 15670 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 0.85 | B5 | 11300 | 15561 | 10371 | 9972 | 15422 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.8 | B2 | 10618 | 14217 | 9323 | 7077 | 12256 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.8 | B3 | 10618 | 12696 | 8943 | 9012 | 13353 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.8 | B4 | 10618 | 12141 | 8947 | 8729 | 12595 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.8 | B5 | 10618 | 11602 | 7918 | 8714 | 12746 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.85 | B2 | 3076 | 12281 | 8104 | 5733 | 8704 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.85 | B3 | 3076 | 11141 | 7606 | 7371 | 10269 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.85 | B4 | 3076 | 10569 | 7636 | 7120 | 10086 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 0.85 | B5 | 3076 | 10053 | 6620 | 7004 | 10148 |
| MSMARCO-1.25M | 100 | 0.8 | B2 | 331 | 1052 | 719 | 616 | 1001 |
| MSMARCO-1.25M | 100 | 0.8 | B3 | 331 | 1011 | 711 | 669 | 1060 |
| MSMARCO-1.25M | 100 | 0.8 | B4 | 331 | 971 | 730 | 662 | 997 |
| MSMARCO-1.25M | 100 | 0.8 | B5 | 331 | 928 | 711 | 679 | 996 |
| MSMARCO-2.5M | 100 | 0.8 | B2 | 239 | 947 | 654 | 557 | 829 |
| MSMARCO-2.5M | 100 | 0.8 | B3 | 239 | 899 | 659 | 627 | 912 |
| MSMARCO-2.5M | 100 | 0.8 | B4 | 239 | 860 | 618 | 631 | 858 |
| MSMARCO-2.5M | 100 | 0.8 | B5 | 239 | 819 | 639 | 644 | 872 |
| MSMARCO-5M | 100 | 0.8 | B2 | 139 | 806 | 576 | 471 | 637 |
| MSMARCO-5M | 100 | 0.8 | B3 | 139 | 764 | 560 | 548 | 728 |
| MSMARCO-5M | 100 | 0.8 | B4 | 139 | 739 | 564 | 544 | 700 |
| MSMARCO-5M | 100 | 0.8 | B5 | 139 | 685 | 557 | 547 | 711 |
| OpenAI-1536 | 10 | 0.8 | B2 | 761 | 828 | 460 | 345 | 833 |
| OpenAI-1536 | 10 | 0.8 | B3 | 761 | 802 | 469 | 347 | 812 |
| OpenAI-1536 | 10 | 0.8 | B4 | 761 | 753 | 464 | 345 | 821 |
| OpenAI-1536 | 10 | 0.8 | B5 | 761 | 754 | 467 | 331 | 812 |
| OpenAI-1536 | 10 | 0.85 | B2 | 444 | 790 | 430 | 326 | 737 |
| OpenAI-1536 | 10 | 0.85 | B3 | 444 | 768 | 445 | 333 | 753 |
| OpenAI-1536 | 10 | 0.85 | B4 | 444 | 715 | 444 | 335 | 767 |
| OpenAI-1536 | 10 | 0.85 | B5 | 444 | 717 | 446 | 321 | 760 |
| OpenAI-1536 | 100 | 0.8 | B2 | 685 | 732 | 418 | 335 | 760 |
| OpenAI-1536 | 100 | 0.8 | B3 | 685 | 699 | 425 | 336 | 729 |
| OpenAI-1536 | 100 | 0.8 | B4 | 685 | 656 | 422 | 332 | 710 |
| OpenAI-1536 | 100 | 0.8 | B5 | 685 | 646 | 423 | 327 | 702 |
| OpenAI-1536 | 100 | 0.85 | B2 | 355 | 667 | 370 | 300 | 644 |
| OpenAI-1536 | 100 | 0.85 | B3 | 355 | 630 | 378 | 310 | 652 |
| OpenAI-1536 | 100 | 0.85 | B4 | 355 | 593 | 380 | 308 | 637 |
| OpenAI-1536 | 100 | 0.85 | B5 | 355 | 583 | 381 | 303 | 629 |
| MSMARCO-1M | 10 | 0.8 | B2 | 1485 | 1443 | 1094 | 908 | 1501 |
| MSMARCO-1M | 10 | 0.8 | B3 | 1485 | 1413 | 1086 | 931 | 1496 |
| MSMARCO-1M | 10 | 0.8 | B4 | 1485 | 1365 | 1128 | 868 | 1480 |
| MSMARCO-1M | 10 | 0.8 | B5 | 1485 | 1350 | 1130 | 817 | 1482 |
| MSMARCO-1M | 10 | 0.85 | B2 | 1466 | 1434 | 1083 | 896 | 1485 |
| MSMARCO-1M | 10 | 0.85 | B3 | 1466 | 1405 | 1075 | 922 | 1482 |
| MSMARCO-1M | 10 | 0.85 | B4 | 1466 | 1359 | 1118 | 861 | 1466 |
| MSMARCO-1M | 10 | 0.85 | B5 | 1466 | 1342 | 1118 | 812 | 1470 |
| MSMARCO-1M | 10 | 0.9 | B2 | 1344 | 1418 | 1064 | 876 | 1455 |
| MSMARCO-1M | 10 | 0.9 | B3 | 1344 | 1394 | 1059 | 907 | 1458 |
| MSMARCO-1M | 10 | 0.9 | B4 | 1344 | 1350 | 1104 | 851 | 1444 |
| MSMARCO-1M | 10 | 0.9 | B5 | 1344 | 1331 | 1100 | 804 | 1455 |
| MSMARCO-1M | 100 | 0.8 | B2 | 1365 | 1326 | 978 | 836 | 1383 |
| MSMARCO-1M | 100 | 0.8 | B3 | 1365 | 1275 | 970 | 859 | 1363 |
| MSMARCO-1M | 100 | 0.8 | B4 | 1365 | 1222 | 1002 | 803 | 1309 |
| MSMARCO-1M | 100 | 0.8 | B5 | 1365 | 1201 | 994 | 764 | 1317 |
| MSMARCO-1M | 100 | 0.85 | B2 | 1131 | 1290 | 939 | 802 | 1321 |
| MSMARCO-1M | 100 | 0.85 | B3 | 1131 | 1239 | 932 | 831 | 1319 |
| MSMARCO-1M | 100 | 0.85 | B4 | 1131 | 1187 | 962 | 783 | 1265 |
| MSMARCO-1M | 100 | 0.85 | B5 | 1131 | 1163 | 951 | 746 | 1273 |

## 6. Slowest / fastest round of a point (largest over the arms and nprobe values of a run)

| dataset | k | largest | points above 1.05 |
|---|---|---|---|
| MSMARCO-10M, TREC queries | 10 | 1.023 | 0 of 36 |
| MSMARCO-10M, TREC queries | 100 | 1.019 | 0 of 36 |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 10 | 1.042 | 0 of 36 |
| MSMARCO-10M, TREC queries, 16 threads (repeated) | 100 | 1.181 | 2 of 36 |
| MSMARCO-10M, held-out passages | 10 | 1.022 | 0 of 32 |
| MSMARCO-10M, held-out passages | 100 | 1.026 | 0 of 32 |
| MSMARCO-10M, held-out passages, 16 threads | 10 | 1.080 | 9 of 32 |
| MSMARCO-10M, held-out passages, 16 threads | 100 | 1.121 | 3 of 32 |
| MSMARCO-1.25M | 10 | 1.033 | 0 of 36 |
| MSMARCO-1.25M | 100 | 1.009 | 0 of 36 |
| MSMARCO-2.5M | 10 | 1.016 | 0 of 36 |
| MSMARCO-2.5M | 100 | 1.016 | 0 of 36 |
| MSMARCO-5M | 10 | 1.019 | 0 of 36 |
| MSMARCO-5M | 100 | 1.018 | 0 of 36 |
| GIST | 10 | 1.009 | 0 of 80 |
| GIST | 100 | 1.014 | 0 of 80 |
| OpenAI-1536 | 10 | 1.007 | 0 of 96 |
| OpenAI-1536 | 100 | 1.012 | 0 of 96 |
| DEEP-256 | 10 | 1.027 | 0 of 64 |
| DEEP-256 | 100 | 1.016 | 0 of 64 |
| DEEP-96 | 10 | 1.013 | 0 of 84 |
| DEEP-96 | 100 | 1.023 | 0 of 84 |
| MSMARCO-1M | 10 | 1.019 | 0 of 96 |
| MSMARCO-1M | 100 | 1.009 | 0 of 96 |

