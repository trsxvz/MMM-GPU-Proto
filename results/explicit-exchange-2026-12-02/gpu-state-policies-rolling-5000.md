### copies

| computation | ms per step | after the loop (s) | sclk of the GPUs while computing (MHz) | fclk (MHz) | mclk (MHz) | largest temperature (C) | mean power (W) | smallest free memory of a NUMA node before (GB) | time in kernels per GPU (s) |
|---|---|---|---|---|---|---|---|---|---|
| r3-gpu-aos-byNODES-rep1 (aos) | 9.5291 | 0.000 | 1514 to 1674 (mean 1594); 1504 to 1687 (mean 1588); 1505 to 1672 (mean 1576); 1501 to 1645 (mean 1539) | 2000; 2000; 1900 to 2000; 2000 | 1200 to 1300; 1200 to 1300; 1200 to 1300; 1200 to 1300 | 65; 66; 67; 66 | 500; 500; 500; 500 | 119 | - |
| r3-gpu-soa-byNODES-rep1 (soa) | 7.6031 | 0.001 | 1505 to 1946 (mean 1585); 1499 to 1939 (mean 1578); 1499 to 1932 (mean 1580); 1493 to 1914 (mean 1527) | 1900 to 2000; 1900 to 2000; 1900 to 2000; 2000 | 1200 to 1300; 1200 to 1300; 1200 to 1300; 1200 to 1300 | 65; 67; 67; 66 | 479; 480; 479; 478 | 119 | - |

### exchange

| computation | ms per step | after the loop (s) | sclk of the GPUs while computing (MHz) | fclk (MHz) | mclk (MHz) | largest temperature (C) | mean power (W) | smallest free memory of a NUMA node before (GB) | time in kernels per GPU (s) |
|---|---|---|---|---|---|---|---|---|---|
| warmup (aos) | 8.5131 | 0.000 | 1513 to 1844 (mean 1624); 1502 to 1863 (mean 1624); 1503 to 1844 (mean 1618); 1501 to 1868 (mean 1624) | 2000; 2000; 2000; 2000 | 1300; 1300; 1300; 1300 | 52; 52; 54; 52 | 179; 179; 177; 172 | 120 | - |
| r3-gpu-aos-byNODES-rep1 (aos) | 9.1681 | 0.001 | 1515 to 1721 (mean 1663); 1504 to 1736 (mean 1681); 1506 to 1722 (mean 1659); 1494 to 1698 (mean 1644) | 1900 to 2000; 1900 to 2000; 1900 to 2000; 1900 to 2000 | 1200 to 1300; 1200 to 1300; 1200 to 1300; 1200 to 1300 | 65; 66; 66; 66 | 482; 484; 480; 482 | 119 | - |
| r3-gpu-soa-byNODES-rep1 (soa) | 6.9869 | 0.000 | 1513 to 1821 (mean 1625); 1504 to 1839 (mean 1665); 1503 to 1824 (mean 1616); 1501 to 1790 (mean 1608) | 2000; 2000; 2000; 1900 to 2000 | 1300; 1300; 1300; 1300 | 67; 67; 67; 67 | 476; 478; 477; 478 | 119 | - |

