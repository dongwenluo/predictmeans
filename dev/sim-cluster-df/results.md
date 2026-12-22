# Results: sim-cluster-df (cluster-robust SEs with few clusters)

Percent of true null hypotheses rejected at 5%; 2000 data sets per row; a true 5% lies in 3.7-6.3%.
Clusters of 5 units, ICC 0.5. T: between-cluster treatment; W: within-cluster factor.

## lm, vcov = ~ cluster (CR1)

| clusters | T: n - p | T: G - 1 | T: z | W: n - p | W: G - 1 | W: z |
|---|---|---|---|---|---|---|
| 6 | **12.9** | **6.9** | **14.6** | **8.5** | 4.3 | **9.4** |
| 10 | **8.8** | 5.8 | **9.4** | **7.2** | 5.0 | **8.0** |
| 20 | **6.9** | 5.5 | **7.3** | 5.5 | 4.6 | 5.7 |
| 40 | 5.3 | 4.8 | 5.3 | 5.9 | 5.1 | 5.9 |

## geeglm, exchangeable (sandwich)

| clusters | T: n - p | T: G - 1 | T: z | W: n - p | W: G - 1 | W: z |
|---|---|---|---|---|---|---|
| 6 | **17.0** | **9.6** | **18.2** | **12.5** | 6.2 | **13.7** |
| 10 | **10.8** | **7.6** | **11.5** | **9.0** | **6.3** | **9.7** |
| 20 | **7.6** | **6.5** | **7.9** | 6.2 | 5.2 | **6.3** |
| 40 | 5.7 | 5.1 | 5.8 | 6.2 | 5.7 | **6.3** |

