# Test reference data

- `ar6_metrics_supplement_cleaned.csv`: IPCC AR6 WG1 Table 7.SM.7 (emission metrics of CO2,
  CH4, N2O and the halocarbons), file `data_output/7sm/metrics_supplement_cleaned.csv` of the
  AR6 code repository https://github.com/chrisroadmap/ar6 at commit
  24f279260fc2d1ebd09b2bd4114f2be11859e925. MIT licence, Copyright (c) Chris Smith. Used
  unchanged as reference values in `tests/test_ar6_core.py`.
- `ar6_errata_2025_table_7sm7.csv`: 41 rows of AR6 WGI Table 7.SM.7 as corrected by the IPCC AR6
  WGI errata (version 7 October 2025, Chapter 7 Supplementary Material p. 16; errata pages 5-12),
  transcribed from the errata. Rows with copy errors in the errata (HFO-1123, HFO-1132a, HFO-1141)
  are not included.
