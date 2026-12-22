# Monthly US portfolio and factor data

## Data used in the empirical application

- [100 value-weighted portfolio returns (CSV)](https://raw.githubusercontent.com/a91quaini/SparsePortfolioSelection/4115328241b298ede63f3d9b4797c94a61fe6932/data-raw/mebeme_ind_monthly/100_Portfolios_10x10.csv)
- [Five factors and the one-month risk-free rate (CSV)](https://raw.githubusercontent.com/a91quaini/SparsePortfolioSelection/4115328241b298ede63f3d9b4797c94a61fe6932/data-raw/mebeme_ind_monthly/F-F_Research_Data_5_Factors_2x3.csv)

Both source files are in the data directory. Their contents match the archived files at the linked commit. The [official portfolio series](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/100_Portfolios_10x10_CSV.zip) and [official factor series](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/F-F_Research_Data_5_Factors_2x3_CSV.zip) are updated by the Kenneth R. French Data Library. Use the two archived CSVs to reproduce the article.

### Analysis file

[Alpha_monthly_panel_200907_202406.csv](data/Alpha_monthly_panel_200907_202406.csv) contains 180 rows, one per month. Values are in percentage points. A value of 1.00 represents a 1% monthly return.

- Date is the calendar month in YYYYMM format.
- Mkt-RF, SMB and HML enter both models. RMW and CMA enter FF5 only.
- RF is the monthly risk-free rate. It is included for reference.
- The 100 columns with prefix Excess_ are portfolio returns after subtraction of RF. Use them directly as dependent variables. The original labels follow the prefix, with spaces replaced by underscores. The portfolios are ordered first by size decile and then by book-to-market decile.

Run `python prepare_panel.py` to regenerate this CSV using only the Python standard library. The script checks both input files before constructing the panel. It uses exact decimal subtraction at the precision of the original tables.

### Original inputs

Run `python download_data.py data` to retrieve or verify the archived input files. Supply a directory as the first argument to select a different
destination. The script reuses verified local files. The input files contain
percentage returns and an integer YYYYMM column called `Date`.

The Kenneth R. French Data Library describes the [100 portfolios formed
on size and book-to-market](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/Data_Library/det_100_port_sz.html)
and the [five factors](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/Data_Library/f-f_5_factors_2x3.html).
The 100 portfolios are reconstituted each June at the intersections of
NYSE size and book-to-market deciles. The analysis uses value-weighted
monthly returns.

For a fixed vintage, use the [archived monthly CSV tables](https://github.com/a91quaini/SparsePortfolioSelection/tree/4115328241b298ede63f3d9b4797c94a61fe6932/data-raw/mebeme_ind_monthly)
in the SparsePortfolioSelection repository, commit
`4115328241b298ede63f3d9b4797c94a61fe6932`. Both tables run through October
2025. This archive stores the separate monthly tables extracted from the
multi-section French data files. The download script checks the SHA-256
digest of each archived file. Later French releases can revise historical
observations.

Use July 2009 through June 2024, inclusive. All 100 portfolios are observed
in each of these 180 consecutive months. The adjacent months have missing
values, coded as -99.99 for BIG HiBM in June 2009 and ME9 BM10 in July 2024.
There is no imputation. Subtract RF once from each portfolio return.
Mkt-RF is already an excess return. The additional factors in the five-factor
model are SMB, HML, RMW and CMA from the five-factor release.

The three- and five-factor specifications use the same Mkt-RF, SMB and HML
columns from the five-factor file. The five-factor specification also
uses RMW and CMA. The separate three-factor release is not used.

The two additional simulation factors are calibrated on 552 presample
monthly observations on RMW and CMA, July 1963 to June 2009. This sample
ends one month before the portfolio application begins. The script
calibrate_factors.py uses the same verified archive.

### SHA-256 of the archived CSVs

- `100_Portfolios_10x10.csv`  `2c5093233b4b8c57c023afee1fe3e999e735ce23d3d08804b5e79dd928044926`
- `F-F_Research_Data_5_Factors_2x3.csv`  `d423b9a3fabce61b443d4a78723fc3abdea0aeffbfdea92522a24971e520b4f0`
