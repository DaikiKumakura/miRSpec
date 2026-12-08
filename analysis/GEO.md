# Downloading the public inputs

From the repository root (PowerShell or any shell with curl):

```sh
mkdir -p data/raw
geo=https://ftp.ncbi.nlm.nih.gov/geo/series
curl --fail -L -o data/raw/GSE106817_series_matrix.txt.gz $geo/GSE106nnn/GSE106817/matrix/GSE106817_series_matrix.txt.gz
curl --fail -L -o data/raw/GSE112264_series_matrix.txt.gz $geo/GSE112nnn/GSE112264/matrix/GSE112264_series_matrix.txt.gz
curl --fail -L -o data/raw/GSE113486_series_matrix.txt.gz $geo/GSE113nnn/GSE113486/matrix/GSE113486_series_matrix.txt.gz
```

SHA-256 of the files used for the reported results:
    58050e72ab6f8212951538e0d5590505c73831b36f66ef21d44b7254f6c39eb2 *data/raw/GSE106817_series_matrix.txt.gz
    d4d43c2309abba7eac194827f651b02bc747b9e0d243c801dd866d4d3e447c91 *data/raw/GSE112264_series_matrix.txt.gz
    c88fec98d3fd64cb0c8f4981be42c864c282354ee5a9f8a05b9214f7306be2b1 *data/raw/GSE113486_series_matrix.txt.gz
