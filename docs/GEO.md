# 公開コホートでの探索解析を再現する

GSE106817 のアレイ単位の評価と、GSE94533 でのマーカー方向の照合を再現します。これらの GEO 形式を読むスクリプトには Python 3.11 以降が必要です。R と Python の一般的なパネル比較は、[共通の入力 CSV](TUTORIAL.md#3-自分のデータを使う) を使います。

## 入力を取得する

プロジェクトのルートで次の PowerShell コマンドを実行します。書き込み先の `data/raw/` は Git の追跡対象から外しています。

```powershell
New-Item -ItemType Directory -Force data/raw
$geo = 'https://ftp.ncbi.nlm.nih.gov/geo'
$files = @{
  'GSE106817_series_matrix.txt.gz' = 'series/GSE106nnn/GSE106817/matrix'
  'GSE94533_family.soft.gz' = 'series/GSE94nnn/GSE94533/soft'
  'GSE94533_Processed_file_Cohort1.xlsx.gz' = 'series/GSE94nnn/GSE94533/suppl'
  'GSE94533_Processed_file_Cohort2.xlsx.gz' = 'series/GSE94nnn/GSE94533/suppl'
}
foreach ($file in $files.Keys) {
  curl.exe --fail --location --output "data/raw/$file" "$geo/$($files[$file])/$file"
  if ($LASTEXITCODE -ne 0) { throw "Download failed: $file" }
}
curl.exe --fail --location --range 0-1048575 --output data/raw/GPL21263_platform_prefix.soft.gz "$geo/platforms/GPL21nnn/GPL21263/soft/GPL21263_family.soft.gz"
if ($LASTEXITCODE -ne 0) { throw 'Platform annotation download failed' }
```

GPL21263 は大きなファミリーファイルなので、最初の1 MiB を取得します。スクリプトは gzip を先頭から読み、完全なプラットフォーム注釈表の終端を確認した時点で止まります。ダウンロードした入力の SHA-256 は各解析の `provenance.csv` に出力されます。

## 解析する

```bash
python -B scripts/benchmark_geo.py data/raw/GSE106817_series_matrix.txt.gz geo_development
python -B scripts/replicate_geo.py data/raw geo_replication
```

1番目のコマンドは、対象・良性・境界悪性を抽出し、同じアレイに載った検体を同じ分割に置きます。学習と評価の検体数、選択された特徴量、対象群対各鑑別群の AUROC を出力します。患者 ID と採取施設は公開行列から照合できないため、患者単位や施設外での評価には追加メタデータが必要です。

2番目のコマンドは、GSE106817 全体で選んだマーカーと方向を使います。GSE94533 の非バッチ調整 TPM を `mirna_tpm` シートから読み、コホート番号と検体名で GEO の SOFT レコードを1対1で照合します。コホート1の `E-1056` は原著の除外に従い、組織型から上皮性卵巣がんと判定できないものと一般の対照も除きます。名前の対応が一意で、シート上で複数の miRNA の合算として扱われていないものだけを評価します。配列の同一性は未確認です。[GSE94533 の原著](https://elifesciences.org/articles/28932) [GPL21263](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL21263)

元の集計と比較する場合は、[GSE106817 の集計](../results/gse106817/summary.csv) と [GSE94533 の集計](../results/gse94533/summary.csv) を参照してください。対象を絞ることによる誤差、検体数、研究としての解釈は [結果記事](RESULTS.md#公開データでの探索解析) に記載しています。
