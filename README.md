# miRSpec

miRSpec は、血中 miRNA パネルがどの鑑別群で誤検出しやすいかを調べる R・Python の研究用ツールです。正規化済みの発現値から、非対象群をまとめて選ぶパネルと、各鑑別群に共通する方向の差を優先するパネルを、同じ学習・閾値調整・評価分割で比較できます。外部モデルのスコアも評価できます。

## すぐに試す

プロジェクトのルートから、使う言語のコマンドを実行します。付属 CSV は合成データです。R と Python の標準機能だけで動作し、出力先にはまだ存在しないフォルダーを指定します。

```text
Rscript --vanilla scripts/run_panel.R results/demo.csv my_r_run 2 target benign borderline
python -B scripts/run_panel.py results/demo.csv my_python_run 2 target benign borderline
```

`summary.csv` に最小群別 AUROC、感度、最大観測 FPR が出ます。閾値調整に必要な群が不足していても、`ranking.csv` で群別 AUROC を確認できます。

合成実験では、境界悪性群と対象群が強い信号を共有する条件で、反復平均の感度は **2.1% から 55.6%**、最小群別 AUROC は **0.505 から 0.942** になりました。陰性2群を同じ分布から生成した条件では両方法の結果が一致し、テスト時だけ境界悪性群の分布を変えると、群別に選ぶ方法の最大観測 FPR は中央値 **16.4%** でした。[ベンチマークの条件と結果](docs/RESULTS.md)

**公開実データでは改善を確認できませんでした。** GSE106817 のアレイ単位の探索的5分割では、最小群別 AUROC の平均は陰性一括で **0.453**、群別選択で **0.447** でした。GSE94533 では、学習時と同じ方向で両鑑別群を識別した候補は、各規則の10候補中、米国コホート1で0個、コホート2で1個でした。[実データの条件と結果](docs/RESULTS.md#公開データでの探索解析)

- [チュートリアル](docs/TUTORIAL.md) では R・Python での実行、出力の読み方、自分のデータを使う手順を説明します。
- [方法解説](docs/METHODS.md) では特徴量の順位、AUROC、FPR 制約の計算と適用範囲を説明します。
- [研究設計](DESIGN.md) にコホート選定、交絡、独立検証、受入条件を記録しています。

テストは次のコマンドで実行できます。

```text
Rscript --vanilla tests/smoke.R
python -B tests/smoke.py
```

## 関数

| 関数 | 入力と出力 |
| --- | --- |
| `estimate_effects(expression, disease, reference)` | 1 検体を 1 要素とする特徴量ごとの発現ベクトルと、同じ順序の疾患ラベルを渡す。R は列名付き行列・データフレーム・名前付きリスト、Python は名前からベクトルへのマッピングを受け付ける。特徴量×疾患ごとの Hedges の *g*、標準誤差、各群の有効検体数を返す。 |
| `estimate_specificity(effects, target, comparators, delta_target=0.8, delta_other=0.3)` | 共通対照との差を用いて、対象疾患で `abs(g) > delta_target`、指定した全鑑別疾患で `abs(g) < delta_other` に対応する母集団の仮説を検定する。Python の `comparators` はリストなどで渡す。 |
| `fit_panel(expression, disease, target, negative_groups, max_features=3, method="worst_group")` | 学習用の値で特徴量を順位づけし、選択した特徴量・中心・尺度・重みを返す。 `method="pooled"` と比較できる。 |
| `score_panel(panel, expression)` | 学習済みの設定を固定して、各検体のスコアを計算する。 |
| `evaluate_ranking(scores, disease, target, negative_groups)` | 独立評価用のスコアから、対象群対各鑑別群の AUROC と件数を返す。 |
| `calibrate_panel(scores, disease, negative_groups, max_fpr=0.05, confidence=0.95)` | 学習済みのスコア関数を独立した陰性検体に適用し、指定した全非対象群に共通の閾値を求める。群ごとの件数、順位、閾値、状態を返す。群に欠測や検体不足があれば共通の閾値は欠測になる。 |
| `evaluate_panel(scores, disease, target, threshold, comparison=">=", negative_groups=…)` | 評価用に確保した検体のスコアと、評価前に固定した閾値を渡す。対象群の感度、各非対象群の FPR と個別の 95% Wilson 区間、非対象群の最大観測 FPR を返す。`calibrate_panel()` と併用する場合は、返された `threshold` と `comparison` の両方を渡す。`negative_groups` を指定すると、評価データの群が計画と一致することを検査する。 |

R は `source("R/mirspec.R")` で関数を読み込みます。Python は `PYTHONPATH` に `python/` を追加して `mirspec` をインポートします。出力の表は、R ではデータフレーム、Python では辞書のリストです。実行例は上記のスクリプトにあります。

閾値の決定に使う仮定、必要検体数、パネル比較の条件は [研究設計](DESIGN.md) に記載しています。

## 推定と検証の設計

- Hedges の *g* は疾患群から共通対照群を引き、プールした標準偏差で標準化します。標準誤差には `metafor::escalc(measure="SMD", vtype="LS")` と同じ大標本分散式を使います。欠測は特徴量×群ごとに除外し、群内の観測値が 2 件未満、またはプール分散がゼロなら、その対比に状態を記録します。等分散を想定した単一コホート内の未調整の比較です。[metafor の計算式](https://github.com/wviechtb/metafor/blob/master/R/escalc.r#L935-L956)
- 特異性の基準法には正規近似を使います。対象疾患の最小効果検定は正負の両方向を Bonferroni 補正し、鑑別疾患は両側の同等性限界を二つの片側検定（TOST）で調べます。全条件の p 値の最大値を特徴量ごとの `p_value` とします。帰無仮説は「少なくとも一条件が満たされない」ため、この組み合わせに疾患対比間の独立性は不要です。必須の対比が欠けた場合は `incomplete` になります。探索結果は特徴量間の多重性を扱う必要があり、小標本での正規近似と閾値への感度も実データ解析前に確認します。メモの事後確率モデルは、複数コホートで検証する候補です。[Schuirmann の同等性検定](https://pubmed.ncbi.nlm.nih.gov/3450848/)
- GSE106817 の良性卵巣疾患はシリーズ全体でも 29 検体です。仮に非がん対照 2,759 検体がすべて使えて点推定がゼロでも、同等性幅 0.3 での片側 p 値は約 0.054 です。さらに、独立した良性 29 検体で偽陽性が 0 件でも、両側 95% Wilson 区間の上限は約 11.7% です。良性疾患は重要な評価対象なので、件数と区間を添えて報告し、5% を高い精度で検証するには独立した追加検体を用います。[GEO の GSE106817](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106817)

## 実データの検証

最初の対象は、卵巣腫瘤における浸潤性上皮性卵巣がんと良性・境界悪性の鑑別です。GSE106817 の公開データには検体とアレイの識別子があり、患者 ID は確認できなかったため、探索解析はアレイ単位で分けました。独立した GSE94533 では GEO の診断と測定列を照合し、測定法をまたいだマーカー方向を調べました。[再現手順](docs/GEO.md) [GSE106817](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106817) [GSE94533](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94533)

パネル学習では患者単位で学習・閾値調整・評価を分け、前処理と特徴量選択を学習内で行います。同じ分割、パネルサイズ、閾値調整条件を使い、通常の LASSO、特異性で候補を絞る LASSO、群別重み付きモデル、最悪群の代理損失を抑えるモデルを比較します。主要比較は全指定群に共通の FPR 上限で校正した閾値における感度です。必要な群の検体数が不足する場合、観測された疾患別 FPR は区間とともに記述的に報告します。
