# primerblast-oss

[![Release](https://img.shields.io/github/v/release/light-suzuki/primerblast-oss?sort=semver)](https://github.com/light-suzuki/primerblast-oss/releases)
[![CI](https://github.com/light-suzuki/primerblast-oss/actions/workflows/ci.yml/badge.svg)](https://github.com/light-suzuki/primerblast-oss/actions/workflows/ci.yml)
[![Benchmark](https://github.com/light-suzuki/primerblast-oss/actions/workflows/benchmark.yml/badge.svg)](https://github.com/light-suzuki/primerblast-oss/actions/workflows/benchmark.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.8%2B-blue.svg)](https://www.python.org/)

[English](README.md) | **日本語**

手元のゲノムでPCRプライマーを設計し、入力したオリゴで増幅し得る領域を調べるツールです。
GUIと統合CLIを備え、Primer3・BLAST+の計算と配列の保存はローカルで行います。

![目的から選べるローカルPCRのGUI。通常BLASTとPrimer3も利用可能](docs/screenshots/start-ja.jpg)

## 同じ長さの別座位産物を見分ける

既存プライマーの `check` では、予測産物ごとに参照DB・配列名・座標・産物長を追えます。同じ合成配列を2本のcontigに置いた例では、同じペアから172 bpの産物が各contigに1件ずつ出ました。ゲル上で1本に見えるサイズでも、候補座位は2つあります。解釈の範囲は検索したDBと条件までで、実際の増幅・バンドの由来は実験で確認します。 [実装・判定例](tests/test_specificity.py)

## まず使うには

| やりたいこと | GUI | CLI |
|---|---|---|
| プライマー設計と特異性確認 | PCR設計 | `design` |
| 手持ちのオリゴによる予測産物を調べる | PCR確認 | `check` |
| DNA配列を通常のBLASTで検索する | 通常BLAST | BLAST+を直接使用 |
| 検索DBなしでプライマー候補を設計する | Primer3 | Primer3を直接使用 |
| ゲノムの検索DBを作る | ゲノムの準備 | `makedb` |

[パッケージと必須ツールをインストール](#インストール)してから起動します。

```bash
python -m primerblast_oss.webapp --no-browser
```

ブラウザで[localhost:8799](http://localhost:8799/)を開きます。
BLAST+・`primer3_core`は必須です。WindowsではWSL側でツールとサーバーを動かし、
Windowsのブラウザから操作できます。[必要環境](#必要環境)・[GUIの設定](#web-guiオプション)も参照してください。

1. 参照BLAST DBを選ぶか「ゲノムの準備」で作ります。同じ参照のFASTA（`.fai`付き）と
   GFF3があれば、熱力学評価・増幅領域の参照配列・遺伝子名も確認できます。
2. 「PCR確認」に発注済みオリゴを**5′→3′**で入力します。逆相補候補の自動確認は
   **OFF**が初期値です。OFFでも両鎖を検索し、指定条件内のF/R・R/F・F/F・R/Rを検査します。
3. コピー元の鎖や配列の向きが心配なら**ON**にします。入力そのものと、逆相補にした
   別オリゴの候補を分けて確認できます。元の入力は書き換えません。

![逆相補候補の自動確認はOFFでも入力オリゴを両鎖検索する](docs/screenshots/input-ja.jpg)

計算中は工程・処理件数・経過時間を表示し、評価が完了したDB／入力候補から途中結果を追加します。
途中結果では未完了の検索を陰性扱いにしません。完了後もサーバー計算の総時間と工程別時間を残します
（通信・ブラウザ描画時間は含みません）。産物ごとの断片長（bp）と参照FASTA保存を一覧表示し、
「FASTAを表示・コピー」から本文を取り出せます。産物0件の場合は長さ・産物FASTAがない理由を表示します。

![120 bpの断片長と参照FASTAの表示・コピー](docs/screenshots/pcr-fragments-ja.jpg)

<details>
<summary>結果の見方：入力そのものと逆相補にした別オリゴ</summary>

![入力配列の結果と変更した別オリゴの結果を分けて表示](docs/screenshots/results-ja.jpg)

この合成例では、入力そのものから120 bpのF/F産物が1件予測されます。
Rを逆相補にした別オリゴでは103 bpのF/R候補が2件追加されます。
その仮説の反応にも既存のF/F産物が表示されますが、新しい逆相補候補としては数えません。
検索だけでは入力ミスの断定や実PCRでの増幅保証はできません。

![産物詳細で入力と候補配列、伸長方向、遺伝子名、参照FASTAを確認](docs/screenshots/product-ja.jpg)

産物の詳細を開くと、実際の伸長方向とオリゴ、重なる遺伝子名、参照FASTAを確認できます。
参照配列はゲノム＋鎖で、プライマーのミスマッチや5′テールを反映した実PCR産物ではありません。
画面はすべて合成データです。[同じデモを再現する手順](docs/screenshots/README.md)も公開しています。

</details>

[CLIの使い方](#使い方) · [検証状況](#検証状況) ·
[ベンチマーク](#ベンチマーク) · [次に進める課題](docs/ROADMAP.md)

植物育種・遺伝学向けの、ローカルかつオープンソースな **Primer-BLAST 相当のコマンドラインツール**。**Primer3** でPCRプライマーを設計し、ローカルのBLAST+データベースに対して**特異性**を完全オフラインで検証します — 未公開ゲノムや複数品種の同時スクリーニングを含みます。さらに in-silico PCR、領域全体のタイリング、プライマー下SNP検出、アンプリコン保存性、CAPS/dCAPS、アレル特異的PCR（AS-PCR / tetra-ARMS）マーカー設計、実験者向けリスク評価も備えます。

> コアは純Python(標準ライブラリのみ)で、`primer3_core` と BLAST+ を外部プロセスとして呼び出します。ユニットテストは**外部ツールもデータも不要**です。

## GUIの配列ツール

GUI（`python -m primerblast_oss.webapp`）には **通常BLAST** と **Primer3** の
独立タブがあります。`blastn`・`makeblastdb`・`primer3_core` は必須の外部ツールです。
通常BLASTはDNA / 複数配列FASTAを両鎖検索し、相同性・座標・アラインメントとTSVを返します。
Primer3は検索DBなしで設計でき、特異性は未確認と表示します。候補オリゴを「PCR確認」へ送れます。

「PCR確認」では発注済みの5′→3′配列をそのまま入力してください。F/Rの順番や＋/−鎖の指定は不要です。
ゲノム表示から配列をコピーした場合は「逆相補候補の自動確認」をONにすると、入力と逆相補の組合せを
別々に検証します（2本まで）。表示した候補オリゴを確認してください。実際に使うプライマーが変わると
増幅結果も変わるため、仮説の産物を混合したPCR結果として扱いません。

結果は「入力配列そのもの」と「入力を変更した別オリゴの候補」に分けて表示します。
各プライマーの入力・逆順・相補（3′→5′）・逆相補（5′→3′）を見比べられます。
各産物には実際のF/R伸長方向・座標・ミスマッチ数・採用オリゴを表示し、F/Rラベルが逆でも
入力のままで増幅する場合と、逆相補への変更がある候補を区別します。F/F・R/Rの産物は別に数えます。
産物がない場合も各プライマーの一致位置と方向を確認できます（一覧は200件まで、件数は全候補を集計）。
入力の2本では産物が未検出で、変更候補に産物がある場合は配列の向きの確認を案内します。
検索が不完全な場合は未確定と表示します。入力ミスかどうかの断定や実験での増幅保証はできません。

各予測産物から増幅領域の**参照FASTA**を取得できます。対応するゲノムFASTA（既存の`.fai`が必要）を
指定するか、`blastdbcmd`で検索DBから取得します。これはゲノム＋鎖の配列で、プライマーのミスマッチや
5′テールを反映した実PCR産物ではありません。対応GFF3を指定すると重なる遺伝子名 / IDも表示します。
FASTA・GFF3の欄は最初の検索DBに対応します。複数DBのFASTAには共通の`DB=FASTA`設定、
注釈には共有APIの`db_gff3`（DBパス→GFF3パス）を使えます。参照が未指定・不一致の場合は未確認として表示します。

通常BLAST・Primer3単体の入口はGUI専用です。CLIとJSONエージェントCLIはPCRの統合処理に対応し、
`python -m primerblast_oss agent schema`で利用可能な処理の入力仕様を確認できます。

## なぜローカルかつオープンソースか

NCBI Primer-BLAST は優れていますが、**オープンソースではなく**、ホスト型のWebサービスとしてのみ動作します。実務上これは、監査・フォーク・自前ホストができず、手元のデータの隣で動かせず、未公開・エンバーゴ中のゲノムを投入できないことを意味します。

外部サービスへの依存は、パイプラインをその可用性やポリシー(レート制限、メンテナンス、時折の障害)に縛りつけます。ワークフローを**ローカル・オフライン**に保てばその依存が消え、実行が完全に再現可能になります — FASTA・GFF3・VCF・BLAST DB・ツールのバージョンを固定でき、キューもログインも不要です。これは、Webツールがそもそも扱えないケース(ローカル・未公開・複数品種のゲノム)で最も効いてきます。

primerblast-oss は **MITライセンス**なので、誰でも読み、動かし、その上に構築できます。

## なぜ作ったか

NCBI Primer-BLAST は2つのことを行います:(1) Primer3 が候補プライマーを設計し、(2) BLAST が各プライマーをデータベースに照合して**ヒットを予測アンプリコンにペアリング**し、意図しないPCR産物を洗い出します。ローカルの「プライマー + BLAST」スクリプトの多くはプライマー単位のBLASTだけを行い、(2) — 実際にオフターゲット産物を検出する部分 — を欠いています。

`primerblast-oss` は (2) の独立実装です — NCBIそのままのアルゴリズムではなく、BLASTアラインメントに基づくプライミングモデルを用います — そして、ローカルで育種指向のワークフローが必要とする要素に焦点を当てています:

| | NCBI Primer-BLAST | PrimerServer2 | primerblast-oss |
|---|---|---|---|
| Primer3 による設計 | ✅ | ✅ | ✅ |
| BLASTヒットを予測アンプリコンにペアリング | ✅ | ✅ | ✅ |
| いずれのプライマー由来でも F/F, R/R, F/R のオフターゲット産物 | ✅ | ✅ | ✅ |
| 3'末端を考慮したプライミングモデル | ✅ | ✅ (`--use-3-end`) | ✅ |
| **未公開/ローカル**ゲノムでオフライン動作 | 困難 | ✅ | ✅ |
| 熱力学的オフターゲット評価(Tmベース) | ✅ | ✅ (コアモデル) | オプション (primer3-py) |
| プールの**多重**プライマーダイマー *チェック* | — | ✅ | ✅ |
| **多重**互換セット *設計*(ターゲット毎に1ペア) | — | — | ✅ |
| 1回の実行で**複数データベース**をスクリーニング | — | 部分的 | ✅ |
| 貼り付けたプライマーからの **in-silico PCR**(向き非依存) | — | ✅ | ✅ |
| 重複アンプリコンで**領域全体をタイリング** | — | — | ✅ |
| オフターゲットのゲル分離性(サイズ差考慮) | — | — | ✅ |
| 育種アッセイ: GFF3/VCF/CAPS/QTL + リスク | — | — | ✅ |
| スクリプト可能なCLI + ライブラリ、キュー/ログイン不要 | 限定的 | ✅ | ✅ |
| キュレーション済み・継続更新されるデータベース | ✅ | — | — |
| 成熟したホスト型Webサーバー | ✅ | ✅ | ローカルGUIのみ |

これは**ローカル・オフラインのワークフローへの適合**についての話であって、総合的に優れているという主張ではありません。NCBI Primer-BLAST には本ツールにない実利があります:キュレーションされ継続更新されるデータベース、成熟した熱力学モデル、より踏み込んだプライマーダイマー/ヘアピン解析です。[PrimerServer2](https://github.com/billzt/PrimerServer2) も強力なローカルツールでコアのレシピを多く共有しています。primerblast-oss がその上に足しているのは、領域全体のタイリング、ゲル分離性、1回実行のマルチDBスクリーニング、育種アッセイ(GFF3/VCF/CAPS/QTL/risk)、そしてダイマーの*チェック*だけでなく多重互換セットの*設計*です。複数列に ✅ がある場合、その能力が各側に存在することを意味するだけで、内部モデルが同一であるとか出力が一致することを意味しません。

**ベンチマーク(要約):** 2026-10-02のPR #62レビューで**271テスト・実ツールによる合成検証20/20項目**が成功し、旧コードでは新規回帰テスト18件の失敗を再現しました。DoTsによる実ゲノム比較は、文献の実験由来737ペアと計算設計2,072マーカーを別々に報告しています。この大規模パネルは今回再実行しておらず、実PCRの検証でもありません。2026-09-27のPrimerServer2再比較は**40座位中31座位(77.5%)**で座標が一致し、9座位の不一致の原因判定は未完了です。過去の比較は§7–§10、新しい結果と検証範囲は[`benchmarks/RESULTS.md`](benchmarks/RESULTS.md) §11–§12を参照してください。

## 検証状況

短期目標は、ローカルでスクリプト可能なプライマー作業における **PrimerServer2 のスーパーセット**であること:ローカルゲノムでその特異性挙動に一致しつつ、マルチDBスクリーニング、タイリング、マーカー設計、育種アッセイ出力、オフライン再現性を加えること。現時点の根拠:

- **PrimerServer2とのTAIR10 40座位再比較(2026-09-27)。** 産物数は32/40、サイズと座標は**31/40(77.5%)**で一致しました。決定的なサンプリングであり、均等なランダム標本ではありません。9座位の不一致の原因判定は未完了で、どちらの予測も生物学的な正解とは扱いません。以前の非反復座位33/36は別の過去実験です([`benchmarks/RESULTS.md`](benchmarks/RESULTS.md) §9・§11)。
- **完全一致座位と重複情報の修正(2026-10-02)。** PR #62を独立に確認し、271テスト・合成検証20項目が成功しました。DoTsが別途報告した実ゲノムパネルでは、実験由来14反応で同一の43行を除去し、ユニークな産物レコードの集合を保持しています。実PCRの感度・特異度を証明する結果ではありません(§12)。
- **PrimerServer2、*Lotus japonicus*。** 手検証3ペアがアンプリコン数・サイズ・座標で完全一致(§7)。
- **NCBI Primer-BLAST(6座位)。** 6ペアをライブのNCBIサービスと両ローカルツールに通しました。3つのクリーンな座位では三者が完全一致。残る3つの境界的座位でも primerblast-oss は **NCBI/PrimerServer2 の範囲内**に収まり、1座位では PrimerServer2 が保持する「3'非整合」オフターゲットを NCBI とともに棄却、別の1座位では PrimerServer2 側と一致しました。差はすべて Tm または 3'整合の閾値近傍にある単一の境界産物で、エラーではありません(§8b)。なお標本数は控えめで、NCBIはローカルFASTAでなく自前の *Arabidopsis* アセンブリを検索します。
- **継続的な回帰ベンチマーク。** 別の定期GitHub Actionsワークフローが合成のFASTA/BLASTデータベースを構築し、Primer3設計、BLASTアンプリコンペアリング、重複/オフターゲット分類、熱力学ゲート、多重ダイマーチェックを毎週（および手動実行時）検査します。

**NCBI Primer-BLAST** に対してはドロップイン等価を主張しません:NCBIはキュレーション済みで継続更新されるデータベース、ホスト型UX、非公開で長年成熟した特異性モデルで優位を保ちます。primerblast-oss は、重要なデータがローカル・未公開・複数リファレンスである、あるいはスクリプトで再現可能に実行する必要がある場合に、より強い選択肢です。

## 特異性の判定方法

各プライマーペア・各データベースについて:

1. `blastn -task blastn-short` が各プライマーのほぼ全長ヒットをすべて検出します。
2. ヒットが**プライミングサイト**になるのは、プライマーの**3'末端がアラインしており**、その**3'末端塩基が一致**し、3'ウィンドウ(`--three-prime-window`、既定5)内のミスマッチが `≤ --max-3prime-mismatch`(既定1)、プライマー全長のミスマッチ合計が `≤ --max-total-mismatch`(既定4)の場合のみです。アラインしていない5'側塩基はミスマッチとして数えます。
3. 各サブジェクト上で、プラス鎖のプライミングサイトは、産物サイズ窓(`--min-product`..`--max-product`)内の下流のマイナス鎖プライミングサイトすべてとペアリングされます。産物長は5'→5'で測定します(真のPCRアンプリコン長)。
4. 産物が**オンターゲット**なのは、両プライマーが完全アニール(ミスマッチ0)、F/Rの向き、設計サイズ(± `--size-tolerance`)のときです。それ以外はすべて**オフターゲット**です。ペアが**特異的**なのは、スクリーニングした全データベースでちょうど1つの産物(意図した産物)だけが予測されるときです。

ペアは、特異性・Tmバランス・GC・3'ダイマー強度でスコア化され A–D にランク付けされます。

`--specificity-profile ncbi` を使うと、ミスマッチ閾値を NCBI Primer-BLAST 風のストリンジェンシープロファイルに切り替えます:合計5ミスマッチまでを候補プライミングサイトとして残し、3'末端5 bp内のミスマッチを1つまで許容し、末端塩基のミスマッチを即棄却せずにカウントします。これは閾値挙動の互換プロファイルであって、NCBIの非公開アルゴリズムやデータベースそのものではありません。

## 必要環境

- Python ≥ 3.8(標準ライブラリのみ)
- `primer3_core`(Debian/Ubuntu: `apt install primer3`)
- BLAST+ の `blastn` / `makeblastdb`(`apt install ncbi-blast+`)
- ヌクレオチドBLASTデータベース(下記参照)

## インストール

```bash
pip install -e .              # `primerblast-oss` コマンドを提供
pip install -e '.[thermo]'    # + オプションの primer3-py(熱力学とダイマー)
# インストールせずに実行する場合:
python -m primerblast_oss --help
```

インストール後の `primerblast-oss <subcommand>` と `python -m primerblast_oss <subcommand>` は等価です。本READMEでは、インストールなしでも例が動くよう `python -m` 形式を使います。

## クイックスタート

```bash
# 1. ゲノムFASTAからBLASTデータベースを構築(初回のみ)
python -m primerblast_oss makedb genome.fa --out-db mydb

# 2. テンプレート上でプライマーを設計し、そのゲノムに対して検証
python -m primerblast_oss design \
  --template-fasta my_gene.fa --product-size 150-500 --db mydb

# 3. または、手持ちのペアを in-silico PCR するだけ
python -m primerblast_oss check \
  --forward GACAAGGAATCAGCGGCTCT --reverse GCAGCGTTTTGTAGTGGGTG --db mydb
```

ローカルのブラウザGUIでもこれらのPCRワークフローを利用できます。設定は [Web GUI(オプション)](#web-guiオプション) を参照してください。

## 使い方

primerblast-oss は **CLIツール**です。サブコマンド:**design**、**check**、**multiplex**、**multiplex-design**、**tile**、**sequence**、**assay**、**markers**、**makedb**。各サブコマンドの全オプションは `python -m primerblast_oss <subcommand> --help` で確認できます。

CLIは設計と特異性評価、PCR確認、マルチプレックスの互換性評価、マーカー設計などの
統合処理に対応します。通常BLASTとPrimer3単体はGUIで利用できます。

### `check` — PCR確認・結果保存

熱力学条件で除外した一致候補も、向きと不適合状態を残して表示します。
FASTA不足・計算ライブラリ不足・計算失敗による未評価と、不適合を区別します。
GUIには評価状態と除外した部位数も表示します。

CLIの`design`・`tile`で複数テンプレートを入力し`--format json`を指定すると、
`mode`と`templates`配列を持つ1つのJSONを出力します。1テンプレートの形式は従来通りです。

`check`では`--input-orientation auto`（2本までの逆相補候補）、`--show-sequence-forms`（テキストに
入力・逆順・相補・逆相補を表示）、`--products-fasta FILE`、`--gff3 FILE`が使えます。
入力そのものと変更候補を区別し、F/Rラベルが逆の場合も示します。既定は`as_supplied`で入力を保持します。
GUIの「逆相補候補の自動確認」はON/OFFを選べます。CLIで明示的にOFFにするには
`--no-auto-orientation`、または`--input-orientation as_supplied`を指定します。
OFFでも入力オリゴは両鎖検索し、指定した検索条件内でF/R・R/F・F/F・R/Rの産物を調べます。
ONだけが別オリゴへの逆相補変換候補を追加します。OFFでも照合用の変換配列は表示できます。
`--primers-fasta -`で標準入力、`--format tsv`で表出力にも対応します。
ファイル・ストリームはUTF-8です。PowerShellでは
`Get-Content -Raw pair.fa | primerblast-oss check --primers-fasta - --db mydb --format json`
と書けます。外部ツールがWSL内にある場合はCLIもWSL内で実行してください。

```bash
primerblast-oss check --primers-fasta pair.fa --db mydb \
  --input-orientation auto --genome-fasta genome.fa --gff3 genes.gff3 \
  --products-fasta products.fa --format json --out check.json
```

3′から5′の順で書かれたプライマーは、`check` で名前を指定します。
`--forward` の配列なら `--written-3to5 F`、`--reverse` なら `--written-3to5 R` です。
両方に指定できます。FASTA と `--primer` では各プライマーの名前を使います。
塩基を相補に変えずに文字の順番だけを逆にし、5′から3′にそろえて検索します。
逆相補の候補も調べるときは `--input-orientation auto` を併用します。
JSON の `written_3to5` に元の配列が残ります。
同じ向きの結合部位も表示します。産物を予測するのは、両端から内向きに伸長する場合です。

各DBに対応する索引付きFASTAを指定し、[`--cuda-realign`](docs/CUDA_REALIGN.md)
を加えると、BLAST+で見つけた候補にプライマー全長を当て直す処理をGPUで実行します。
GPUBLASTの`primer-fit`コマンドを使います。GPUでの処理に失敗した場合は検索を停止します。
多数のプライマーを検索するときは、`--cuda-realign --blast-processes 4 --num-threads 12`
と指定すると、最大4つのBLAST+プロセスが計12スレッドを分けて使い、検索を続けながら
候補を順次GPUに送ります。既定のBLAST+プロセス数は1です。

産物FASTAは参照＋鎖配列で、DB・結果グループ・産物ごとの識別子を付けます。オリゴのミスマッチや
5′テールは反映せず、取得できない産物があれば標準エラーとJSONに示します。抽出はFASTA保存を
指定したときだけ行います。GFF3だけの指定で配列抽出は行いません。
`--gff3`は最初のDB、他のDBには`--db-gff3 DB=GFF3`、対応FASTAには既存の`--db-genome DB=FASTA`を使います。
TSVは産物単位の表で、ゼロ産物の結果グループと検索状態は標準エラーに出します。
完全な結果グループ・一致候補・未確定状態はJSONに保存されます。既存の特異性・熱力学オプションも維持しています。

`multiplex` はプールされたプライマー間のプライマーダイマー互換性をチェックします(`primer3-py` が必要) — 全プライマー総当たりで、一緒に実行できるセットを選びます:

```bash
python -m primerblast_oss multiplex \
  --primer A_F=... --primer A_R=... --primer B_F=... --primer B_R=...
```

`multiplex-design` はさらに一歩進みます:複数のターゲット(複数レコードのテンプレートFASTA)を渡すと、各ターゲットの候補を設計し、**ターゲット毎に互いに互換な1ペア**を、どの2プライマーも懸念すべき交差ダイマーを作らないように選びます。NCBI Primer-BLAST は各アンプリコンを独立に設計するため、これはできません。

```bash
python -m primerblast_oss multiplex-design \
  --template-fasta targets.fa --db $DB --genome-fasta genome.fa \
  --product-size 80-300 --candidates-per-target 5 --require-specific
```

### `design` — 領域 + 産物サイズ → プライマーペア

```bash
python -m primerblast_oss design \
  --template-fasta my_gene.fa \
  --db /path/to/genome_db \
  --product-size 150-500 --format text
```

複数品種のゲノムを一度にスクリーニング(*すべて*で特異的):

```bash
python -m primerblast_oss design \
  --template "ACGT..." --template-id MyLocus \
  --db /data/blastdb/cultivarA --db /data/blastdb/cultivarB \
  --product-size 200-800 --format tsv
```

### `check` — プライマー配列 → 予測される全PCR産物(in-silico PCR)

プライマーを貼り付けます。向きは**拘束されません**(どのプライマーもフォワード/リバースとして働けます)。各産物はサイズと最近接産物までのサイズ差とともに列挙されるので、余分なバンドが分離可能かを判断できます。

```bash
python -m primerblast_oss check \
  --forward GCACTCTAGAGGTTCAAGGCC --reverse TGGTACGTGTGGTTCAGTTTCA \
  --db /path/to/genome_db
# または名前付きのプライマープール:
python -m primerblast_oss check \
  --primer F1=ACGT... --primer F2=TTGC... --primer R1=GGCA... \
  --db /path/to/genome_db --format json
```

### `tile` — 領域 + アンプリコン長 → 領域全体を覆う重複アンプリコン

Primer-BLAST はターゲット周辺に1つのアンプリコンを設計しますが、`tile` は代わりに領域全体を重複アンプリコンで走査します(例:遺伝子全体のシーケンス)。

```bash
python -m primerblast_oss tile \
  --template-fasta gene.fa \
  --amplicon-min 400 --amplicon-max 700 --overlap 60 \
  --db /path/to/genome_db
```

### `sequence` — Sanger / resequencing 用の重複アンプリコン

`sequence` は既存のタイリングエンジンを使うシーケンス向け入口です。
遺伝子、ゲノム区間、生配列、FASTAを入力し、**アンプリコン長**と
**隣接アンプリコンのoverlap**を指定できます。

```bash
python -m primerblast_oss sequence \
  --gene Psat.cameor.v2.1g00050 --gff3 genome.gff3 --genome genome.fa \
  --db $DB/cameor_v2 --amplicon-size 600-800 --overlap 120
```

ゲノム上のターゲットでは `--flank` を指定すると、coverage対象は遺伝子/
区間本体のまま、primerだけ外側にも置けます。coverage gapは明示的に報告
します。`--m13-tails` を付けると**発注用oligoだけ**にM13 universal tailを
付加し、ゲノム特異性はannealing部分だけで評価します。

```bash
python -m primerblast_oss sequence \
  --interval chr1:100000-104000 --genome genome.fa --db $DB/genome \
  --amplicon-size 500-700 --overlap 100 --m13-tails --format order
```

### `assay` — 遺伝子 / 区間 / SNP からの完全な育種アッセイ

**ローカルゲノム + GFF3/VCF** からターゲットを解決し、プライマーを設計し、**複数のリファレンスゲノム**にわたって特異性をチェックし、**プライマー下のSNP**を洗い出し、**アンプリコン保存性**をスコア化し、オプションの **CAPS/dCAPS** 酵素スキャンを実行し、実験者向けの**リスク(low/medium/high)**を割り当てます。出力は text、JSON、CSV、BED、オリゴの**発注表**、または自己完結型の **HTML** レポートです。

```bash
DB=/path/to/blastdb
# 遺伝子を3品種でスクリーニング、VCFとCDS特徴つき
python -m primerblast_oss assay \
  --gene Psat.cameor.v2.1g00050 --gene-feature cds --gff3 genome.gff3 \
  --genome genome.fa \
  --db $DB/cameor_v2 --db $DB/unpublished_cultivar --db $DB/ZW6 \
  --vcf variants.vcf --flank 100 --product-size 150-600 --format html --out report.html

# SNPをまたぐCAPS/dCAPSマーカー(alt対立遺伝子を指定)
# 実際の消化断片長で順位付けし、M/AA/AB/BBの予測ゲルも出力
python -m primerblast_oss assay --snp chr1:6385 --alt A \
  --genome genome.fa --db $DB/cameor_v2 --flank 250 \
  --ladder auto --gel-percent auto --virtual-gel marker.svg --format text

# 100 bp ladder + 2% agaroseを明示
python -m primerblast_oss assay --snp chr1:6385 --alt A \
  --genome genome.fa --db $DB/cameor_v2 \
  --ladder 100bp --gel-percent 2.0 --format json
```

CAPS/dCAPSでは、**配列レベルの特異性**と**ゲル上の判別可能性**を
別々に報告します。そのため副増幅があって `specific_all_db=false` でも、
各データベースでその副増幅バンドをAA/AB/BBの全レーンに重ねた後も
3遺伝子型を明確に識別できれば
`marker_verdict=gel_scorable_with_separated_offtargets` として候補に残します。
複数リファレンスの副増幅は混ぜず、データベースごとに評価します。

また、診断断片が短すぎる・長すぎる場合も**自動失格にはしません**。
選択したラダー範囲や推奨アガロース濃度の範囲外なら警告と減点を付けますが、
遺伝子型のバンドパターンが十分識別できる候補は残します。実験者側で
ラダーやゲル濃度を変えて使える設計です。

### 同じSNPからAS-PCR / ARMSも設計

`assay --snp ... --alt ...` を使うと、CAPS/dCAPSと並行して
**アレル特異的PCR**候補も作ります。ref/alt特異primerはSNPを**3'末端**に
置き、さらに3'末端から**-2 / -3位置の意図的mismatch**候補を列挙します。
意図アレルと非意図アレルで末端3/5塩基のmismatch数がどれだけ変わるかを
明示して順位付けします。

同じ親primer pairから**tetra-primer ARMS-PCR**も作れます。外側2本の
control ampliconと、ref/alt用の内側allele-specific primerによる2種類の
バンドを設計し、AA / AB / BBの予測バンドパターンがゲル上で分離できるか
まで評価します。

```bash
python -m primerblast_oss assay \
  --snp chr1:6385 --alt A \
  --genome genome.fa --db $DB/cameor_v2 \
  --aspcr-candidates-per-allele 4 \
  --aspcr-tetra-candidates 6 \
  --aspcr-pairs-to-screen 2 \
  --format json
```

上位のref-AS、alt-AS、tetra-ARMSセットは各BLAST DBに対してin-silico PCRを
やり直します。**allele discrimination**と**ゲノム全体のoff-target**は
別々の指標として出します。

従来の `conserved_refs` 等は標的外を含むサイズ一致を表します。新しいリスク評価は
全参照を分母に、座標と向きで一意に確認した標的の回収率
（`conservation.target_recovered_fraction`）を使います。未対応の参照も分母に含めます。

AS-PCR は反応別、tetra-ARMS は対照と AA・AB・BB の予測パターン全体で、
標的外産物を含めた識別性を評価します。分離可能な追加産物は配列上の特異性と
区別して報告します。設計参照は AA と仮定し、存在しないアレルのバンドは
対応座標からの予測です。標的未対応、探索不完全、熱力学評価や産物再構成が
未解決の場合は自動推奨を保留します。自動推奨には懸念のないプライマー構造評価も
必要です。[参照ごとの対応座標と遺伝子型の指定例](README.md#explicit-secondary-targets-python-api)を参照してください。

なお、3'末端mismatchだけで非意図アレルの伸長が完全に止まる保証はありません。
ARMSでは-2/-3付近の追加mismatchで選択性を高める設計が一般的ですが、
polymerase・annealing条件・mismatchの組合せに依存します。このスコアは
候補順位付け用であり、成功確率ではないためWetでの確認を前提にします。

### `markers` — QTL区間にわたる等間隔マーカー

```bash
python -m primerblast_oss markers --interval chr1:80000000-90000000 \
  --genome genome.fa --db $DB/cameor_v2 --n-markers 20 --format json
```

### `makedb` — データベース構築(`-parse_seqids` つき)

```bash
python -m primerblast_oss makedb genome.fa --out-db genome_db
```

## NCBI Primer-BLAST のよくある不満点への対処

以下は本ツールが設計上狙っている不満点です。カバレッジには差があり、一部は部分的です — [制限事項](#制限事項) を参照。

| # | よくある不満点 | primerblast-oss のアプローチ |
|---|---|---|
| 1 | バッチ/多数領域に弱い | BED/遺伝子リストにわたる `markers`・`assay`;CLI + ライブラリでスクリプト可能 |
| 2 | ローカル/独自アセンブリへの適合性が低い | すべてローカルFASTA + BLAST DBで動作;`makedb` ヘルパー |
| 3 | 複数リファレンス比較に弱い | `--db` を繰り返し指定可;リファレンス毎にアンプリコン**保存性**をスコア化 |
| 4 | 染色体全体の設計が不便 | `tile` + `markers` が領域/区間全体にプライマーを生成 |
| 5 | プライマーの鎖/向きが不明瞭 | 各結合サイトが鎖・5'/3'座標・伸長方向を報告 |
| 6 | 予期しない副産物が読みにくい | BLASTヒットをサイズ付きの**予測アンプリコンにペアリング** |
| 7 | F-F / R-R 産物が見えにくい | 明示的に列挙しASCIIマップ・表に表示 |
| 8 | 3'末端ミスマッチが見えない | ヒット毎に明示的な3'末端 **5 bp / 10 bp** ミスマッチ数 |
| 9 | パラログ/反復/重複 | ゲノム全体のペアリングが重複プライミングサイトを可視化(専用のリピートマスクなし;BLAST `-max_target_seqs` に律速) |
| 10 | CAPS/dCAPS 向けに作られていない | `caps` スキャン:2対立遺伝子を異なる形で消化する酵素、ゲル差 |
| 11 | GFF3 / VCF / QTL 連携が弱い | `--gene`/`--gff3`、`--vcf`、`--interval`、BED入力 |
| 12 | 空の結果が不透明 | Primer3 の explain 文字列を提示;ステージ毎の診断 |
| 13 | 再現性が弱い | プロベナンスマニフェストがツールバージョン・パラメータ・DBフィンガープリントを固定 |
| 14 | 実験者向けスコアが弱い | `risk` が全シグナルを理由つきで low/medium/high に集約 |
| 15 | 副産物が可視化されない | ASCIIオフターゲットマップ + ゲノムブラウザ用BEDトラック |

設計のヒントは [PrimerServer2](https://github.com/billzt/PrimerServer2)(鎖考慮のBLASTヒットペアリング、マルチスレッド `blastn`、座標入力)と NCBI Primer-BLAST から得ました。

## 制限事項

本ツールが*行わない*ことがわかるよう、正直にスコープを示します:

- **NCBI Primer-BLAST に対してはスポットチェックのみ。** これは独立実装です。公開Arabidopsisの1座位はNCBIと完全一致しました(同一のトップペア、同一の特異性判定 — `benchmarks/RESULTS.md` §8)が、それは単一座位であって系統的な検証ではありません。それ以外の場所の結果はもっともらしく内部チェック済みですが、NCBIの出力と一致する保証はありません。
- **熱力学評価はオプション**(`pip install primer3-py` が必要)。`--genome-fasta` を与えると(`assay` では自動)、各サイトに primer3 による二本鎖Tmと3'末端ΔGが付き、熱力学的に成立しないサイトはゲートで除外されます。無い場合、プライミングはBLASTアラインメントのミスマッチ/3'アンカー規則にフォールバックします。
- **オフターゲット探索は BLAST `-max_target_seqs`(既定5000)に律速。** 極端に反復的な領域では一部ヒットを取りこぼす可能性があり、専用のリピートマスクはありません。
- **dCAPS対応はベストエフォート**で、CAPS判定は酵素テーブル(約40の一般的酵素)に依存し、網羅的なREBASEセットではありません。
- **大規模処理の性能受入は未完了です。** §11の実ゲノム10プライマー比較では高速化・メモリ改善を示せませんでした。§12のPR #62パネルは検索結果の再利用・キャッシュを使う出力比較であり、通常実行の速度測定ではありません。広いスイープにはIO/CPUコストがかかります。
- **プライマーダイマー/ヘアピン解析には primer3-py が必要**(オプション)。あれば各ペアにヘアピン/セルフダイマー/交差ダイマーのスコアが付き、`multiplex` サブコマンドがプール全体をチェックします。無い場合はPrimer3の設計時制限のみが適用されます。

これらのいずれへの貢献も歓迎します。

### 主なオプション(design/check/tile 共通)

| オプション | 意味 | 既定値 |
|---|---|---|
| `--product-size` (design) | 1つ以上の範囲、例 `150-500,500-1000` | `70-1000` |
| `--amplicon-min/--amplicon-max/--overlap` (tile) | タイリングの形状 | 400/800/40 |
| `--opt-tm/--min-tm/--max-tm` | プライマーの融解温度窓 | 60/57/63 |
| `--specificity-profile` | ミスマッチプリセット:`local-strict` または `ncbi` | `local-strict` |
| `--max-total-mismatch` | オフターゲットがなおプライミングするのに許容するミスマッチ | 4 |
| `--max-3prime-mismatch` | 3'ウィンドウ内で許容するミスマッチ | 1 |
| `--three-prime-window` | 3'ウィンドウのサイズ | 5 |
| `--max-product` | 増幅可能とみなす最大のオフターゲットアンプリコン | 4000 |
| `--max-target-seqs` | BLASTヒット上限;反復的ゲノムでは上げる | 5000 |
| `--exhaustive` | より高いBLASTヒット上限を使う簡便モード | off |
| `--num-threads` | `blastn` のワーカースレッド数 | 4 |
| `--high-copy-hit-threshold` | リピート感受性の警告を出す生BLAST HSP数 | 10000 |
| `--gel-min-gap` | ゲルで2産物を分離するのに必要なサイズ差(bp) | 50 |
| `--no-3prime-terminal` | 3'末端塩基のミスマッチを許容 | off |
| `--genome-fasta` | design/check/tile で primer3-py の熱力学サイト評価を有効化 | off |
| `--min-anneal-tm` / `--max-3p-dg` | 熱力学的オフターゲットゲートの閾値 | 40 / -5 |
| `--dimer-dg-warn` / `--dimer-tm-warn` | assay/multiplex のプライマーダイマー/ヘアピン警告閾値 | -8 / 45 |
| `--format` | `text` \| `json` \| `tsv`(design のみ) | text |

### 判定とスコアリング

design/tile はペアを **A–D** にランク付けします:**A** = 全データベースで単一産物;**B** = 余分な産物はあるがすべてゲルで分離できるだけサイズが離れている;**C/D** = 意図したバンドと**共泳動**するオフターゲットが1つ以上。共泳動オフターゲットは重くペナルティされ、サイズで分離可能なものは軽微 — 実際の使われ方に合わせています。

## JSON出力(スクリプト向け)

`--format json` は、他ツール(やGUI)へパイプするための安定したスキーマを出力します。各オブジェクトは、消費側が再計算なしに必要とするものを保持します:

- **primer**: `forward`/`reverse`、`tm_f`/`tm_r`、`gc_f`/`gc_r`、`left_start`/`right_start`(0始まりのテンプレート位置)、`product_size`、`penalty`。
- **product**(design/check): `subject`、`start`、`end`、`size`、`orientation`(例 `F/R`、`R/R`)、`fwd_mismatch`+`rev_mismatch`、`nearest_gap`(最近接産物までのbp — ゲル分離性の陰影を駆動)。
- **pair verdict**: `rank`、`score`、`specific_all_db`、`gel_distinguishable`、`total_on_target`/`total_off_target`/`total_comigrating`、および `per_db` 内訳。
- **tile**: `index`、`covers` `[start,end]`、`gap_to_prev`(重複>0 / ギャップ<0)、加えて完全なペアオブジェクト — 領域上にアンプリコントラックを描くのに十分です。

## ライブラリAPI

```python
from primerblast_oss import run_pipeline, in_silico_pcr, design_tiling

# 設計 + 特異性
result = run_pipeline("MyLocus", template_seq, ["/data/db/genome"])
for pair in result.pairs:
    print(pair.forward, pair.reverse, pair.specificity["rank"])

# 任意のプライマーからの in-silico PCR
res = in_silico_pcr({"F": "ACGT...", "R": "TTGC..."}, "/data/db/genome")
for a in res["products"]:
    print(a.size, a.subject, a.orientation)

# 領域全体のタイリング
tiles = design_tiling("gene", template_seq, ["/data/db/genome"],
                      amplicon_min=400, amplicon_max=700, overlap=60)
```

## Web GUI(オプション)

**ローカルのブラウザGUI**はPCRワークフロー、通常BLAST、Primer3、参照ゲノムの準備を提供します。Webサーバーは標準ライブラリの `http.server` で構築しており、クラウドサービスやWebフレームワークへの依存はありません。`primer3_core`、`blastn`、BLASTデータベースがある同じマシン(例:WSL内)で実行してください:

```bash
python -m primerblast_oss.webapp             # http://127.0.0.1:8799 で配信、ブラウザを開く
python -m primerblast_oss.webapp --port 9000 --no-browser
```

design / in-silico PCR / tiling / assay / QTL markers / build DB のタブを提供し、`~/.codex/blast_databases`・`~/blast_databases`・`./databases` 配下のBLASTデータベースを自動検出し、各ジョブをバックグラウンドスレッドで実行し、TSV/CSV/BED/JSONのワンクリックダウンロードを提供します。ヘッダーで English / 日本語 を切り替え可能。ループバック(`127.0.0.1`)にのみバインドし、WSL2では既定のlocalhostフォワーディングでWindowsのブラウザから到達できます。ブラウザで開いた別サイトからの要求は拒否します。スクリプトから `/api/run/<mode>` にPOSTするときは `Content-Type: application/json` を付けてください。PCRの統合処理はCLIからも利用できます。通常BLAST・Primer3単体はGUI専用です。

目的から選べる開始画面、初心者／詳細モード、入力欄ごとの案内、狭い画面への対応を
日本語・英語で利用できます。小さなFASTA／テキストを配列欄に読み込むか、サーバー側の
ゲノム・GFF3パスを指定してください。任意の `DB=FASTA` 対応表で、DBごとに全長を確認できます。
別のアセンブリに設計ゲノムを自動で流用しません。配列読取り画面にはPCR領域のカバー率、
未カバー区間、任意のM13テール付き発注配列を表示します。アッセイ画面にはCAPS／dCAPSの
予測バンド・仮想ゲル、AS-PCR／tetra-ARMS用配列を表示し、解析の詳細を展開できます。
探索未完了は判定保留として扱います。表示されるものは計算上の候補で、Wet検証済みではありません。

GUIでリファレンスを先に選ぶと、FASTA・GFF3・検索DBのパスが埋まります。
同じ名前の索引付きFASTAとGFF3がDBの隣に一組だけある場合に自動登録し、
複数の注釈がある場合は推測しません。明示的な組合せはサーバー側の
`~/.codex/primerblast-oss/references.json`（または `PRIMERBLAST_REFERENCES` で指定したJSON）に登録できます:

```json
[{"name":"参照ゲノム名","genome":"/data/genome.fa","gff3":"/data/genes.gff3","database":"/data/blast/genome"}]
```

パスはサーバーから読める絶対パスを指定し、FASTAの `.fai` 索引を用意してください。
遺伝子IDは全角・半角、前後の空白、大文字・小文字、`gene:` 接頭辞を吸収し、
GFF3のID・Name・Alias・gene_id・locus_tagを検索します。曖昧な別名は候補IDを示して停止します。
バージョン番号や転写産物の接尾辞は、別の標的に変わりうるため自動削除しません。

遺伝子IDの数字入力補助は、選んだゲノムの注釈サンプルから形式を読み取ります。
ナズナの `AT［染色体］G［番号］` やエンドウのIDで、固定文字と先頭の0を補います。
混在した形式では推測せず直接入力を使います。JSON登録には、例えば
`"gene_id_format":{"prefix":"Psat.cameor.v2.","separator":"g","digits":5,"chromosomes":["1","2","3","4","5","6","7"]}`
を追加して形式を指定できます。`GET /api/references` の同じローカル情報を、将来のエージェント層でも利用できます。
未公開データ・ローカル設定・生レポートは公開リポジトリに追加しないでください。

## テスト


ユニットテストは純Pythonで、**外部ツールもデータも不要**です:

```bash
pip install -e ".[dev]"
pytest                                # またはファイルを直接実行:
python tests/test_specificity.py      # 特異性 / アンプリコンペアリング
python tests/test_integration.py      # 変異、保存性、リスク、CAPS
```

## ベンチマーク

最新の[レビュー結果](benchmarks/RESULTS.md#12-exact-locus-and-duplicate-evidence-repair-review-2026-10-02)では、独立に再実行した合成検証とDoTsが報告した実ゲノムパネルを分けています。[合成検証のJSON](benchmarks/results/2026-10-02-pr62-synthetic-review.json)には実行版・コミット・計時範囲を記録しています。実PCRの検証ではありません。

完全一致するプライマー座位は参照ゲノムで確認して位置を保持し、同じ結合情報は重複計上しません。異なるプライマー、3′末端、ギャップ付きアラインメントは区別して残します。[座位の同一性と件数の規約](docs/priming-site-identity.md)を参照してください。

`benchmarks/run_benchmark.py` は、`.fai` インデックス付きゲノムから実領域を抽出し、プライマーを設計し、特異性をスクリーニングします — タイミングとペア毎の予測産物数を報告します。`export PBO_DBDIR=/path/to/blastdb` で自分のデータに向けられます。エンドウゲノムでの実行(設計、複数品種、in-silico PCR、タイリング、完全アッセイ、CAPS)は [`benchmarks/RESULTS.md`](benchmarks/RESULTS.md) にまとめています。

`benchmarks/head_to_head_ps2.py` は [PrimerServer2](https://github.com/billzt/PrimerServer2) との自動一致ベンチマークです:ゲノム上のN個の窓それぞれでペアを設計し、条件を揃えて両ツールの予測アンプリコンを比較します([`benchmarks/RESULTS.md`](benchmarks/RESULTS.md) §9 参照)。

```bash
python benchmarks/head_to_head_ps2.py --genome tair10.fa --db tair10.fa \
  --primertool /path/to/primertool --n-loci 40 --out h2h.json
```

`benchmarks/continuous_benchmark.py` はCIフレンドリーな回帰ベンチマークです:小さな合成FASTA/BLASTデータベースを構築し、Primer3設計、BLASTアンプリコンペアリング、重複/オフターゲット分類、オプションの熱力学ゲート、多重ダイマーチェックを走らせます。

```bash
python benchmarks/continuous_benchmark.py --max-seconds 30
```

リリース判定には、より厳しい固定acceptance suiteを使えます。実際の
`primer3_core` と BLAST+ を使うPCRケースに加え、clean specificity、重複/F-F、
full-primer indel再アラインメント、不完全検索、CAPS切断、ゲルで分離できる
オフターゲットと共泳して判別不能なオフターゲットを固定検証します。
この成功は実装の受入条件であり、Wet検証を意味しません。

```bash
python benchmarks/release_acceptance.py --json-out release-acceptance.json
```

assayのprovenanceはpackage/API versionとは別に、specificity・gel・risk・
restrictionの科学モデル版とprovenance schema版を記録します。通常は巨大ゲノムを
毎回全読みしない軽量fingerprintを使い、保存用の実行では
`--strong-provenance` によりFASTA/GFF3/VCFとBLAST indexのfull SHA-256を取得できます。

## コントリビュート

貢献を歓迎します — [CONTRIBUTING.md](CONTRIBUTING.md) を参照。変更は [CHANGELOG.md](CHANGELOG.md) で追跡しています。

## 引用

研究で利用する場合は引用してください([CITATION.cff](CITATION.cff) 参照)。

## ライセンス

[MIT](LICENSE) © primerblast-oss contributors
