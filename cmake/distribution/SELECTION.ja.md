# 公開候補の作成と受入試験

[English](SELECTION.md)

ローカル評価には `candidate`、独立した配布版には `release` を使う。どちらもコミットを固定し、未提供理由を記録する。MATLAB はソースのみ（`"mex": {}, "stable": null`、confirmation なし）。配布版で final_audit.py を実行する前に Git の著者・コミッターの氏名とメールアドレスを環境変数で指定する。Release は配布内容の区分を示す。権利確認と公開承認は別に行い、照合票は HOLD を維持する。

## 対象環境と提供条件

対象構成と提供構成を区別する。C は対象ごとに、固定した同一ソース、共通ヘッダー、静的版と ZIP、依存関係、実行試験、権利確認の記録を照合して提供を判断する。未提供なら方式 III を案内する。ライブラリ本体・公開ヘッダー・導入手順・サンプル・テスト・ビルド支援・独自 MATLAB ソースを含め、旧生成物・非公開資料・MEX を除外する。開発ツリーの lib/ には受入済みの静的版と台帳を登録する。専用 ZIP と詳細な試験記録は本体 Git の外で保管する。

候補生成時には開発用の注意書きを実際の提供対象に置き換える。ソースのみの候補では方式 I・II の行とコマンドが除かれていることを日英で確認する。STALE の静的版の再生成は完成版の公開直前まで保留する。

## 1. ソースを固定する

公開版のビルドとテストはトップの README に従う。独立 master は開発履歴を含まないため、配布時の選択ファイルに記録した出所のコミット ID は手元で解決できない場合がある。派生版では開発用ツリーをコミットし、変更が残っていないことを確認する。その完全なコミット ID を新しい計画に固定し、配布物・検証記録・確認票をすべて作り直す。元の配布物を正確に再現するには、元の非公開開発リポジトリ、固定した入力、ビルド環境が必要になる。

リポジトリ直下で作業し、共通 include と src の整合を確認する。作業場 WORK、未作成の候補 OUT、未作成の報告先 REPORT、選択ファイル PLAN はすべて別々の外部パスにする。[選択ファイル](selection.json)は開発版では HEAD を使う試験用ひな型、配布版では生成時の固定記録。候補作成時は phase を candidate に変更する。確定時は source に git rev-parse HEAD の40桁を指定する。各環境でこの同じ版を使う。

- c は [対象一覧](targets.txt)から実際に提供する構成を選ぶ。例は `["macos/arm64/appleclang"]`。提供なしは空配列。
- development に限り mex は拡張子ごとの構成と API。例は `{"mexmaca64":["macos/arm64/appleclang/R2018a"]}`。提供なしは空オブジェクトで stable は null。
- MEX を生成する直前に [MathWorks](https://www.mathworks.com/products/new_products/latest_features.html) で最新安定版を確認し、日付・URL・版・Update を作業記録に残す。stable に R から始まるリリース名を記入する。ツールは手入力した版との一致を検査する。最新版の判定は担当者が行う。

未提供の C 構成には英語の reason と任意の日本語 reason_ja を記録します。省略時は両言語で reason を使います。公開後の実機試験は --deferred の state に POST_PUBLICATION を指定し、not_run のまま集計します。次の例では ALT_GMP と ALT_MPFR に交換用の互換共有ライブラリの絶対パスを設定します。

### MATLAB ソースと混入の検査

候補と引き渡し用の ZIP・clone では、MATLAB のコードを matlab/runtime.sha256 と cmake/distribution/matlab-sources.sha256 で照合する。後者は前者に含まれない .m、MATLAB 用 C ソース、ビルド手順とツールの一覧。生成する matlab/README.md は文書検査で確認する。変更時は出所と提供範囲を確認したファイルだけ、改行を LF にそろえた SHA-256、空白2つ、ルート相対パスの順で該当する一覧を更新する。検証専用データを追加しない。

名前、内容、C 版 ZIP の各ファイルを検査する。実行形式、SDK の特徴、認証情報らしい設定、個人の作業パスを検出したら、値をログに転記せずに元ファイルを確認する。検出できる形式は限定されるため、出所・契約の確認は別途行う。development での MEX 検証は公開用の判定に使わない。

### 公開版からソース専用の派生計画を作る

この版の新規 clone の直下で作業する。変更は先にコミットする。配布票と日英 test/README は保持する。既存の配布元 ID は引き継がない。外部に新しい WORK を用意し、PLAN と未作成の OUT はそれぞれ別の外部パスに設定する。次の例は方式 III 専用の新規 PLAN だけを作る。手順2を省略し、手順3の冒頭で候補を一度だけ生成する。

```sh
python3 -B - "$PLAN" <<'PYTHON'
import json, subprocess, sys
from pathlib import Path
targets = Path('cmake/distribution/targets.txt').read_text().splitlines()
reason = dict(status='excluded', tested=False, reason='Build from source using route III.',
              reason_ja='方式 III でソースからビルドします。')
plan = dict(phase='candidate', source=subprocess.check_output(
    ['git', 'rev-parse', 'HEAD'], text=True).strip(), c=[], mex={}, stable=None,
    omissions={t: reason for t in targets})
with open(sys.argv[1], 'x') as f:
    json.dump(plan, f)
PYTHON
```

## 2. 選択に必要な材料を揃える

[静的版の手順](README.ja.md)で、選択した C 構成だけを作る。検証用 MEX を作る development ではリンクに必要な構成も作る。例は Apple Clang の場合。依存物の版は実環境に合わせる。

```sh
rev=$(git rev-parse HEAD)
python3 -B cmake/distribution/release.py build "$WORK/c/macos/arm64" appleclang --revision "$rev" --target macos/arm64/appleclang --gmp 6.3.0 --mpfr 4.2.2 --cmake-arg=-GNinja --modified "$ALT_GMP" "$ALT_MPFR" --reports "$WORK/replacement-reports"
```

C の dependency_replacement と MEX の置換試験は生成した実体ごとに行い、専用の新規ディレクトリから SHA-256 別の JSON を WORK/replacement-reports に集める。既存ファイルとの相違は上書きせず再確認する。pack.py と package.py にも同じ --reports を渡す。C の未検証は未検証として記録し、証拠不足の MEX は候補から除外する。報告書は配布しない。

WORK/c/対象名 の kit、report.json、SHA256SUMS を保持する。MEX を作る場合は、まず必要な C 全構成を c に指定し mex を空、stable を null、phase を development とした仮の PLAN で次節の候補を別の場所に作る。その中で [MEX 生成手順](../../matlab/BUILD.ja.md)に沿い accept_gateway と package.py を実行する。WORK/mex に libis-matlab-リリース名-拡張子.zip と同名の .sha256 を置く。MEX を含める場合は検証用 PLAN の phase を development に保つ。最終候補では C だけを選ぶ。旧版や試作版の流用は禁止。

### C 静的版の確認票

開発時は `development`、評価時は `candidate` を使います。C 静的版を含む `release` の生成前に、管理者はビルド報告、交換試験、許諾文、対象ファイルを個別に確認し、非公開の JSON 確認票を `WORK/static-review.json` に置きます。ソースのみの配布版では不要です。

`source` は固定した40桁のコミット ID です。`targets` のキーは選択した各対象名で、値には3種類の SHA-256 を記録します。`binary` は静的ライブラリ、`kit` は変換前の検証用 ZIP から計算します。`license` は同梱の許諾文を cmake/legal.sha256 と照合し、BUILD.json の license_manifest_sha256 と一致した値を使います。`scope` は `C static only`、`decision` は確認完了時だけ `reviewed`、`publication` は `HOLD` とします。入力が変わったら再確認し、別の版の確認票を流用しないでください。公開には別途承認が必要です。

確認済み C 専用 ZIP の BUILD.json の verification に status、samples、client、regression、dependency_replacement を収録します。詳細ログは管理者が保管します。

## 3. 配布内容と実行結果を照合する

### 3.1 候補を生成し監査する

OUT と REPORT は未作成のパスを使う。各コマンドは個別に実行し、生成に失敗したら中止する。監査で一致したらソース専用は 3.2、静的版ありは 3.3 に進む。

```sh
python3 -B cmake/distribution/candidate.py "$OUT" --plan "$PLAN" --work "$WORK"
python3 -B test/package/final_audit.py --candidate "$OUT" --plan "$PLAN" --work "$WORK"
```

内容一致時の監査終了値は 2（HOLD）、不一致は 1。生成された README と実物の提供範囲を確認する。未提供分は README に理由とソースからの導入方法を明記し、掲載文を変更する場合は生成元を更新して再検査する。不足・破損を意図的な未提供扱いにしない。

### 3.2 ソース専用候補を試験する

この環境で方式 III を試す。3.3 は省略する。他の環境が未実施の場合は終了値 2 になり得る。3.5 に従い report.json を確認する。

```sh
python3 -B test/package/acceptance.py "$OUT" --plan "$PLAN" --work "$WORK" --out "$REPORT" --target source --cmake-arg=-GNinja
```

### 3.3 提供された静的版を試験する

PLAN の c に含まれる構成だけを指定する。

```sh
python3 -B test/package/acceptance.py "$OUT" --plan "$PLAN" --work "$WORK" --out "$REPORT" --target macos/arm64/appleclang --cmake-arg=-GNinja
```

macOS arm64 では、AppleClang は appleclang と /usr/bin/clang、GCC は gcc と gcc-16、LLVM は llvm と LLVM 版 clang の絶対パスを指定する。直接リンクでヘッダーやライブラリを検出できない場合は、各インストール先を指定する。以下は Homebrew の GCC の例。ほかの環境では各 ROOT を実際の接頭辞に置き換える。Universal 2 では両 CPU に対応した専用の依存先を使う。

```sh
GMP_ROOT=$(brew --prefix gmp)
MPFR_ROOT=$(brew --prefix mpfr)
python3 -B test/package/acceptance.py "$OUT" --plan "$PLAN" --work "$WORK" --out "$REPORT-gcc" --target macos/arm64/gcc --cmake-arg=-GNinja "--cmake-arg=-DCMAKE_C_COMPILER=$(command -v gcc-16)" "--cmake-arg=-DGMP_ROOT=$GMP_ROOT" "--cmake-arg=-DMPFR_ROOT=$MPFR_ROOT"
```

低速な仮想環境では `acceptance.py` に `--trial-timeout 7200` などを指定できる。各試験の制限時間は既定1800秒、指定範囲は1〜14400秒。時間切れは合格に含めない。

### 3.4 MATLAB ソースを試験する

各環境で報告先を変える。MATLAB ソース版では --target を省き、確認した安定版 RELEASE、確認記録 CONFIRMATION、実行ファイル MATLAB、未使用の報告先 MATLAB_REPORT を指定する。以下は Apple Silicon の例。--mex は専用 ZIP を持つ開発版に限る。

```sh
python3 -B test/package/acceptance.py "$OUT" --plan "$PLAN" --work "$WORK" --out "$MATLAB_REPORT" --build-confirmed "$RELEASE" --confirmation "$CONFIRMATION" --extension mexmaca64 --matlab "$MATLAB" --selected-only --cmake-arg=-GNinja
```

### 3.5 結果の統合と終了値の判定

acceptance.py の終了値は全件合格で0、失敗で1、未実施ありで2。名前を指定した C 構成または利用者生成 MEX の個別試験では --selected-only を追加すると、指定した ZIP と clone の全項目が合格し他の失敗もない場合に0を返す。report.json は必ず保存し、統合時にはこのオプションを外して technical と failed を確認する。公開判定は HOLD のまま。

3.2 では --selected-only を付けない。REPORT/report.json で実測した構成の zip と clone の両方について C:source: と README:source: の各検査が passed、方式 III が passed、failed が空であることを確認する。終了値 2 だけでは個別の合格を判定できない。

集計時は --target を外し、各報告の `--merge "$REPORT/report.json"` を列挙する。元のログも必要。各ログの INVENTORY、取得方法と実測した対象環境を照合する。旧形式の結果は再試験する。同一候補の重複しない結果だけを集計する。終了値は全対象合格 0、未実施あり 2、失敗 1。技術試験合格後も利用条件の確認と公開承認は別途必要。

開発中は `python3 -B test/package/selection_matrix.py` で提供範囲の組合せを検査する。模擬ファイルの配置試験は実機試験の代用にはならない。

## 4. 状態・未提供理由・生成記録

- phase は development（開発）、candidate（評価）、release（配布版）のいずれか。生成と検証はローカルで完結し、公開先へ送信しない。
- omissions は未提供の C 対象名または MEX 拡張子をキーにした辞書。例は `{"mexw64":{"reason":"検証環境なし","tested":false,"status":"untested"}}`。candidate では status を unbuilt（未生成）、pending（検証中）、hold（提供保留）、untested（検査未実施）、failed（検査失敗）、excluded（配布対象外）から選ぶ。failed は tested=true、未生成・未検査は false。development の未記入分は理由未記録と表示する。candidate は全件必須。一部 API だけ未提供なら mexmaca64/macos/arm64/appleclang/R2017b のように拡張子・対象・API で指定する。理由を変えるときは PLAN を直して再生成する。
- MEX がある場合は confirmation に release、checked_at（UTC、YYYY-MM-DDTHH:MM:SSZ）、url（本書の MathWorks リンクまたは https://www.mathworks.com/help/matlab/release-notes.html）、update（Initial または Update 番号）を記録する。これは作成者の確認記録であり、ツールは最新版をネットで自動判定しない。各 accept_gateway が出力する acceptance.json を、仮候補から WORK/evidence/ 以下へ matlab/bin/ からの階層を維持してコピーする。版、クラス、MEX、コンパイラ、生成日時、GMP、MPFR の記録は最終候補の matlab/ACCEPTANCE.json を確認する。
- --mex は専用 ZIP と master 直接利用を別々に試験する。生成直前の確認を済ませた担当者だけが、別の --out で --confirmation 確認記録.json --build-confirmed 確認した版 --extension mexmaca64 --matlab 実行ファイル などを指定する。開発用 MEX では PLAN の confirmation を別ファイルに保存する。ソース配布では PLAN に追加せず、同じ4項目を独立した JSON に記録して --confirmation に渡す。ソースから生成し、新規セッションで再利用する。未実施なら C_complete が true でも総合判定は incomplete のまま。これはバイナリ非提供を禁止する条件ではない。

## 5. ローカルの反映予定を確認する

```sh
python3 -B cmake/distribution/compare.py "$OUT" --plan "$PLAN" --work "$WORK" --revision master
```

ADD、UPDATE、REMOVE は候補を採用した場合の変更予定。差分があれば終了値は非ゼロ。履歴を保持した別のローカル作業ツリーで変更予定を確認し、配布ファイルだけを反映してコミットする。開発中の作業ツリーに上書きしない。ソースのコミットは PLAN で固定する。上の --revision を配布コミットの40桁に替え、--receipt 外部の新規ファイル名 を加える。全ファイル一致時だけ照合票が生成される。利用者は展開後の最初に master.py check --receipt 照合票 を実行する。ローカル ZIP のハッシュは GitHub が生成する ZIP そのもののハッシュではない。公開承認後に取得した ZIP と clone の各ファイルを同じ照合票と照合する。

## 6. 受け渡し試験と判定

配布用 Git には検査済みの候補だけを登録する。開発履歴を含む作業用リポジトリを公開しない。照合票の発行、handoff.py の準備・受領時は完全なローカル Git が必要。全ローカル参照から到達する各版のファイルを Git の生データで調べる。削除済みの旧 MEX や export-ignore で隠れたファイルも対象。浅い clone や置換参照を使わない。非公開の契約メモ・認証情報をコミットメッセージやタグにも記載しない。

照合票は schema 1 を使用する。古い票は compare.py で再生成する。対象の配布コミットがローカル master にある状態で次を実行する。対象が静的版なしなら source を指定する。ローカル ZIP とローカル clone を別々に検査し、公開先への接続は行わない。

```sh
python3 -B cmake/distribution/handoff.py rehearse "$RECEIPT" macos/arm64/appleclang "$NEW_REPORT" --cmake-arg=-GNinja
```

### 受入結果の読み方

`report.json` は ZIP と clone を別々に集計します。C と README は10環境、MATLAB ソースは4拡張子が対象です。未提供の C 環境は方式 III（`source:対象名`）を試験します。

- `supplied_tests` は提供したバイナリの試験だけを集計し、提供なしは `not_applicable` です。 方式 III の失敗は環境特定前でも全体の失敗に含め、提供分からは除きます。
- `C_complete` は方式 III を含む全 C・README 試験の合格を示します。`technical` は MATLAB を含む全体の判定です。失敗があれば `failed`、失敗がなく未実施が残れば `incomplete` です。
- 未提供理由は `omissions`、未実施は `unexecuted`、失敗は `failed`、公開後の実機試験は `post_publication` を確認します。

同じ候補の試験票を `--merge` で統合する際に、任意で `--release-scope FILE` を指定します。非公開の JSON に試験票の `inventory` と、全試験キーを重複なく分けた3配列 `required`（必須、提供バイナリをすべて含む）、`post_publication`（公開後）、`blocked`（実機待ち等）を記録します。範囲指定時の `--deferred` は後二者の未実施キーに対応する分類だけを受け付けます。

`release_scope_tests` は必須分の判定です。`release_scope_` に続く `required`、`passed`、`failed`、`unexecuted` は各件数です。必須分が合格でも全体が未完了なら集計の終了コードは 2 です。技術判定とは別に権利確認と公開承認が必要です。

部分試験では未分類を許容します。公開前の集計では正規の範囲票と全キーを照合し、全未実施項目の分類と空欄でない理由を確認してください。

## 7. 展開した候補の合格条件

開発者用の受入試験には Git が必要。候補生成時に依存先の説明を lib/README.md と matlab/README.md の dependencies と instructions の区間から取り込む。説明はその区間で更新し、テンプレートには複製しない。生成後に文書検査を実行し、DELIVERY.json に全配布ファイル（台帳自身を除く）の一覧と SHA-256 を記録する。追加のファイルや変更があれば元の入力から候補を作り直す。外部の照合票は台帳自体も含む。

acceptance.py は ZIP 展開物から一時ローカル Git を作って clone し、内容と初期診断を確認し、指定された利用試験を両方の取得先で実行する。--previous-prefix に旧版の方式 II 導入先を指定すると、一時コピーで新版への交換と再リンク、旧版への復旧を試す。指定なしでは同一版の再導入として記録する。実際の配布コミットのリハーサルには前節の handoff.py を使う。自前 MEX 試験は --cmake-arg=-GNinja や --cmake-arg="-DGMP_ROOT=/path/依存 先/gmp" を make に渡せる。両取得先の内容を別の場所に複製し、配布済みの C 静的版と MEX を除いてビルドする。元のソースから不足分を補わない。集計では同じ候補のログと必須結果を再照合する。remote は公開承認後に別途検証する。

## 配布前の照合

生成した候補で `master.py check --files` を実行し、対象ごとの単体・一覧・ZIP と README の提供表を照合する。MATLAB の入力は matlab-inputs.txt で利用者用と開発者用に分け、両方の照合表と比較する。ユーザー側で必要な診断、依存関係検査、テストと用例を残す。開発者用の梱包ツールを含めても、生成した MEX や SDK は含めない。ライセンス・出所の確認を別途完了するまで公開を保留する。

生成した README と選択した C 構成、MATLAB の両台帳を照合する。ビルドツール・試験・用例を残し、既製 MEX とベンダー SDK を除外する。公開には別途承認が必要。

## 非公開の最終予行演習

固定版の candidate で次を実行する。LOCAL は開発ツリー・候補の外にある未使用の非公開フォルダとする。WORK は候補生成時と同じものを指定する。

    python3 -B cmake/distribution/final_audit.py "$OUT" "$WORK" "$LOCAL"
    python3 -B cmake/distribution/final_audit.py "$OUT" "$WORK" "$LOCAL" --verify

repository は独立した1コミットの Git。clone と libis-master.zip の内容を照合し、receipt.json は同梱しない。再検査時も原本と生成記録を保持する。判定は常に HOLD。契約・提供範囲の確認と公開承認は別途必要。

受入集計では任意で --deferred FILE を指定できる。集計後の未実施キーを指定する JSON の例は
`{"zip|MATLAB:source:mexa64":{"state":"BLOCKED","reason":"MATLAB 未導入"}}`。
最終集計で各キーに理由を付けます。分類を追加しても元の `not_run` と未実施数は維持されます。

|state|理由|
|---|---|
|BLOCKED|実機などの条件が整わず実行できない|
|NOT_APPLICABLE|適用対象外|
|EXCLUDED|今回の検証対象から除外|
|POST_PUBLICATION|公開後に実施予定（例：Windows・Linux の実機試験）|

### 静的キットのビルドパス

release.py build はコンパイル時に一時領域のパスを相対化し、生成した静的ライブラリにその絶対パスが残っていないことを確認する。MSVC では /experimental:deterministic と /pathmap、Clang・GCC では -ffile-prefix-map を使用する。梱包検査が失敗したら、ビルドログと report.json を確認し、修正後は新しい作業先に生成する。

## 受入済み C 静的版の登録

1. ソース確定コミット A の候補を上記の手順で試験する。対象ごとに ZIP・clone の C と README の4項目を確認する。別構成の未実施項目は合格に算入しない。
2. 開発用 checkout で次のコマンドを実行する。WORK は候補生成時の全キットと生成記録を含む作業領域、REPORT は対象の report.json と受入ログを含むディレクトリ。複数対象を一括登録する場合は --add を繰り返す。

```sh
python3 -B cmake/distribution/register_static.py --work WORK --add TARGET REPORT
python3 -B cmake/distribution/register_static.py
python3 -B cmake/distribution/master.py verify
```

3. lib/TARGET の単体、lib/MASTER.json（生成元、C 入力・ヘッダー・単体・試験ログの SHA-256、ビルド試験終了時刻 tested_at、登録時刻 registered_at）、lib/TESTS.json（合格記録）、lib/SHA256SUMS を一緒にコミット B に保存する。登録処理は Git のステージやコミットを変更しない。 同期範囲外の作業ツリーと一時領域を使う。変更ファイルだけを置換し、反映後の検査が済むまで .libis-static-previous を保持する。中断時は並行処理を止め、両方のツリーを保全する。退避版があれば別の作業ツリーで全体を復元し、上記の検査2件を実行する。ロックだけが残った場合は直前の検証済みコミットと lib/ を比較する。復旧確認後に限り残った .libis-static-lock を解除する。
4. 入力変更後は STALE の対象を再生成して再試験する。文書だけの更新では失効しない。破損時に台帳だけを作り直さない。
5. 登録後の配布予行では次のコマンドを使う。PLAN の source は A に固定する。元の検査済みキットをテンプレートにして、本体 Git で管理する単体から ZIP を再生成し、受入時の SHA-256 と一致することを確認する。候補全体の監査・公開判断は別途必要。

```sh
python3 -B cmake/distribution/candidate.py OUT --plan PLAN --work WORK --registered
```
