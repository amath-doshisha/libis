# 静的版の梱包と受け渡し検査

[English](README.md)

新しい候補は [提供範囲の選択と受入試験](SELECTION.ja.md) から開始する。

C 静的版の `reviewed` は個別確認済みを示す。検証用 ZIP は外部配布保留。 [告知](../../NOTICE.ja.md)を確認する。以下の梱包処理はローカル専用。ネットワーク送信や公開処理は行わない。

[GMP・MPFR の利用条件](../licenses/README.ja.md)と GNU 原文2件をインストール先から収録する。旧 ZIP に原文がない場合は新しいソースから再構築する。梱包処理は依存物の同梱宣言とアーカイブ内の定義シンボルを検査する。利用者が作成した実行ファイルのリンク方式は別途確認する。

## 完成版の公開直前に行う受入試験

以下はローカル検証用で、送信は行わない。開発中は必要な試験だけを実施する。

1. C と MATLAB の確定コミットを記録する。共通ヘッダーを照合し、旧ファイルを混ぜず、同じ版から提供する C 静的版を生成する。MEX は利用者が生成し、開発時の検証用 MEX は別途非公開で管理する。保存先は新しい作業領域にする。
2. C の各提供先で下記の build を実行し、単体・ZIP・結果の対象、版、ハッシュ、用例7件・クライアント2件・回帰14件を照合する。提供範囲別の検査は下表に従う。
3. MEX は [生成・検証手順](../../matlab/README.ja.md)に従い、対象環境の MATLAB で生成物と展開後の両方を検査する。C の合格を MEX の実行結果に転記しない。
4. README の提供表、未提供時の手順、同梱物、ライセンス文書を確認し、候補をコミットする。下記の prepare と receive で ZIP と clone の両方を試す。提供しない対象には方式 III または MATLAB のソースビルドを案内する。
5. 版・対象・ログ・未確認事項を記録する。旧キット、preview、検査に失敗した成果物は提供しない。公開が別途承認された後は、実際の取得物で受取試験を繰り返す。

|C の提供範囲|開発者が実行する検査|
|---|---|
|全構成|下記の全対象手順。対象一覧から行を削って検査を通さない。|
|一部|提供する単体・ZIP だけを含む lib/ に、同じ集合の PACKAGES.md、SHA256SUMS、TESTS.json を用意する。`python3 -B cmake/distribution/master.py inventory --available macos/arm64/appleclang` の例を実際の提供対象すべてに置き換え、空白区切りで列挙する。verify と summary.py は宣言した全件を要求する。未提供先は routes.py source を実行する。|
|なし|C の単体、ZIP、旧台帳を除いた候補で `master.py verify --source-only` を使う。inventory と全件集計は行わず、prepare に --source-only を追加し、receive の対象に source を指定する。|

ローカルの回帰試験は `python3 -B test/package/provision.py`。Ninja と依存先を用意する。全対象集合の判定と方式 III、README の自作プログラムを検証する。同一版から作成した一構成の build 出力先（report.json と kit/ の親）を引数に指定すると、方式 I〜III、集計、一部欠落の拒否も確認する。

## 単一構成のビルドから切り戻しまで

Git、Python 3.9 以上、CMake 3.21 以上、C コンパイラ、GMP・MPFR 開発環境、LLVM の llvm-readobj と llvm-nm を用意する。以下は Ninja を使う Apple Silicon の例。LLVM のツールを PATH に通す。依存先の版は診断出力と照合される。実際に使う版を指定する。

```sh
store="$PWD/build/releases"
rev=$(git rev-parse HEAD)
name="apple-$rev"
CC=/usr/bin/clang python3 cmake/distribution/release.py build "$store" "$name" \
  --revision "$rev" --target macos/arm64/appleclang --gmp 6.3.0 --mpfr 4.2.2 --cmake-arg=-GNinja
python3 cmake/distribution/release.py select "$store" "$name"
cat "$store/CURRENT"
```

- Windows でファイルのロックが続く場合は `build` に `--keep-work PATH` を指定する。キット外の新規非公開ディレクトリに成功・失敗を問わず中間ファイルが残る。配布対象から除き、ロック解除後に削除する。
- build は指定コミットを一時展開して Release 静的版を作り、梱包、ハッシュ照合、空の場所への展開、7用例、診断・自作例、数値回帰まで実行する。追加の CMake 引数は `--cmake-arg=-DGMP_ROOT=...` のように繰り返す。対象とコンパイラの組み合わせは作成者が選ぶ。クロスビルドの実行結果は別途記録する。
- 名前を再利用しない。各版の kit/、SHA256SUMS、report.json を一緒に保管する。失敗時はログを確認し、別名でやり直す。select は合格記録とハッシュを照合して CURRENT だけを更新する。利用する ZIP は `"$store/$(cat "$store/CURRENT")/kit/dist/"` から選ぶ。以前の名前で select を再実行すると戻せる。既存の利用者は別のビルドフォルダで再リンクする。
- 全構成の更新時は下記の梱包手順を使い、各 ZIP の展開先を prefix として日英ガイドの試験を行う。さらに `cmake -S "$prefix/regression" -B regression -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release`、`cmake --build regression --config Release`、`ctest --test-dir regression -C Release --no-tests=error --output-on-failure` を実行する。ガイドと同じツールチェーンを指定する。各構成の版、ハッシュ、環境、合否、未実施範囲は TESTS.json に残す。旧版を取り出すときは旧コミットから lib/ 一式とその版の検査ツールを別フォルダに復元する。

## 梱包

Git、Python 3.9 以上を使い、リポジトリ直下から実行する。指定する版にはこのディレクトリと必要なソースがコミットされていること。ソース版と梱包版の両方を含む履歴が必要。

```sh
rev=$(git rev-parse HEAD)
out="$PWD/build/candidate-$rev"
python3 cmake/distribution/pack.py --revision "$rev" --inputs lib/dist --output "$out"
(cd "$out" && shasum -a 256 -c SHA256SUMS)
```

- [対象一覧](targets.txt)の全構成が既定。部分検査は末尾に `--targets macos/arm64/appleclang` などを付ける。未登録・重複・不足は停止する。出力先は新規に限る。入力 ZIP は信頼済みのものを使い、先に lib/ で外部ハッシュも照合する。
- 再ビルド時は入力ディレクトリの対象名ごとに Release 静的版を cmake --install する。例は stage/macos/arm64/appleclang。各直下に BUILD.json を置き、--inputs stage を指定する。既存 ZIP の BUILD.json を書式例とし、source（ビルドした Git 完全 ID）、target、compiler、configuration（Release static）、GMP、MPFR、archive（lib/libis.a または lib/libis.lib）、sha256（単体）、verification（実測範囲）、bundled_dependencies（空配列）を実際の成果物から記録する。古い合否を引き継がない。
- 梱包処理はコンパイルしない。C 実装・ヘッダー・ソース一覧・公開シンボル一覧の差があれば入力を再構築する。ビルドオプションや ABI の変更も作成者が確認する。指定版から依存先検査・用例・日英ガイドを取得し、package_revision に記録する。バイナリの作成版は source に残る。
- 出力は単体、dist/、SHA256SUMS、PACKAGES.md。各 ZIP の内部ハッシュも照合する。全構成の試験後、一覧とハッシュを一組で更新する。部分出力で全体を置換しない。旧版はロールバック用に保存する。

## 承認後の取得試験

本体と依存物の利用・再配布条件が決まり、公開について明示の指示があった場合に限り実施する。以下は公開後の検査手順で、配布許可を意味しない。

1. 公開先と独立した作業環境で、一覧と対象 ZIP を空のフォルダに取得する。リリース ID、取得日時、取得先、対象 OS と ABI を記録する。HTTP エラーや HTML の代替応答は失敗とする。
2. 公開前に保管した信頼できる SHA256SUMS と取得した一覧を照合する。ZIP の SHA-256 を該当行と照合し、不一致なら展開せず公開担当者に連絡する。同じ配布先のハッシュだけで真正性を判断しない。
3. 空の専用 prefix に展開する。内部 SHA256SUMS、BUILD.json の source・package_revision・target、告知とガイドの存在を確認する。リポジトリや旧版の探索先を除外する。
4. [日本語](INSTALL.ja.md) の手順で、用例7件、診断・別プロジェクトの2件、数値回帰14件、出力、リンク先を照合する。旧版からの切替と復帰も試す。実機、仮想化、クロスリンクを区別して終了値とログを残す。失敗した組は配布確認済みにしない。

## master 全体の検査

**以下のツールは push もダウンロードも行わない。** Python 3.9 以上で変更のない作業ツリーを使う。作成者には全履歴が必要。

1. 以下は全構成を提供する場合の手順。src/ の変更を確定し全対象を再構築する。共通ヘッダーを make headers と make check-headers で確認する。単体、ZIP、TESTS.json を揃えてから作成者だけが `python3 -B cmake/distribution/master.py inventory` で lib/MASTER.json を再作成し、変更内容を確認してコミットする。利用者は一覧を再作成しない。
2. 取得直後、CMake を実行する前に `python3 -B cmake/distribution/master.py verify` と `python3 -B test/package/master_checks.py` を実行する。ヘッダーが置換される前に照合する。後者は一時コピーで異常系を試験する。
3. [全対象](targets.txt)の各環境で次を実行する。各構成の作業先はリポジトリ外の新規ディレクトリとする。対象・コンパイラ・依存先を揃える。I を実行し、III を構築して一時コピーを移動後、II と III を実行する。routes.json とログを保存する。Linux の --cross では run-I、run-II、run-III を出力し、対象機での実行を別に記録する。

```sh
CC=/usr/bin/clang python3 -B cmake/distribution/routes.py macos/arm64/appleclang ../apple-test --cmake-arg=-GNinja
```

Windows では対応する開発シェルで --cmake-arg=-DCMAKE_C_COMPILER=cl などを指定し、MSVC 系は vcpkg のツールチェーンと x64-windows を指定する。Universal は両アーキテクチャの依存先と `'--cmake-arg=-DCMAKE_OSX_ARCHITECTURES=arm64;x86_64'` を指定する。[利用手順](MASTER.ja.md)も参照。

### 公開前と受取後

配布コミットは master の HEAD。静的版と梱包版は BUILD.json の source と package_revision。prepare はブランチ、作業ツリー、libis リモートの送信先、追跡ファイル、非公開フォルダ、ソース差分、全構成を検査する。生成された receipt.json を独立して保持し、全ファイル名を目視確認する。ローカル ZIP と新規 clone を使ったリハーサル例を示す。

```sh
python3 -B cmake/distribution/handoff.py prepare ../review
git -c core.autocrlf=false clone --no-local --single-branch --branch master . ../review/clone
CC=/usr/bin/clang python3 -B cmake/distribution/handoff.py receive ../review/receipt.json ../review/libis-master.zip ../review/clone macos/arm64/appleclang ../review/results --local --cmake-arg=-GNinja
```

公開承認後だけ、[master](https://github.com/amath-doshisha/libis/tree/master) の Download ZIP と [README の clone](../../README.ja.md) を別の場所で新規取得し、信頼できる検査用チェックアウトから receive に実際のパスを渡す。**--local を外す。** 取得先・取得時刻・コミット・検査ログを保管する。master が更新された場合は異なる版を混ぜない。実行前に取得元と信頼済みの記録を確認する。

配布コミットと全追跡ファイルを記録した receipt.json を独立保管する。承認後に限り公開 ZIP と master の新しいクローンを取得し、信頼できる作業先から --local なしで receive を実行する。クローンの版と取得元、両方の内容を記録と照合し、各方式を試験する。ZIP 自体は手元の git archive と異なる場合がある。

## 全構成の完了判定

prepare と receive の合格は、全構成での導入完了を意味しない。各対象で上記 routes.py を実行し、新しい作業先の routes.json を集める。既製ライブラリを用いない方式 III だけの試験は `python3 -B cmake/distribution/routes.py source ../source-test --cmake-arg=-GNinja`。これは全構成の集計に含めない。

対象に対応する環境で構築し、クロスビルドでは実行ログを別途保存する。Linux ゲストの x86_64.log または aarch64.log には CPU に続けてゲストのアーキテクチャを記し、I・II・III ごとに以下を記録する。ハッシュはゲストで計算し、両方の終了コードと計算出力の完全一致を確認後にマーカーを書く。ログだけでは出所を証明できない。

```sh
echo "CPU $(uname -m)"
for route in I II III; do
  diag=$(sha256sum "diag-$route") || exit 1
  run=$(sha256sum "run-$route") || exit 1
  ./"diag-$route" || exit 1
  echo "DIAG $route ${diag%% *}"
  output=$(./"run-$route") || exit 1
  test "$output" = 'difference = 1' || exit 1
  echo "PASS $route ${run%% *} $output"
done
```

```sh
python3 -B cmake/distribution/summary.py ../results/*/routes.json --executions ../guest --output ../all-targets.json
```

最新の lib/MASTER.json、lib/TESTS.json、全単体、全対象の I〜III が一致した場合だけ成功する。既存の集計は上書きしない。対象不足時は配布準備未完了。全構成が合格しても公開は保留。[ワークフロー](../../.github/workflows/master-routes.yml)の対象は代表環境と異常系に限られる。全構成の試験と公開承認は別途必要。

以前の版からの更新・復帰試験は、信頼できる履歴を持つクリーンな macOS arm64 作業先で以下を実行する。専用の一時フォルダだけを使用する。II は旧配置と現行のコピー操作、III は新規ビルドを使う。異なる単体を確認し、新版を削除して旧版で再構築し、利用者のソースが残ることを確認する。

```sh
CC=/usr/bin/clang GMP_ROOT="$(brew --prefix gmp)" MPFR_ROOT="$(brew --prefix mpfr)" python3 -B test/package/upgrade.py macos/arm64/appleclang c7ebeef1
```

## ライセンス文書の照合

cmake/legal.sha256 は LICENSE、日英の NOTICE と THIRD-PARTY、生成した THIRD-PARTY.txt と licenses/ の6件の計12件を管理する。SHA-256 は CRLF を LF に変換した内容で計算する。承認した文書を編集したときだけ、該当する行を原本から更新する。THIRD-PARTY.txt は CMake 構成時に生成される。照合失敗を回避する目的で導入先や ZIP から照合表を作り直さない。

CMake は構成時とインストール開始前に照合する。配布候補は空の場所に導入し、変更後は再構成する。C 版の梱包では対象コミットの12件が導入先と一致することが必要。BUILD.json の license_manifest_sha256 は照合表の識別値、redistribution の hold は公開保留を表す。旧 ZIP を入力して不一致になったら、新しいソースから再構築する。旧バイナリの告知文だけを更新しない。

## GMP・MPFR 交換試験の記録

C 版は BUILD.json の直下、MATLAB 版は binaries の各要素にある GMP、MPFR の版文字列を維持する。
直下の dependency_policy は LGPL-3.0、同梱なし、動的リンクという方針を示す。
実際の確認結果は各バイナリの dependency_details で読む。

- C の scope は linked_client。linkage が external の静的 libis を使って試験したクライアントだけが対象となる。別の実行ファイルや MEX に結果を転用しない。
- MEX の scope は mex。直接参照を確認したライブラリは dynamic、直接参照がない場合は unknown と記録する。
- replaceability_verified は通常、GMP のみ変更、MPFR のみ変更、両方変更の4試験がそろい、ロード先と数値の照合に合格した場合に限り true になる。evidence には対象、試験実行ファイル、報告書、通常版と変更版の SHA-256、実ロード版と参照方式を記録する。

C 版の dependency_replacement を実行すると、ビルド先の replacement-reports に
アーカイブの SHA-256 を名前にした JSON ができる。MEX は test/matlab/macos_replacement.py
または test/matlab/native_replacement.py に `--reports <専用ディレクトリ>` を指定する。
試験ごとに新しいディレクトリを使用し、パスを含む報告書はローカルで保管する。

pack.py、release.py build、matlab/tools/package.py に `--reports <専用ディレクトリ>` を渡す。
自分で実行した試験など、出所を確認した報告書だけを入力する。ハッシュ照合は作成者の認証を行わない。
単体の静的 libis やローカル検証用 MEX で対象と一致する報告書がない場合、再梱包時も false となる。対応する報告書が不完全または矛盾する場合はエラーになる。
交換試験だけでは hold を解除しない。正式版の C 静的版では生成元、対象、ZIP、バイナリ、許諾文の照合を別に行う。

## 配布候補の依存関係検査

通常の MEX 梱包には `--reports <work>/replacement-reports` を指定する。
candidate.py は phase が candidate のとき、同じ作業先の replacement-reports を参照し、
ZIP の実ファイル、内訳、ライセンス原文、直接参照、実ロード版、交換試験結果と SHA-256 を再照合する。
報告書は候補 ZIP の外で保管し、試験元が確認できるものだけを使う。通常の梱包が失敗した場合、
既存の ZIP は更新されない。以前の ZIP を今回の合格品として使用しない。

依存先の実装を含まない libis.a・libis.lib 単体は、クライアントの交換試験が未実施でも選択できる。
実施済みと記録した場合は、その報告書も同じディレクトリに用意する。
C 版の結果を MEX に転用しない。検証専用の出力は候補から除外する。
この判定に合格しても外部公開の保留は解除されない。
