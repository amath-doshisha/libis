# libis 動作確認

[English](README.md)

ソースの点検と対象 OS 上での実行を分けて記録します。POST_PUBLICATION は公開後の試験を未実施件数に残します。

[受入判定](../cmake/distribution/SELECTION.ja.md)では、提供バイナリ、公開前の必須試験、全環境を別々に集計します。未実施と失敗を区別し、公開の承認は別途確認します。

方式 III の失敗は全体判定に残ります。部分試験後の公開前集計では必須試験の入れ替わりと未実施理由の欠落を確認します。

リポジトリ直下から専用ビルドディレクトリを使う。GMP、MPFR、CMake と C11 コンパイラが必要。Python 3 が見つかると MATLAB の静的検査も登録される。

```sh
cmake -S . -B build/tests -DBUILD_TESTING=ON -DLIBIS_BUILD_PROGRAMS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/tests --config Release --parallel
ctest --test-dir build/tests -C Release --output-on-failure
ctest --test-dir build/tests -C Release -L numerical --output-on-failure
```

`matlab_setup_mock` は MATLAB を起動せずに復旧処理を検査する。Windows では一時ファイルのアクセス権を確認するため PowerShell を繰り返し起動する。試験全体の制限は30分、異常終了を模擬する子プロセスは各120秒。ほかの環境ではそれぞれ30秒、10秒とする。

## 試験の選択

|場所|CTest ラベル|確認する内容|
|---|---|---|
|unit/|unit|mt19937_sequence（単一シードと配列初期化の乱数列）、行列の列間隔と余白、対数の底、文字列分割、エラー処理、hash_compat（11関数の旧版出力と libis_pjw_hash 衝突時の記号検索）|
|numerical/|numerical|MPFR の参照値、区間包含、LU 分解、有理数演算、ヤコビ行列、重複固有値|
|regression/|regression、diagnostic、numerical|C の回帰試験 18 本。test_strings は分割した各成分と NULL の位置も検査|
|integration/|integration、api、cli|配布 API、保存形式、入出力障害、部分解放、CLI 実行|
|api/|api、integration、package、別途実行|compat.c による API 互換性、Clang による公開宣言の照合。手順は [API ガイド](../docs/guides/api.ja.md)|
|package/|package、integration|mt19937_notice（原著作権表示・再配布3条件・免責文と欠落時の拒否）、インストール先のライブラリを使った外部プログラムのビルドと実行|
|matlab/|matlab、static|クラスからの呼び出しと MEX 登録の静的照合。MEX ビルドでは MATLAB 実行試験も登録|
|docs/|docs、static、integration|同梱ガイドのリンク、Doxygen の生成先と日英の言語選択|
|../samples/|samples、numerical、matlab|C の7例と MEX 有効時の配布先 MATLAB 用例|
|plot/|対象外|semilogy.par は Grace 用の作図設定（横軸は線形、縦軸は対数）。合否判定には使用しない|

複数のラベルを持つ試験がある。例題のうち出力表示が主体のものは、終了状態と診断メッセージによる動作確認に限られる。独立した数値検査は numerical の試験と下記の比較で行う。新しい試験では、Release でも有効な終了コードと数値条件で判定する。

## 回帰比較

`python3 cmake/collect.py build/tests` で30条件の標準出力、標準エラー、終了値と4精度36項目の参照結果をカレントディレクトリの results/ に生成する。複数構成の生成器では実行ファイルのディレクトリを build/tests/Release に変更する。過去の結果を残す場合は別の作業ディレクトリで実行する。固有ベクトルの符号や丸めで出力が異なる場合は、固有対数と残差も確認する。

- test_array の既定形状は未対応。終了値1と診断を確認する。スカラー積の正常系は array_scalar で検査する。
- test_cnewton の既定例は近似値を検査する。存在証明は成立せず、--require-proof では終了値3を期待する。多項式の newton_polynomial では証明の成功が必要。
- 旧 Make の `make -C test` は [環境別の静的ライブラリ](../lib/README.ja.md#legacy-make)と `include/` を使い、回帰用の18本を作る。`make -C test check` は CMake と CTest でライブラリから再構築する。

## MATLAB

R2018a API のローカル版作成後、同じ MATLAB の実行ファイルを指定します。3セッションで別フォルダへのコピー、パス維持、上書き拒否、移動後の計算、サンプル欠落の検出を確認します。一時的な startup.m で自動設定と解除も確認します。成功時は LOCAL_INSTALL_OK と STARTUP_REMOVAL_OK が表示されます。

```sh
python3 -B test/package/matlab_install.py /absolute/path/to/matlab
```

`python3 test/matlab/check_dispatch.py` で直接呼ばれる登録名、固定引数とハンドラを検査する。動的な varargin や実際の演算は MATLAB で検査する。次の手順を両 API で、別々のビルド先を使って実行する。

```sh
cmake -S . -B build/mex-R2018a -DLIBIS_BUILD_MEX=ON -DLIBIS_MEX_API=R2018a -DBUILD_TESTING=ON
cmake --build build/mex-R2018a --target multi_mex --config Release
ctest --test-dir build/mex-R2018a -C Release -L matlab --output-on-failure
```

`matlab_layout` は一時インストールし、MEX と用例の存在、配布する .m ファイル一覧と原本のハッシュを検査する。`matlab_installed` はこの配置だけを使う別セッションで basic を実行する。MATLAB の起動ができない場合も `ctest --test-dir build/mex-R2018a -C Release -R "^matlab_layout$" -V` で配置を検査できる。

R2017b では上記の R2018a をすべて R2017b に変更する。これらは MATLAB の複素数 API の指定。matlab_gateway は MATLAB 本体と利用可能なライセンスを必要とする。行列演算、固有対、特殊値、引数・出力数の拒否、異常後の再計算とサンプルを確認する。

## インストール後の動作確認

CMake 3.21 以降で次の手順を使う。静的版は shared を ninja に置き換える。

```sh
cmake --preset shared
cmake --build --preset shared
ctest --preset shared -L package -V
```

- `package/install.cmake.in` はビルド先の package-test 以下に一時インストールし、インストール先の share/libis/samples を別の CMake プロジェクトとして構成し find_package を使う。開発用の API 検査のみ test/package/probes.cmake から追加する。数値例7件、公開関数のリンク、互換 API の計9件を実行する。クロスビルドや絶対パスのインストール先では登録しない。
- `package/pkgconfig.cmake` は libis.pc、pkg-config、GMP と MPFR のメタデータが揃うと10件目を追加する。実際に選択した libis.pc の場所と全公開関数のリンクを確認する。
- Windows 共有版では Python 3 と llvm-readobj があると dll_exports も登録する。クロスビルド後はホスト側で `python3 -B test/api/check_dll.py path/to/libis.dll` を実行できる。公開名の欠落、重複、余分な公開を検出する。

## 文書の確認

Python 3 があれば `python3 -B test/docs/check.py` で同梱ガイドのリンク、AI 用マニュアルの公開関数名、試験名、関数追跡例、日英のコード一致を確認できる。関数追跡例は宣言・定義・試験の呼び出しと CMake の登録を照合する。

`docs_ai_example` は Python 3 があり、`installed_package` と同じインストール条件を満たすと登録される。ビルド先の guide-test 以下に別途インストールし、日英で一致した C と CMake の掲載例を取り出してビルド・実行する。最小例は終了値と本文の期待出力を照合し、連立方程式の例は別ビルドで残差判定の終了値を確認する。プリセット、インストール先、型別の関数対応表、試験登録条件も文書検査で照合する。シェルのコードブロックは自動実行しない。

CMake 構成時に Doxygen と make も見つかると `ctest --test-dir build/tests -L docs --output-on-failure` に生成試験が加わる。一時コピーで `make docs` を実行し、日英の利用ガイド、公開関数一覧、HTML 内のローカル参照、C 用例7本と原本の一致、言語選択ページと公開・未提供の関数一覧の一致を確認する。外部サイトの応答や個別の関数説明の正しさは検査対象外。

生成前に Doxygen の版を記録する。1.18.0 はコメント解析中に異常終了（SIGBUS）する場合があるため、過去の生成に成功していても使用を停止する。修正を含む [上流の開発版 26e90877](https://github.com/doxygen/doxygen/commit/26e908779f448574c6b8918aff21a40565a89a57) などを使う。この開発版は 1.19.0 と表示される。版番号だけでは開発版のコミットを特定できない。

リポジトリ直下で実行ファイルの絶対パスを指定する。直接生成、一時コピーでの検証、CMake の構成のうち必要なコマンドを選ぶ。一時コピーでの検証では、日英いずれかの警告ログに診断が記録された場合も失敗とする。

```sh
doxygen_bin=/absolute/path/to/doxygen
make docs DOXYGEN="$doxygen_bin"
python3 -B test/docs/check.py --doxygen "$doxygen_bin"
cmake -S . -B build/tests -DLIBIS_DOXYGEN="$doxygen_bin"
```

`manual_contracts` は Doxygen がなくても実行できる。3ビット精度での上下方向の丸め、既定精度を変えた後の既存変数、連立方程式の列間隔、入力の保存とゼロピボット位置を確認する。

## 同一環境の保存結果と比較する

OS、アーキテクチャ、コンパイラに対応する保存結果を選ぶ。新しい作業ディレクトリで
`python /path/to/libis/cmake/collect.py /path/to/executables` を実行する。
Visual Studio の場合は実行ファイルがある Release 等のディレクトリを指定する。
続いて `python /path/to/libis/test/regression_compare.py /path/to/baseline results` で
30例の終了値・標準出力・標準エラーと36個の参照値を照合する。
改行と test_func のアドレス表記を正規化する。旧基準の test_bigint で 0 乗の直後にある 1 乗の見出しだけを b^0 から b^1 に補正する。数値は変更しない。差があれば非ゼロで終了する。
固有ベクトルの符号などによる出力差は collect.py の残差判定と併せて確認する。

## 追加の数値判定

- test_rmulti は 128 ビット精度で 1 + 2⁻ⁱ の有効ビット数と、i = 128 での偶数丸めを検査する。test_func、test_fvec、test_gb は終了時に関数オブジェクトの生成数と解放数が一致することも確認する。
- bigint_arithmetic は負の分母、約分、四則演算、0 乗・1 乗・負の累乗、逆数、同じ変数への書き戻しを整数の分子・分母で判定する。
- jacobian は F(x,y) = (x² + 3y, xy − y²) の (2,−1) での値と解析的に求めた偏微分を照合する。列間隔を 3 とし、余白への書き込みも検出する。
- deig_repeated は test_deig -t4 -n 5 を実行する。重複固有値があるため全数を要求せず、得られた各組の残差を確認する。 5次の場合は零ベクトルを拒否し、2組が得られたときはグラム行列式で一次独立性を検査する。最大残差は 1e-12 未満とする。 この5次の固定試験では少なくとも1組を要求する。

- interval_operations.c は実区間と複素区間の中点比較、混合型の両端、比較モード、中点の二進指数、実部と虚部の整数化・桁調整を検査する。
- complex_qr.c は複素 QR 法の固有値と重複度、Schur 形、Frobenius ノルム、入力と列の余白の保持を 53・128・256 ビットで検査する。
- interval_bounds.c は MPFR の方向丸めを有理数 1/3 と比較する。区間除算の零端点、整数の単一点指数、非単一点指数の未対応も検査する。区間包含と Krawczyk 法の背景は Moore, Kearfott, Cloud, *Introduction to Interval Analysis* を参照。
- lu.c の後退誤差と eigenpairs.c の正規化残差は無限大ノルムを使う。重複固有値では既知の基底を libis_deig_sort に渡し、並べ替え後の射影行列を比較する。超平面制約法 libis_dhpeig は収束した実固有対の個数 k を返す。重複固有値がある場合は全数を保証しない。diag(2,2,5) と diag(5,2,2) では 0 ≤ k ≤ 3 を認め、先頭 k 組だけについて固有ベクトルが非零であることと正規化残差を検査する。誤差の解釈は Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed. を参照。
- newton.py は三角関数系と多項式系の残差を別に再計算する。両者が許容値内でも、前者では証明不成立、後者では成功を期待する。

## MATLAB ゲートウェイの構成

本体 Git に MEX・検証用 ZIP は含めない。旧版の試験は対応する ZIP を別の空ディレクトリに展開し、その中のファイルだけを使う。展開した MEX は `addpath('test/matlab'); test_multi_binaries` で現行 MATLAB 版と CPU に対応する全構成を検査する。三角関数・双曲線関数と逆関数は 53・128・256 ビットで比較し、区間入力の拒否も確認する。

変更後は `python3 test/matlab/check_dispatch.py` で `multi_mex.c` の引用符付き include を再帰的に調べる。`matlab/c/` の全Cファイルに到達できることを確認する。
旧版 d02db586 まで存在した未接続の18ファイルを削除した。直接組み込んでいた場合は対応する `@multi` メソッドと現行 MEX の配列変換処理へ移行する。

## 旧ファイルの扱い

- 旧実験の matlab/untitled.m（256ビットの行列の文字列化）と matlab/untitled2.m（倍精度と1024ビットの固有値の作図）は現行版には含まれません。作業領域と図を消去するため、旧版のコピーを自動試験や導入対象に含めません。

## 配布候補の一括検査

リポジトリ直下で `python3 test/package/verify_kit.py lib /path/to/trusted/SHA256SUMS` を実行する。第2引数は作成時に独立して保管した一覧を使う。単体・ZIP の全ハッシュ、内部のファイルとハッシュ、梱包版、対象の重複、配布一覧とガイドの参照先を検査する。TESTS.json があれば対象構成、ハッシュ、版、合格記録、試験件数も照合する。記録自体の真正性は別途確認する。実行環境ごとの[導入試験](../cmake/distribution/README.ja.md)は別に行う。

### MT19937 の告知文を確認する

ビルド時に生成した告知文と、検査する ZIP を指定する。C 版の例を示す。検証用 MATLAB ZIP がある場合はそのパスも末尾に指定する。旧版 ZIP では MT19937 の告知だけを確認し、他の依存物や動作の合否は判定しない。

```sh
python3 -B test/package/mt_notice_check.py build/tests/THIRD-PARTY.txt lib/dist/*.zip
```

### GMP・MPFR の告知と配布物

CTest の lgpl_package は GNU 原文の照合、欠落・改変、静的版への依存実装の混入、MEX の直接参照の判定を検査する。新しい C・MATLAB ZIP は以下で追加検証できる。旧版には原文がないため対象外。

```sh
python3 -B test/package/lgpl_check.py build/tests/THIRD-PARTY.txt /path/to/new-kit.zip
```

### MATLAB の配布物

matlab_kit_contents は MATLAB がない環境でも動作する。許可リスト外の SDK・ライブラリ・ソース、MEX 差替え、配布保留の解除等を模擬する。新形式の実物は `python3 -B test/matlab/check_distribution.py 対象.zip` で検査する。適用契約とバイナリの由来は別途確認する。

### ライセンス文書の照合

`license_documents` は本体の許諾状況と第三者告知を区別し、8文書の欠落・改変を検査する。インストール先の文書フォルダや新形式の ZIP を追加で指定できる。

```sh
python3 -B test/package/legal_docs.py build/tests/THIRD-PARTY.txt /path/to/share/doc/libis /path/to/new-kit.zip
```

### 日英の利用・再配布ガイド

`docs_license_guides` は README、日英ガイド、ZIP 用の導入手順にある許諾状況と参照先を確認する。`docs_generate` は Doxygen 生成後に、両言語の利用ガイドと AI ガイドから配布条件へ移動できること、オフライン用の参照資料9件が原本と一致することを確認する。

`license_delivery` は生成告知を含む12文書について、欠落と内容変更を CMake と C 版梱包の両方が拒否することを確認する。`matlab_kit_contents` は文書の差し替えと旧告知の通常梱包も検査する。

### ライセンスの一括検査

CTest の `license_audit` はソースとホストの依存版を検査し、`license_audit_regression` は改変、混入、検査漏れを再現する。次の例では、信頼できるローカルビルドの診断プログラム、導入先、検証用 ZIP、外部配布用の作業ディレクトリを指定する。LLVM の llvm-nm と llvm-readobj を PATH に置く。複数の導入先や ZIP は各オプションを繰り返して指定する。

```sh
python3 -B test/package/license_audit.py --complete \
  --probe build/license_versions --install /path/to/prefix \
  --c-zip /path/to/c.zip --matlab-zip /path/to/matlab.zip \
  --staging /path/to/empty-release-directory
```

|項目|確認する内容|
|---|---|
|LIC-01〜04|本体の MIT 許諾全文、第三者原文、MT19937 の表示、GeneralHashFunctions の取得記録と MIT 許諾文|
|LIC-05|ホストのヘッダーと実行時の版の一致。ZIP は GMP・MPFR の記録値と形式のみ|
|LIC-06|静的 libis の外部依存、MEX の動的参照と定義シンボル。判別不能は保留|
|LIC-07|GPL・LGPL 原文と提供物一覧。差し替え、対応ソース提供、再リンクの実証は別途必要|
|LIC-08〜10|導入先、C ZIP、MATLAB ZIP の順に12文書と照合表を確認|
|LIC-11|C の梱包内容を再構成して比較。MATLAB は許可リストと保存済み MEX に照合し SDK 等の混入を検出|
|LIC-12|外部配布保留中は専用の作業ディレクトリを空に保つ。未検証品や検証用 ZIP は改名しても拒否|

`FAIL` は終了値1。未指定の検査は `NOT_RUN` と表示し、`--complete` では終了値1とする。`PASS` は指定した資料に対する検査の成功を示す。全環境の網羅、MEX の実行、権利者・契約上の確認、配布許可は含まない。検証用 ZIP は作業ディレクトリの外に置く。

### 引用情報の検査

`citation_metadata` は [CITATION.cff](../CITATION.cff) の承認対象の項目と YAML の書式を固定し、README のタイトル・引用案内・リポジトリとの一致を検査する。ライセンスを変更するときや版を確定して追加するときはテストの期待値も更新する。書式の変更時にはリポジトリ直下で `cffconvert --validate` と `cffconvert -f bibtex` を実行し、スキーマと引用出力を確認する。

### 全配布対象の最終監査

以下は旧版の再現専用。保存時の全ファイルを揃えた隔離ツリーで実行する。現在の候補は [選択方式](../cmake/distribution/SELECTION.ja.md)で検査する。上記のライセンス検査と同じ環境に加え、保存時のコミットを含むローカルの Git 履歴を使用する。

```sh
python3 -B test/package/final_audit.py --probe build/license_versions \
  --install /path/to/static-prefix --install /path/to/shared-prefix \
  --staging /path/to/empty-release-directory
```

対象は現在保存している C 版10構成、R2026b の MEX 18本と両者の ZIP。構成変更時は対象表と回帰試験を見直す。保存時のハッシュ・試験記録との一致、現行版との相違、Git 管理下の検証専用品、各 ZIP の12文書を調べ、LIC-01〜12 を実行する。旧版のハッシュ一致は現行版の試験合格を意味しない。検証専用品は保存対象に含め、公開対象からは除外する。

不一致時は終了値1、照合に成功しても外部配布保留中は終了値2。監査はファイルを再生成せず、公開操作も行わない。CTest の `final_audit_regression` は対象の過不足、検証専用品の混入、文書の欠落・変更、MEX と記録の不一致を模擬する。実際の配布物の判定には上記コマンドを別途実行する。

### 著作権表示

`copyright_notices` は COPY-01〜10 として権利者・年、独自コード、第三者表示と適用範囲、公開ヘッダー、MATLAB のヘルプ位置、日英文書、配布文書の照合、重複・改変を検査する。独自部分の表示はプロジェクト全体の開発期間を表す。第三者の原文を一括置換しない。MATLAB の表示はヘルプと混ざらないよう末尾に空行を挟んで置く。独自コードには SPDX-License-Identifier: MIT を記載する。

### MIT License

`mit_license` は MIT-T01〜15 を実行する。標準文と著作権者、条項削除と照合値の同時改変、SPDX 表示、第三者部分の維持、日英文書、引用情報、公開ヘッダー、MATLAB ヘルプの位置、導入先と C・MATLAB ZIP の模擬検査、旧告知の隔離、未検証品の混入を確認する。原文は LICENSE に置き、改行を LF に正規化した SHA-256 を cmake/distribution/license_bundle.py で独立に照合する。実際の配布物は別途最終監査を行う。

[依存先の交換試験](package/DEPENDENCIES.ja.md)
