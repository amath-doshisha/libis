# MEX の生成と受入試験

[English](BUILD.md)

[候補の準備](../cmake/distribution/SELECTION.ja.md)を済ませる。仮候補のルートから作業する。

以下は非公開の評価用です。一般利用者への配布はソースのみです。既製 MEX を配布候補に含めません。

新規・変更した .m ファイルは出所と配布範囲を確認してから、改行を LF にそろえた SHA-256 と相対パスをリポジトリの matlab/runtime.sha256 に記録する。梱包には llvm-nm も使用する。

## 再生成（リポジトリから）

旧版の静的ライブラリと現行ヘッダーを組み合わせない。通常のソースビルドは `addpath('matlab'); make('R2018a',stable)`。保存済み静的版を使う場合は、対象 MATLAB と互換性のある C コンパイラを `mex -setup C` で選び、次の例のように実行する。

```matlab
addpath('matlab/tools')
g = '/opt/homebrew/opt/gmp';
m = '/opt/homebrew/opt/mpfr';
build_gateway('macos/arm64/appleclang','R2018a', ...
    {fullfile(m,'include'),fullfile(g,'include')}, ...
    fullfile(m,'lib','libmpfr.dylib'),fullfile(g,'lib','libgmp.dylib'),stable)
```

最後の stable は確認した安定版名。既存の出力を上書きせず、新しい作業先で生成する。第1引数は lib/ からの相対パス。依存物は同一 ABI のヘッダー、MPFR、GMP の順に指定する。Windows のインポートライブラリを使う場合は対応 DLL も実行環境に必要。作成先は `matlab/bin/<MATLAB版>/<mexext>/<構成>/<API>/`。macOS の専用依存物の準備手順は lib/README.md にある。

GMP・MPFR は GNU LGPL 第3版で利用する。上例は macOS arm64 で交換可能な共有版を優先する設定。梱包には llvm-readobj が必要。BUILD.json の direct_dependencies は直接参照のみを示し、空の場合は静的リンク、間接参照、未使用の区別がつかない。片方でも確認できない場合は通常の梱包を中止する。手元の検証に限り --local-only を指定すると出力先の local/ に分離する。静的リンク済みの旧版もこの対象。配布前に licenses/README.md の手順と MathWorks の条件を確認する。

ビルド後は上記試験に合格した構成のみを残す。macOS は test/matlab/macos_replacement.py、Windows・Linux は test/matlab/native_replacement.py に `--reports <work>/replacement-reports` を付けて交換試験を行う。リポジトリ直下で次を実行し、matlab/dist/ に生成した ZIP の展開先でも同じ試験を行う。

```sh
python3 -B matlab/tools/package.py <release> <mexext> --reports <work>/replacement-reports
```

通常の梱包には対象 MEX ごとの交換試験報告書が必要。報告書がない場合は `--local-only` で検証用に分離する。検証専用 ZIP とプレビューは配布候補に含めない。

旧 C 版 f1191057 の CPL 告知を保持した MEX は、動的リンクを確認できても --local-only が必要。BUILD.json の legacy_cpl_notice が true の場合、THIRD-PARTY.txt は旧版の告知を示す。license_manifest_sha256 は現行の文書照合表を識別する。旧告知は別途、保存済みの旧版ハッシュと照合する。

## 公開直前の生成と受入試験（開発者用）

実行用の試験は `test/matlab/` に置き、`matlab/runtime.sha256` に登録します。開発専用の試験は `test/setup/` に置き、`cmake/distribution/matlab-sources.sha256` に登録します。両方には登録しません。

新しい MATLAB セッションで libis を有効化せず、ソース直下から次の検索パス試験を実行します。試験は一時フォルダと模擬関数を使い、MEX を生成しません。

```matlab
addpath(fullfile(pwd,'test','setup'))
test_activation_paths
```

合格条件は、設定ファイル欠落で `libis:missingSetup`、別版との競合で `libis:shadow`、有効化後の模擬検査失敗で `libis:testDoctor` が発生し、検索パスと有効化情報が復元されることです。想定外の例外は再送出し、期待したエラーが発生しない場合も試験を失敗とします。

1. 生成直前に MathWorks の正式リリース情報を確認し、最新安定版の名前を記録する。プレリリースを使わない。過去の R2026b や API 名を選定根拠にしない。
2. 同じ確定コミットから生成した C 版を使い、リポジトリ直下の `python3 -B cmake/distribution/master.py verify` で対象を確認する。古い MEX を置かない。MATLAB の新しいセッションで `mex -setup C` を実行し、`addpath('matlab/tools')` 後に `accept_gateway(stable,target,api,includes,mpfr,gmp)` を呼ぶ。stable は公式情報で確認したリリース名（先頭 R を含む）を手入力し、残りは上記 build_gateway と同じ引数を使う。対象・API ごとにログを保存する。
3. 保存版の診断、回帰4件、用例2件の成功を確認後、上記 package.py で新しい ZIP を作る。展開前に独立して保存した SHA-256 と照合する。入力は信頼できる候補に限る。
4. リポジトリ直下で `python3 -B test/package/matlab_user.py "$ZIP" --stable "$STABLE" --matlab "$MATLAB"` を実行する。ZIP、STABLE、MATLAB はそれぞれ候補のパス、確認したリリース名、実行ファイルの絶対パス。展開後に別の作業場所で自作計算、全 MEX の試験、再起動を確認する。生成日、実際の MATLAB 版・更新番号、CPU、ハッシュ、結果を記録する。
5. 生成できない環境は未提供と明記する。開発用の `--development` は旧 ZIP の一時展開先で現行の設定関数を試すための指定。公開判定に使わない。

## 環境別の選択

生成直前に [MathWorks の正式リリース情報](https://www.mathworks.com/products/new_products/latest_features.html) を確認する。確認時刻を UTC で記録し、選択ファイルの confirmation.checked_at に秒までの ISO 8601 形式で入力する。ビルド開始より後の確認は無効。対象ごとに新規セッションで mex -setup C を実行して対応コンパイラを選択し、mexext と対象を照合する。

|拡張子|静的版の対象と依存先|
|---|---|
|mexmaca64|macos/arm64 または universal2。対応する Xcode の C コンパイラと同じ CPU の .dylib を指定する。|
|mexmaci64|macos/universal2。Intel 実行環境と x86_64 を含む .dylib が必要。|
|mexw64|windows/x64。MSVC 系は .lib、MinGW 系は .dll.a のインポートライブラリを指定する。対応する DLL の bin を MATLAB 起動前の PATH に追加する。|
|mexa64|linux/x86_64。対象リリースでサポートされる C コンパイラを選び、共有版 .so と実行時の探索先を揃える。|

本プロジェクトでは Linux ARM64 は C のみを対象とする。Linux の MATLAB 対象は x86_64 であり、mexa64 に ARM64 の C 静的版は使用しない。

R2018a と R2017b は API の区別。使用できる組合せごとに accept_gateway で試験し、同じディレクトリの acceptance.json を保管する。動的参照を検査してから package.py を実行する。対応コンパイラが無い場合はその対象を未提供とする。

[macOS 用の設定](tools/MACOS.ja.md)
