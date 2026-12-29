# GMP・MPFR の選択と交換試験

[English](DEPENDENCIES.md)

CMake の `LIBIS_DEPENDENCY_LINKAGE` は libis 自体の `BUILD_SHARED_LIBS` から独立している。インストール後の find_package でも依存物を再選択する。構成時にはライブラリの実体を検査する。明示した `GMP_LIBRARY` と `MPFR_LIBRARY` は優先されるため、方式を変更するときは必要に応じて指定を外す。

|設定|用途|
|---|---|
|AUTO|開発用の既定値。通常の検索先で共有版を優先し、静的版も許容する。UNKNOWN は要調査。|
|SHARED|共有版を要求。Windows ではインポートライブラリを選ぶ。方式が不明または不一致なら停止する。|
|STATIC|開発用の静的リンク検証。静的な GMP・MPFR を要求する。|

Windows で拡張子が同じ場合は llvm-nm、dumpbin または nm を用意し、必要ならライブラリをフルパスで指定する。Linux のリンカスクリプトは実体を判別できない場合がある。その場合は開発パッケージの対応する ELF 共有ライブラリを指定する。

## 実行例

Python 3、CMake、C コンパイラと LLVM の llvm-nm・llvm-readobj を用意する。macOS の単一アーキテクチャで、対応する静的版と共有版の両方をインストールしている場合の例を示す。

```sh
export GMP_ROOT="$(brew --prefix gmp)" MPFR_ROOT="$(brew --prefix mpfr)"
export PATH="$(brew --prefix llvm)/bin:$PATH"
work=$(mktemp -d)
bash test/package/modified_macos.sh "$work/modified"
cmake -S . -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DBUILD_SHARED_LIBS=OFF -DLIBIS_DEPENDENCY_LINKAGE=SHARED \
  -DLIBIS_TEST_REPLACEMENT=ON \
  -DLIBIS_MODIFIED_GMP="$work/modified/libgmp.dylib" \
  -DLIBIS_MODIFIED_MPFR="$work/modified/libmpfr.dylib"
cmake --build "$work/build" --config Release --parallel
ctest --test-dir "$work/build" -C Release -R '^dependency_' --output-on-failure
```

検証用スクリプトは既存の静的版に識別関数を追加して共有版を作り、元の公開シンボルが残ることを調べる。数値演算部分は変更しない。検証用ライブラリと、絶対パスを含む JSON は配布しない。別の環境では、対象と同じ ABI の信頼できる変更版2本を用意する。

- `dependency_modes` は選択・拒否・キャッシュ切替、アーカイブの構成と依存関係判定を検査する。切替は両方式を利用できる macOS・Linux で行う。
- `dependency_providers` は両方が共有版のネイティブビルドで、ヘッダーと実行時の版、ロード先、同一プロセスの数値結果を確認する。
- `dependency_report` は llvm-readobj があるときに `dependencies-Release.json` を作る。リンク入力、実ロード先、CPU、参照名、ハッシュを記録する。直接・間接の区分は検査プログラムから見たもの。Windows のリンク入力は DLL 自体と異なる。
- `dependency_replacement` は明示的に有効にした場合に `replacement-Release.json` を作る。通常、GMP だけ変更、MPFR だけ変更、両方変更の4条件で、同一実行ファイルの SHA-256、実ロード先と内容、各36件の数値出力を照合する。ライブラリ検索パスの変更は子プロセスに限定する。優先順位の高い DLL 等があるときも、指定した実体に交換できなければ失敗する。

この結果は試験対象の実行ファイルと環境に限る。MEX、他の利用者プログラム、別の CPU については個別に検証する。単体の静的 libis アーカイブは梱包時にスライスごとのオブジェクト名とローカル・公開定義を確認する。ヘッダー由来のコードを含め、[告知・ライセンス原文](../../cmake/licenses/README.ja.md)も保持する。

シェルの例はリポジトリ直下で実行します。対象の依存関係試験が実際に実行され、CTest の失敗件数が 0 であることを確認します。

C 静的版の release.py build に --modified GMP_FILE MPFR_FILE --reports REPORT_DIR を指定する。互換性のある共有ライブラリで4通りを梱包前に試験する。記録は実際のアーカイブと利用プログラムに限定する。同じ版の変更ビルドの合格だけで異なる版の互換性は判断できない。

利用者が生成した MEX は test/matlab/macos_replacement.py または test/matlab/native_replacement.py に --reports と元の2本・交換用2本を渡す。条件ごとに MATLAB を再起動し、実際のロード先を検査する。MEX と報告書は C の証跡と分けて非公開で保管する。

Windows の C 交換試験では、DLL の使用が続いて一時ディレクトリを削除できない場合、最長30秒間再試行する。アクセス拒否が続く場合は試験を失敗とする。
