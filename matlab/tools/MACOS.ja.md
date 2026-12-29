# macOS 用 MATLAB ゲートウェイ

[English](MACOS.md)

新しい作業先で最新安定版の MATLAB、Python 3.9+、Xcode Command Line Tools、同じ環境向けの GMP と MPFR のヘッダー・共有ライブラリを用意します。Apple Silicon と Homebrew の場合、accept_gateway に /opt/homebrew/opt/mpfr/lib/libmpfr.dylib、/opt/homebrew/opt/gmp/lib/libgmp.dylib の順に絶対パスを渡します。構成と API ごとに MATLAB を再起動します。CMake の LIBIS_BUILD_MEX=ON は静的版 libis でも共有版の両依存先が必要です。

新しい MEX は @rpath/libgmp.10.dylib と @rpath/libmpfr.6.dylib を直接参照します。MEX と同じ階層の libis-deps に、同一 ABI の信頼できるファイルまたはシンボリックリンクを上記の版付き名称で配置します。ここは Homebrew より優先されます。再起動して `d=multi_mex('libis_dependencies')` で実ロード先と版を確認します。交換先の追加依存関係も別途確認します。MATLAB のライブラリは変更せず、キットには依存物を含めません。

MATLAB にバッチ実行ファイル、KIT に信頼できる arm64 検証キットの展開先を指定し、ソースのルートで実行します。

```sh
export GMP_ROOT=/opt/homebrew/opt/gmp MPFR_ROOT=/opt/homebrew/opt/mpfr
trial=$(mktemp -d)
bash test/package/modified_macos.sh "$trial/libs"
python3 -B test/matlab/macos_replacement.py "$MATLAB" "$KIT" \
  "$GMP_ROOT/lib/libgmp.dylib" "$MPFR_ROOT/lib/libmpfr.dylib" \
  "$trial/libs/libgmp.dylib" "$trial/libs/libmpfr.dylib"
```

通常版と交換3通りを別プロセスで試し、数値、ロード先、MEX のハッシュが変わらないことを確認します。ビルドにはローカルのアドホック署名を使います。リリース署名と再配布の承認は別途必要です。

シェルのコマンドは検証用リポジトリの直下で実行し、4 通りすべてで同じ MEX のハッシュを確認してから報告を採用します。
