# libis サンプル集

[English](README.md)

初めて使う場合は `decimal` から始める。二つの整数を十進文字列から直接読み込み、差が 1 になることを確かめる。C の各例は単独で実行でき、計算結果を表示して、期待値と一致すれば終了値 0 を返す。

## C の例

|実行ファイル|確認する操作|期待する結果|
|---|---|---|
|[decimal](c/decimal.c)|128 ビットで十進文字列を読み込む|9007199254740993 − 9007199254740992 = 1|
|[precision](c/precision.c)|1/3 を最近接丸めし、より高い精度で丸め誤差を調べる|3x − 1 = 2⁻¹²⁹|
|[complex_square](c/complex_square.c)|複素数の積を計算し実部と虚部を取り出す|(2 + 3i)² = −5 + 12i|
|[interval](c/interval.c)|異なる精度の両端点を使って区間の4乗を計算する|[−3, −2] の4乗は [16, 81]|
|[matrix_product](c/matrix_product.c)|列優先で格納した 2×3 行列と 3×2 行列を掛ける|第1行は 58, 64、第2行は 139, 154|
|[solve](c/solve.c)|連立方程式を解き、元の式で後退誤差を調べる|x = 1、y = 2|
|[eigen](c/eigen.c)|実固有対の個数と各組の相対残差を調べる|固有値は 1 と 3。順序は任意|

### インストール済みの libis を使う

C11 コンパイラ、CMake 3.18 以降、GMP と MPFR の開発用ファイルが必要。次の例では prefix を実際のインストール先に変更する。書き込み可能な作業ディレクトリから実行する。

```sh
prefix=/path/to/install
cmake -S "$prefix/share/libis/samples" -B examples -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build examples --config Release
ctest --test-dir examples -C Release -V
```

単一構成では `./examples/decimal`、Visual Studio では `examples/Release/decimal.exe` を実行できる。Windows で共有ライブラリを使う場合はインストール先の bin と依存 DLL の場所を PATH に追加する。

### リポジトリから試す

リポジトリ直下で実行する。この場合の実行ファイル名には `sample_` が付く。

```sh
cmake -S . -B build/tutorial -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/tutorial --config Release
ctest --test-dir build/tutorial -C Release -L samples -V
```

## MATLAB の例

MEX を有効にしてインストールした場合に利用できる。インストール先を MATLAB の現在のフォルダーにして実行する。

```matlab
addpath(fullfile(pwd,'lib','libis','matlab'))
addpath(fullfile(pwd,'share','libis','samples','matlab'))
basic
interval_basics
```

- `basic.m` は複素数の2乗と固有値 1、3 を表示し、固有対の残差も検査する。
- `interval_basics.m` は区間 [2, 8] の中点 5 と半径 3 を表示し、両端点を復元する。ここで使う値はすべて倍精度で正確に表現できる。

### ソースツリーで MATLAB の例を試す

1. ルートの README の手順7で MEX を作成する。再起動後は手順7.3で読み込む。
2. リポジトリ直下で `addpath(fullfile(pwd,'samples','matlab'))` を実行する。
3. 次の表から関数名を選び、MATLAB のコマンドウィンドウに入力する。各例は実行前の計算精度に戻る。

|関数名|確認する内容|
|---|---|
|`matrix_conversion`|行列の型変換、列の代入、十進文字列と倍精度値の違い|
|`linear_system`|複素連立一次方程式の残差と右除算による解の一致|
|`cancellation`|53・64・128・256 ビットでの桁落ち。厳密値は 1|
|`machine_epsilon`|128 ビットで 1 のすぐ上の値との間隔が 2⁻¹²⁷ になること|
|`prescribed_spectrum`|固有値を 1〜5 に指定した帯行列の構成と検算|
|`plot_eigenvalues`|複素平面上に ±i、2 ± 2i を描画|

自作の main.c は別の作業フォルダに保存してください。導入済みのサンプルは登録されたソースだけをビルドします。

CTest は対応する構成コマンドと同じ場所で実行します。decimal の差が 1 で、選択した試験の失敗が 0 件であることを確認します。
