# libis 利用ガイド

[English](manual.md)

libis の独自部分には MIT License を適用します。検証用 ZIP と旧バイナリの外部配布は保留中です。 コードやバイナリの利用・共有前に、[利用・再配布条件](license.ja.md)を確認してください。

C11、GMP、MPFR、CMake を使う。CMake 3.21 以降なら次の手順で CLI とテストもビルドできる。

```sh
cmake --preset ninja
cmake --build --preset ninja
ctest --preset ninja
cmake --install build/ninja --prefix "$PWD/out"
cmake -S "$PWD/out/share/libis/samples" -B build/examples -DCMAKE_PREFIX_PATH="$PWD/out"
cmake --build build/examples
ctest --test-dir build/examples --output-on-failure
```

生成器は cmake --list-presets で選ぶ。shared、make、xcode、msvc、clang-cl、ucrt64、clang64 は別ディレクトリに生成する。構成・ビルド・テストには同名のプリセットを使う。複数構成のインストールには --config Release を付ける。GMP_ROOT と MPFR_ROOT は対象と同じアーキテクチャのものを指定する。ローカルのパスは CMakeUserPresets.json に置く。MSYS2 は対応するシェルから実行する。

|プリセット|選択の目安|ビルド先|
|---|---|---|
|ninja|Ninja 導入済みで端末から操作|build/ninja|
|make|make で Unix Makefiles を使用|build/make|
|xcode|macOS の IDE で複数構成を使用|build/xcode|

make を使う場合は先の例の ninja をインストール元のパスも含めて make に替える。生成器ごとにビルド先を分ける。make プリセットは CMake で Makefile を生成する。従来のソース用 Makefile とは独立している。

## macOS で Xcode を使う

Xcode 本体を導入し、使用する開発環境を選択する。`xcodebuild -version` が成功することを確認する。対象 CPU に合わせて GMP_ROOT と MPFR_ROOT を設定し、リポジトリ直下で xcode プリセットを確認してプロジェクトを生成する。

```sh
cmake --list-presets
cmake --preset xcode
```

構成が成功したら、同じ場所で次を実行して生成済みのプロジェクトを開く。見つからない場合は構成時のエラーを先に解消する。

```sh
open build/xcode/libis.xcodeproj
```

ライブラリだけを作る場合は `libis`、既定の全体ビルドは `ALL_BUILD`、実行例は `test_manual` を選ぶ。ライブラリ自体は実行できない。Product → Scheme → Edit Scheme で Run → Info → Build Configuration を開き、ステップ実行には Debug、最適化した実行には Release を選ぶ。xcode のビルド・試験プリセットは Release を選ぶため、デバッグ時は両コマンドで Debug を明示する。

test_manual では Product → Build、次に Product → Run を選ぶ。Release の全試験は端末で次の順に実行する。失敗時は中止し、全件合格後に限り新しい out に導入する。続きはルートの README 手順6を参照。

```sh
cmake --build --preset xcode
ctest --preset xcode --output-on-failure
cmake --install build/xcode --config Release --prefix "$PWD/out"
```

Debug で1件だけ試す場合はルートで次を実行し、manual_contracts の合格を確認する。

```sh
cmake --build build/xcode --config Debug --target test_manual
ctest --test-dir build/xcode -C Debug -R '^manual_contracts$' --no-tests=error -V
```

既定の静的版は `build/xcode/Release/libis.a` または `build/xcode/Debug/libis.a` に生成される。上記の Release 導入後は `out/lib/libis.a` と `out/include/` のヘッダーを組にして自作アプリで使う。

## 型と所有権

d は double、z は dcomplex、r は MPFR の rmulti、c は実部・虚部を独立に持つ cmulti。rallocate_prec の単位はビット。rmfree、cmfree、rvec_free、rmat_free を割当関数と対にする。多倍長配列は要素のポインタを格納する。列優先の要素は i+j*LDA、添字は0始まり。行数以上の LDA を指定する。作業領域を書き換える計算では入力を複製しておく。

多倍長配列の要素はポインターです。出力を先に確保し、所有する各オブジェクトは一度だけ解放します。重ね合わせが明示的に許されている場合を除き、入力と出力は別領域に置きます。作業領域として使われる入力は必要に応じて複製してください。

## 数学的な確認

- samples/c/precision.c は128ビットの 1/3 を最近接丸めで表示し、130ビットで `3*x - 1 = 2^-129` を厳密に照合する。test/numerical/irpow.c では厳密な有理数 1/3 を用いて両側からの包含を確認する。
- samples/c/interval.c は異なる出力精度で [-3,-2] の4乗を同じ領域に格納する。結果は [16,81]。負の指数で零を含む区間は両端 NaN とする。
- samples/c/solve.c は (1,2) を解に持つ系で、無限大ノルムの後退誤差 ‖b−Ax‖/(‖A‖‖x‖+‖b‖) を倍精度変換後に 1e−14 以下と確認する。悪条件系では小さな後退誤差だけで解の桁数を保証できない。
- samples/c/eigen.c は固有値1と3を順不同で照合する。零ベクトルと非有限値を除き、‖Av−λv‖∞/((‖A‖∞+|λ|)‖v‖∞) を 1e−12 以下とする。重複時は基底の一致を要求せず、対応する部分空間を検査する。これらの閾値は例題専用。
- test_cnewton --require-proof は検証不成立で3を返す。近似解の収束と存在・一意性の証明を区別する。test_array の未対応の拡張は診断試験に含める。

## 実行例

以下は CTest がビルドして終了値を検査する samples/c の原本。成功時は 0 を返す。

### 精度と解放

@verbinclude precision.c

### 十進文字列からの入力

隣り合う整数 2⁵³ + 1 と 2⁵³ を十進文字列から 128 ビットで読み込み、差が 1 になることを確認する。先に倍精度に丸めると差が失われる。

@verbinclude decimal.c

### 複素数の積

複素数 2 + 3i を2乗する。実部 −5 と虚部 12 を別々に確認する。

@verbinclude complex_square.c

### 区間の整数べき

@verbinclude interval.c

### 列優先の行列積

2 行 3 列と 3 行 2 列の行列を掛ける。列間隔はそれぞれ 2 と 3 で、積の第1行は 58, 64 になる。

@verbinclude matrix_product.c

### 連立一次方程式

@verbinclude solve.c

### 固有対の残差

@verbinclude eigen.c

## MATLAB

`-DLIBIS_BUILD_MEX=ON` でビルドして上記のインストール先に配置する。インストール先を MATLAB の作業フォルダーにして次を実行する。配置を変更した場合は lib と share を読み替える。

```matlab
addpath(fullfile(pwd,'lib','libis','matlab'))
addpath(fullfile(pwd,'share','libis','samples','matlab'))
basic
interval_basics
```

basic は複素数の積、固有値、固有対の相対残差を確認する。interval_basics は区間 [2, 8] の中点 5 と半径 3 から両端点を復元する。Windows の共有版では起動前にインストール先の bin を PATH に追加する。

eig(A) は固有値ベクトル、[V,D]=eig(A) は対角行列 D を返す。完全な固有ベクトル系を得られない場合は例外。eig_verify の第2出力は固有値ベクトルで、第3・第4出力はそれぞれ固有ベクトルと固有値の誤差情報。test/matlab/ の test_multi_gateway で動作を確認できる。

## 参考文献

- [GNU MPFR Manual](https://www.mpfr.org/mpfr-current/mpfr.html)　丸めモードと特殊値。
- Moore, Kearfott, Cloud, [Introduction to Interval Analysis](https://doi.org/10.1137/1.9780898717716)　区間包含と非線形方程式。
- Higham, [Accuracy and Stability of Numerical Algorithms, 2nd ed.](https://doi.org/10.1137/1.9780898718027)　後退誤差と条件数。
- [LAPACK Users' Guide, How to Measure Errors](https://www.netlib.org/lapack/lug/node75.html)　残差と精度評価。
