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

make を使う場合は先の例の ninja をインストール元のパスも含めて make に替える。生成器ごとにビルド先を分ける。make プリセットは CMake で Makefile を生成する。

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

d は double、z は dcomplex、r は MPFR の rmulti、c は実部・虚部を独立に持つ cmulti。libis_rallocate_prec の単位はビット。libis_rmfree、libis_cmfree、libis_rvec_free、libis_rmat_free を割当関数と対にする。多倍長配列は要素のポインタを格納する。列優先の要素は i+j*LDA、添字は0始まり。行数以上の LDA を指定する。作業領域を書き換える計算では入力を複製しておく。

多倍長配列の要素はポインターです。出力を先に確保し、所有する各オブジェクトは一度だけ解放します。重ね合わせが明示的に許されている場合を除き、入力と出力は別領域に置きます。作業領域として使われる入力は必要に応じて複製してください。

## C 関数名の読み方

`libis_rvec_eq_d2(n,x,y)` はベクトル x の全要素が同じ倍精度スカラー y に等しいとき 1 を返します。gt、ge、lt、le も全要素の判定です。n が 0 の場合はいずれも 1 です。

すべての公開 C 関数には `libis_` を付け、英小文字と数字を使い、語を一つの下線で区切ります。接頭辞の直後は英小文字です。例えば `libis_dvec_clone` は倍精度実ベクトルを複製します。既存の関数は宣言どおりの綴りで呼び出します。

数値計算関数では、`i` は整数、`d` と `z` は倍精度の実数と複素数、`r` と `c` は多倍長の実数と複素数を表します。`ir` と `ic` はそれぞれ実区間と複素区間です。型の後に `scalar`（スカラー）、`vec`（ベクトル）、`mat`（行列）、`mat3`（3次元配列）が続くことがあります。

|例|読み方|
|---|---|
|`libis_radd_rd`|libis_ に続く r は結果の型、add は加算、末尾の rd は入力の順に多倍長実数と倍精度実数を表します。|
|`libis_cvec_add_rvec_cscalar`|多倍長実ベクトルと多倍長複素スカラーを加え、多倍長複素ベクトルに格納します。|
|`libis_eq_rr`|比較では演算が先頭に来ます。多倍長実数どうしの等しさを調べます。|
|`libis_func_add`|func は数式処理の関数群を示します。|

型の並びは主な演算対象を示します。長さや列間隔も含めた引数の順序は宣言で確認してください。

### 引数順と入出力
配列演算では、寸法、結果、主入力の順が基本です。例えば `libis_cvec_add_rvec_cscalar(n,z,x,y)` は各 i で z[i] = x[i] + y を計算します。行列 A の直後の LDA は、隣り合う列の先頭間の要素数です。区間の端点は下端、上端の順です。A0,A1,LDA は同じ列間隔を共有し、A0,LDA0,A1,LDA1 は個別に指定します。多倍長の集約演算は `libis_rsum_rvec(value,n,x)` のようにスカラー出力を寸法より先に置きます。

### 添字の読み方
`libis_rvec_clone_rvec_index(n,y,x,I)` は y[i] に x[I[i]] を複製します。`libis_rvec_index_clone_rvec(n,y,I,x)` は y[I[i]] に x[i] を複製します。どちらも添字は 0 始まりです。後者の複素版は `libis_cvec_index_clone_cvec(n,y,I,x)` です。`libis_rvec_sort_index(I,n,X)` は X を保持します。`libis_func_args_sort_with_index(f,I)` は f 自体の引数列を並べ替えます。

### 連立方程式と固有対
`libis_rsolve(n,NRHS,B,LDB,A,LDA,info)` は A を複製し、成功時に B を解 X で上書きします。`libis_dsolve` と `libis_zsolve` は A も更新し、終了状態を戻り値で返します。`libis_array_rsolve(A,B)` は XA=B を解くため、行列の右除算 `libis_array_mrdivide(B,A)` と引数順が逆です。

`libis_dhpeig` と `libis_zhpeig` の順は (n,X,LDX,Lambda,A,LDA,debug) です。`libis_rhpeig` と `libis_chpeig` は (n,X,LDX,Lambda,A,LDA,debug) で、初期近似 X も読みます。戻り値 k は得られた固有対の個数です。全組が得られたかは k と n を比較します。

### 式のリストの評価
`libis_rvec_func_list`、`libis_irvec_func_list`、`libis_cvec_func_list`、`libis_icvec_func_list`は不足分を NaN にします。リスト以外は空リストとして扱います。

### 多項式
`libis_func_poly_solve_quadratic` は一変数の二次方程式を解きます。`libis_func_poly_get_mono_degree_n(f,n)` の n は項番号ではなく次数です。`libis_func_poly_div_q_and_r(f,g)` の結果は第0要素が商、第1要素が余りです。入力式を再利用するときは渡す前に `libis_func_retain` で参照を確保します。

### 作業領域と終了条件

- `libis_deig_dqds` と `libis_reig_dqds` の b（対角 m 個）と a（副対角 m−1 個）は作業配列を兼ねます。元の行列を再利用する場合は複製を渡してください。
- `libis_csolve_krawczyk` の e に NaN が一つでもあると全半径を再計算します。指定値を使うには全要素を設定します。`libis_rsolve_krawczyk` は毎回計算します。
- `libis_rsolve_newton` と `libis_csolve_newton` は残差が非零のまま反復上限に達すると、それぞれ RSOLVE_NEWTON_FAILED_STEPMAX と 1 を返します。解の採用前に残差を確認してください。
- `libis_array_imulti_lower` と `libis_array_imulti_upper` は区間 R,C の下端と上端をそれぞれ取り出します。通常の d,z では前者が NULL、後者が複製を返します。

### 文字列のハッシュ値

`GeneralHashFunctions.h` の11関数は、共通の関数ポインタ型 `hash_function` で扱える。例えば `hash_function h = libis_pjw_hash;` で数式の記号表が使う関数を選べる。引数には NULL 以外の NUL 終端文字列を渡す。終端までの長さは UINT_MAX バイト以内とする。128 以上のバイトを含むと char の符号の有無で値が変わり得る。`libis_fnv_hash` は GeneralHashFunctions 版で、初期値を 0 とし、各バイトとの排他的論理和の前に 0x811C9DC5 を掛ける。

### 配列の形状と添字

`libis_array_allocate(type, ndim, dim)` は軸長を複製する。0 次元は空配列となる。スカラーは要素数が 1 で、全軸の長さが 1 の配列である。`libis_array_get_ndim` は末尾の長さ 1 の軸を除くため、戻り値だけではスカラーと 0 次元の空配列を区別できない。先に `libis_array_is_empty` を確認する。

形状 [2, 3, 4] の添字 [1, 2, 3] は列優先の位置 23 に対応する。`libis_array_get_position(index, x)` は範囲外の添字に −1 を返す。逆変換の `libis_array_get_index(index, x, t)` は各軸の添字を index に書き込み、位置が範囲外ならエラーハンドラを呼ぶ。所有する配列は `libis_array_free` で解放する。

数値行列では `libis_array_set_eye` が長方形の場合も主対角に 1、残りに 0 を設定する。整数配列では NaN を 0、正の無限大を INT_MAX で表す。倍精度実数で整数配列を埋めるときは小数部を捨て、範囲外の値を INT_MIN または INT_MAX に制限する。整数配列と文字列配列の乱数の両端にも同じ変換を適用する。

### MT19937

単一の種は `libis_init_genrand(s)`、空でない配列は `libis_init_by_array(key, count)` で指定する。後者で key が NULL または count が 0 以下ならエラーハンドラを呼ぶ。生成器の状態を共有するため、複数スレッドからの呼び出しは排他制御する。`libis_genrand_real1`、`libis_genrand_real2`、`libis_genrand_real3` の範囲は順に [0,1]、[0,1)、(0,1)。`libis_genrand_res53` は2回の生成で [0,1) の53ビット値を返す。

### 文字列の所有権

`libis_char_renew(old, source, skip)` は両端を整えた文字列を複製してから old を解放する。source は old の一部でもよい。NULL 同士は等しい。`libis_strings_at(list, i)` が返す文字列はリストが所有し、未設定または範囲外のときは NULL を返す。`libis_strings_index` は未設定の要素を飛ばす。

`libis_strings_item_replace(list, k, other)` は別のリスト other の各要素を移し、other を解放する。other が空なら位置 k の要素を削除する。k が負なら先頭に、要素数以上なら末尾に挿入する。両方に同じリストを指定すると何も変更しない。

### 倍精度複素数の演算

`libis_zget_exp` は絶対値が大きい方の成分の二進指数を返す。例えば 0.125 + 0i では −2、ゼロまたは非有限値では 0 となる。2 進・10 進の桁切り捨ては実部と虚部を個別に処理し、ゼロの符号を保つ。10 進の処理は倍精度演算のため、桁の境界付近で丸めの影響を受ける。

実数を受け取って複素数を返す対数関数は x を x + 0i と解釈する。+0 のとき実部は負の無限大、虚部は 0 になる。−1 の自然対数は iπ となる。`libis_dis_integer` は有限の整数値だけを真とする。複素数の比較順は直交座標モードでは実部、虚部の順、極座標モードでは絶対値、偏角の順である。

### 端末出力

`is_print.h` を読み込み、`libis_fprint_color` に書き込み可能なストリーム、COLOR_* 定数の順で渡す。`libis_fprint_reset` で端末の属性を戻す。ストリームは呼び出し側が管理する。対応する print 関数は標準出力を使う。

## 数学的な確認

`libis_irinv_r` は区間の片端だけが零なら、零でない側の符号で無限端点を決めます。例えば [−2,0] の逆数は [−∞,−0.5] です。零を内部に含む区間と [0,0] では両端を NaN にします。`libis_irmr` は出力精度で中点を求め、その中点から両端を覆う半径を上向きに丸めます。

複素平方根は実部が非負の主値を返し、負の実軸上では入力の虚部の符号（±0）で枝を選びます。複素逆三角関数と逆双曲線関数も主値を使います。例えば `libis_cacosh_c` に −2 + 0i を渡すと acosh(2) + πi になります。

整数ベクトル・行列の加減算とスカラー倍、整数行列の乱数式、`libis_ivec_sum` は最終結果を int の範囲に制限します。`libis_daverage_ivec` は制限前の合計を使い、空入力では NaN を返します。

`libis_array_lsolve(A,B)` は A X = B、`libis_array_rsolve(A,B)` は X A = B を解きます。両関数と `libis_array_inv` は、空・形状不一致・未対応の入力では NULL を返します。求解が失敗を報告した場合は、結果の全要素が NaN になります。

`libis_rget_exp` と `libis_cget_exp` は零や非有限値に対して 0 を返します。複素数では絶対値が大きい方の成分を使います。例えば 0.125 + 0i の二進指数は −2 です。

`libis_cvec_gt` は現在の比較順（実部と虚部、または絶対値と偏角）で全要素対を判定します。`libis_cvec_gtc` は各要素対が有限で実部と虚部がどちらも大きい場合に限り 1 を返します。

`libis_array_trunc2` と `libis_array_trunc10` の桁数はゼロ方向に丸めて int の範囲に制限し、NaN は零とします。有限値で桁数が正でなければ符号付き零を返します。区間の桁の基準は中点の絶対値です。中点が零の場合は両端の絶対値の最大を使います。

`libis_array_get_int` は数値の実部（区間では中点）をゼロ方向に丸めます。`libis_rget_i` と `libis_cget_i` は現在の丸めモードを使います。いずれも int の範囲外は近い方の端値、NaN は零とします。

`libis_svec_copy` の出力先は `libis_svec_allocate` で初期化します。コピー時に置換前の所有文字列を解放します。`libis_array_get_double`、`libis_array_get_multi`、`libis_array_get_imulti` は、文字列配列の一つでも虚数単位を含むと配列全体を複素数に変換します。`libis_array_get_sign` は数値配列の符号を求め、複素数は実部、区間は中点を使います。

`libis_rset_s` と `libis_cset_s` は `0.1` などの単一値を現在の丸めモードで変換し、`[1,2]` のように上下限を指定した場合は中点を取ります。`libis_irset_s` と `libis_icset_s` は単一値の場合も各成分の下限を下向き、上限を上向きに丸めます。実数用の関数は実部だけを使います。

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
