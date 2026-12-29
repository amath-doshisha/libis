# 公開ヘッダーと C API

[English](api.md)

公開ヘッダーの原本は src/ にある。CMake の構成時または `make headers` で、cmake/public-headers.txt に列挙したファイルだけを include/ にコピーする。include/ は生成先なので直接編集しない。`src/libis_storage.h` は公開対象外。
すべての公開 C 関数は `libis_` で始まります。`libis_func_end()` は引数を取りません。固有対の計算と添字付き複製の宣言を以下に示します。
利用側では `isys.h` をインクルードします。


~~~c
int libis_dhpeig(int n, double *X, int LDX, double *Lambda, double *A, int LDA, int debug);
int libis_dhpeig_1pair(int n, double *x, double *lambda, double *E, int *Step, double *A, int LDA, double *z, int debug);
void libis_rvec_index_clone_rvec(int n, rmulti **y, int *I, rmulti **x);
int libis_zhpeig(int n, dcomplex *X, int LDX, dcomplex *Lambda, dcomplex *A, int LDA, int debug);
int libis_zhpeig_1pair(int n, dcomplex *x, dcomplex *lambda, double *E, int *Step, dcomplex *A, int LDA, dcomplex *z, int debug);
~~~

## 宣言と実装の照合

公開関数一覧 `cmake/public-symbols.txt` は外部リンク検査の入力。ヘッダー内の static inline とマクロは含まない。未提供一覧 `cmake/unavailable-symbols.txt` の関数は通常のビルドでは宣言しない。LIBIS_DECLARE_UNIMPLEMENTED は宣言の調査用であり、定義を有効にする機能ではない。現在の一覧に OS やコンパイラの選択で有効になると確認された関数はない。

Unix の静的ビルドでは Clang、nm、pkg-config を使って次のように確認する。

```sh
cmake -S . -B build/api -DBUILD_SHARED_LIBS=OFF
cmake --build build/api
ctest --test-dir build/api -L api --output-on-failure
cmake --install build/api --prefix "$PWD/build/api-install"
python3 test/api/check.py --prefix "$PWD/build/api-install" $(pkg-config --cflags gmp mpfr)
cmake -S samples -B build/api-user -DCMAKE_PREFIX_PATH="$PWD/build/api-install" -DLIBIS_API_PROBE="$PWD/build/api/check_api.c"
cmake --build build/api-user
ctest --test-dir build/api-user --output-on-failure
```

この検査は関数名の過不足、外部リンク、ベクトル複製、複素平均、行列除算を確認する。全関数の数値精度を保証するものではない。

検査用のインストール先には専用の空ディレクトリを使用する。`--prefix` は直下の include にあるヘッダーの一覧と内容を照合し、そのヘッダーから通常時とLIBIS_DECLARE_UNIMPLEMENTED 定義時の関数を抽出する。lib または lib64 の libis.a について、外部関数の不足・余分な定義・強い定義の重複を調べる。独自の配置では `--archive` で静的ライブラリを指定できる。

## 今後の公開範囲の検査

- `make check-headers` は公開一覧、原本、コピーの一致を変更せずに検査する。一覧にない .h が include/ にある場合は自動削除せず停止する。公開対象を変更したら一覧と生成先を確認し、原本とコピーを一緒にコミットする。
- 新規 API を追加するときは、変更前の公開一覧を保存し、検査時に `--baseline` で指定する。既存名の削除と新規名の命名規則違反を検出する。
- インストール後の installed_compat は公開宣言とベクトル複製、複素平均、行列除算の動作を検査する。下記はリポジトリ直下で、変更前の HEAD を比較元にする例。

```sh
git show HEAD:cmake/public-symbols.txt > build/api-before.txt
python3 test/api/check.py --prefix "$PWD/build/api-install" --baseline build/api-before.txt $(pkg-config --cflags gmp mpfr)
```

## 関数索引の読み方

各関数の使用例は、引数を宣言し必要な領域を初期化した後の呼び出しを示す。完全なプログラムは利用ガイドの C 用例を参照する。出力先を入力と分けるという説明は、安全に使うための条件を示す。同じ領域での計算を保証する場合は個別に記載している。

例えば、次の呼び出しでは x と y は読み取り専用の入力で、z には 5 と 7 が入る。3 個の配列はすべて呼出側の所有であり、解放関数は不要である。

~~~c
double x[] = {1, 2}, y[] = {4, 5}, z[2];
libis_dvec_add_dvec_dvec(2, z, x, y);
~~~

多倍長版 libis_rvec_add_rvec_rvec では各要素を libis_radd_rr で計算する。各出力要素の精度と libis_get_round_mode() が丸めを決める。複数の演算からなる式では中間値でも丸めが生じ得る。配列の演算式にある MAT と MAT3 は src/is_macros.h の添字規則を表す。

### 式木の寿命

libis_func_aget は親の引数を借用する。親を解放した後も引数を使う場合は、先に参照を一つ増やす。以下は有効な第 0 引数を持ち、呼出側が参照を一つ所有する parent を想定する。

~~~c
func_t *child = libis_func_retain(libis_func_aget(parent, 0));
parent = libis_func_del(parent);
libis_func_print(child);
child = libis_func_del(child);
~~~

### 現行実装の注意点

- libis_cmp_irr は libis_irmid_r で求めた中点を libis_cmp_rr で比較する。libis_cmp_icc は実部・虚部の中点を組にして libis_cmp_cc の比較モードに従う。中点の一致から、端点の一致や区間の包含関係は判断できない。
- libis_irget_mid_exp と libis_irvec_get_mid_exp は中点の二進指数を返す。有限で非零の中点 m に対して 2^(e−1) ≦ |m| < 2^e を満たす e を返す。中点がゼロまたは非有限値のときは 0 を返す。
- libis_icintfloor_c、libis_icintceil_c、libis_icintround_c、libis_icinttrunc_c、libis_ictrunc10_c、libis_ictrunc2_c は実部と虚部を独立に処理する。桁調整では成分の両端がゼロならゼロを保つ。
- `libis_ceig_hqr` と `libis_ceig_hqr_mt` は正方行列の実部と虚部を使い、複素シフト付き QR 法で固有値を求める。収束時は `libis_cvec_sort` の降順で返す。後者の B は複素 Schur 形で、対角の順序は固有値の返却順と異なる場合がある。LDA、LDB は n 以上とする。1 固有値につき 128 回で収束しない場合は未確定の固有値を NaN とし、B に最後の反復結果を格納する。
