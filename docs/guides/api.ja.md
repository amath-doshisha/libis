# 公開ヘッダーとAPIの互換性

[English](api.md)

公開ヘッダーの原本は src/ にある。CMake の構成時または `make headers` で、cmake/public-headers.txt に列挙したファイルだけを include/ にコピーする。include/ は生成先なので直接編集しない。`src/libis_storage.h` は公開対象外。

新規の外部関数は libis_ で始まる小文字の snake_case を使用し、ファイル内だけで使う関数は static にする。既存の名前と呼び出し規約を維持する。既存宣言に対応する実装と旧名のラッパーには元の名前を使用する。

|処理|推奨名|互換名|条件|
|---|---|---|---|
|倍精度ベクトル複製|libis_dvec_clone|dvec_allocate_clone、dvec_allocate_clone_dvec|入力は長さ n。返された複製は dvec_free で解放する|
|複素ベクトル平均|libis_zvec_average|zvec_avarage、zaverage_zvec|n > 0。成分別に合計を n で割る|
|多倍長行列の実数除算|rmat_div_rmat_dscalar|rmat_div_d2|列優先。入力と出力それぞれの列間隔を指定する|

既存の外部定義 cconj_clone、chouseholder_qr、chouseholder_qr_nstep、cvec_sub_mul_r、zpow_i にも公開宣言を追加した。これらは従来の名前で呼び出せる。

利用側では `isys.h` をインクルードします。公開ヘッダーの編集は src/ で行い、生成先の include/ は直接編集しません。

## 宣言と実装の照合

公開関数一覧 `cmake/public-symbols.txt` は外部リンク検査の入力。ヘッダー内の static inline とマクロは含まない。未提供一覧 `docs/guides/unavailable.txt` の関数は通常のビルドでは宣言しない。LIBIS_DECLARE_UNIMPLEMENTED は宣言の調査用であり、定義を有効にする機能ではない。現在の一覧に OS やコンパイラの選択で有効になると確認された関数はない。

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

この検査は関数名の過不足、外部リンク、上表の呼び出し結果を確認する。過去の全バイナリとの ABI 互換性や全関数の数値精度を保証するものではない。

検査用のインストール先には専用の空ディレクトリを使用する。`--prefix` は直下の include にあるヘッダーの一覧と内容を照合し、そのヘッダーから通常時と旧宣言有効時の関数を抽出する。lib または lib64 の libis.a について、外部関数の不足・余分な定義・強い定義の重複を調べる。独自の配置では `--archive` で静的ライブラリを指定できる。

## 公開範囲と旧名の検査

- `make check-headers` は公開一覧、原本、コピーの一致を変更せずに検査する。一覧にない .h が include/ にある場合は自動削除せず停止する。公開対象を変更したら一覧と生成先を確認し、原本とコピーを一緒にコミットする。
- 新規 API を追加するときは、変更前の公開一覧を保存し、検査時に `--baseline` で指定する。既存名の削除と新規名の命名規則違反を検出する。旧名復旧などの例外は公開一覧の更新前に個別に確認する。
- インストール後の installed_compat は旧名の宣言とベクトル複製、複素平均、行列除算の動作を検査する。下記はリポジトリ直下で、変更前の HEAD を比較元にする例。

```sh
git show HEAD:cmake/public-symbols.txt > build/api-before.txt
python3 test/api/check.py --prefix "$PWD/build/api-install" --baseline build/api-before.txt $(pkg-config --cflags gmp mpfr)
```

## 関数索引の読み方

各関数の使用例は、引数を宣言し必要な領域を初期化した後の呼び出しを示す。完全なプログラムは利用ガイドの C 用例を参照する。出力先を入力と分けるという説明は、安全に使うための条件を示す。同じ領域での計算を保証する場合は個別に記載している。

例えば、次の呼び出しでは x と y は読み取り専用の入力で、z には 5 と 7 が入る。3 個の配列はすべて呼出側の所有であり、解放関数は不要である。

~~~c
double x[] = {1, 2}, y[] = {4, 5}, z[2];
dvec_add_dvec_dvec(2, z, x, y);
~~~

多倍長版 rvec_add_rvec_rvec では各要素を radd_rr で計算する。各出力要素の精度と get_round_mode() が丸めを決める。複数の演算からなる式では中間値でも丸めが生じ得る。配列の演算式にある MAT と MAT3 は src/is_macros.h の添字規則を表す。

### 式木の寿命

func_aget は親の引数を借用する。親を解放した後も引数を使う場合は、先に参照を一つ増やす。以下は有効な第 0 引数を持ち、呼出側が参照を一つ所有する parent を想定する。

~~~c
func_t *child = func_retain(func_aget(parent, 0));
parent = func_del(parent);
func_print(child);
child = func_del(child);
~~~

### 現行実装の注意点

- cmp_irr は irmid_r で求めた中点を cmp_rr で比較する。cmp_icc は実部・虚部の中点を組にして cmp_cc の比較モードに従う。中点の一致から、端点の一致や区間の包含関係は判断できない。
- irget_exp と irvec_get_exp は中点の二進指数を返す。有限で非零の中点 m に対して 2^(e−1) ≦ |m| < 2^e を満たす e を返す。中点がゼロまたは非有限値のときは 0 を返す。
- icintfloor_c、icintceil_c、icintround_c、icinttrunc_c、ictrunc10_c、ictrunc2_c は実部と虚部を独立に処理する。桁調整では成分の両端がゼロならゼロを保つ。
- `ceig_hqr` と `ceig_hqr_mt` は正方行列の実部と虚部を使い、複素シフト付き QR 法で固有値を求める。収束時は `cvec_sort` の降順で返す。後者の B は複素 Schur 形で、対角の順序は固有値の返却順と異なる場合がある。LDA、LDB は n 以上とする。1 固有値につき 128 回で収束しない場合は未確定の固有値を NaN とし、B に最後の反復結果を格納する。
