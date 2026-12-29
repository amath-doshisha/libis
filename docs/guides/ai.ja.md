# AI で libis を使う

[English](ai.md)

libis の独自部分には MIT License を適用します。検証用 ZIP と旧バイナリの外部配布は保留中です。 コードやバイナリの利用・共有前に、[利用・再配布条件](license.ja.md)を確認してください。

このガイドでは再現可能な例を用意し、生成コードを確認します。対象版、実行したコマンド、実際の出力、未検証の条件を区別して報告します。本体を変更するときの配置とビルド規則は、下記のソース案内で確認します。

**作業前に確認すること**

- 関数名・引数・戻り値を推測しない。宣言とリンク先を照合できなければ、その名前で実装しない。
- 精度、丸め、寸法、許容誤差を先に決める。高精度の十進入力を `double` 経由で作らない。
- 入出力の重複は明示的に対応した操作だけに限る。確保した領域はエラー時にも解放する。
- 比較基準を自動更新しない。用例の成功だけで一般的な誤差保証を主張しない。

## 1. 作業範囲と環境を決める

**利用側**は目的に近い[用例](../../samples/README.ja.md)をそのまま実行してから、自分のプログラムへ移す。本体の変更は不要。[利用ガイド](manual.ja.md)と[プリセット](../../CMakePresets.json)で環境を選ぶ。

- macOS・Linux では下記の POSIX 手順を使える。GMP・MPFR とコンパイラの対象アーキテクチャを合わせる。
- Windows では Visual Studio 用の `msvc`、または対応する MSYS2 シェルの `ucrt64`・`clang64` を選ぶ。構成・ビルド・試験に同名のプリセットを使う。共有版は実行時にインストール先の `bin` を `PATH` に加える。
- [静的ライブラリ](../../lib/README.ja.md)を使う場合は OS、CPU、ABI、依存ライブラリ、ヘッダーの版を照合し、同ページのリンク手順に従う。[配布条件](../../NOTICE.ja.md)を確認する。

**本体開発**では第2節の確認後、第5節の試験も行う。利用側だけの検査と分けて報告する。

### 依存先を固定する

自動検出が適切でない場合、以下のパスを実際のインストール先に置き換え、本体・用例・自作プログラムの各構成コマンドに `-DGMP_ROOT=/opt/gmp -DMPFR_ROOT=/opt/mpfr` を加える。環境変数でも指定できる。CMake の変数が優先される。変更時は新しいビルド先で構成し、各 CMakeCache.txt の GMP_INCLUDE_DIR、GMP_LIBRARY、MPFR_INCLUDE_DIR、MPFR_LIBRARY を確認する。

macOS arm64 で「Unsafe arm64 GMP uses reserved x18」と表示されたら、その GMP は Apple が予約するレジスタを使用している。Darwin 対応の GMP（例 6.3.0）とそれに対応する MPFR に切り替え、利用側も再リンクする。バージョン番号だけで判断せず、`otool -L build/ai/ai_example` と、使用する MPFR の動的ライブラリに対する `otool -L` で間接依存も確認する。静的リンク分は詳細ビルド出力で確認する。

## 2. API を確認する

1. [公開ヘッダー一覧](../../cmake/public-headers.txt)から対象を特定し、[isys.h](../../src/isys.h) と該当ヘッダーで型、引数順、所有権を確認する。[公開シンボル一覧](../../cmake/public-symbols.txt)で関数名を照合し、対象ライブラリへのリンクも試す。
2. [API ガイド](api.ja.md)の推奨名を優先する。例として `libis_dvec_clone` の戻り値は `libis_dvec_free` で解放する。[未実装一覧](../../cmake/unavailable-symbols.txt)の名前や調査用の `LIBIS_DECLARE_UNIMPLEMENTED` に依存しない。
3. 本体の公開ヘッダーは `src/` の原本を編集し、CMake 再構成または `make headers` で再生成する。`include/` は直接編集しない。`make check-headers` で照合する。新しい外部関数は `libis_` で始まる小文字の snake_case、ファイル内限定の補助関数は `static` とする。既存名と呼出規約を保つ。

### 本体の実装を探す

[ソース構成](../../src/README.ja.md)と[実装一覧](../../src/sources.txt)を開く。ヘッダー原本は `src/` 直下にある。実装は一覧から探すか、`src/` 以下を再帰検索する。`src/*.c` だけでは次の分野をすべて見落とす。

| 探す処理 | 実装先 |
|---|---|
| スカラー、多倍長数、入出力 | `src/core/` |
| ベクトル、行列、三次元配列 | `src/matrix/` |
| 連立一次方程式、ニュートン法 | `src/solve/` |
| 固有値、特異値、行列変換 | `src/eigen/` |
| 実区間・複素区間、検証計算 | `src/interval/` |
| 数式処理、多項式、スクリプト | `src/symbolic/` |

乱数の `src/mt19937ar.c` とハッシュの `src/GeneralHashFunctions.c` は出典を追えるよう直下に残す。変更前に [NOTICE.ja.md](../../NOTICE.ja.md) で出典と利用条件を確認する。

**追跡例**　`libis_dvec_clone` の宣言は `src/is_dvec.h`、定義は `src/matrix/dvec.c`。実装一覧で `matrix/dvec.c` を、公開シンボル一覧で関数名を確認する。`test/api/compat.c` は元の配列とは別の領域に値が複製されることを検査し、解放する。第5節のビルド後に `ctest --test-dir build/tests -C Release -R '^api_compat$' --no-tests=error --output-on-failure` で再実行できる。

### 本体変更時の確認事項

- [ ] C ファイルを追加・移動・削除したら、CMake と Make が共有する `src/sources.txt` を更新する。各行に `src/` からの相対パスを1件ずつ記載する。アーカイブと API 索引の衝突を避けるため、大文字・小文字を区別せずに比較しても、C ファイル名がディレクトリ間で重複しないようにする。
- [ ] 公開関数を追加したら、宣言、定義、公開ヘッダー一覧、公開シンボル一覧、日英の Doxygen 説明、試験、用例を一緒に確認する。第5節で `public_header_sync` と関連する API 試験の結果を確認する。

- [ ] Xcode は一覧から再生成する。`git diff -- src/sources.txt` で変更を確認し、生成されたプロジェクトは差分に含めない。

## 3. 数値とメモリを扱う

### 型と所有権

接頭辞の目安は d が倍精度実数（double）、z が倍精度複素数（dcomplex）、r が多倍長実数（rmulti）、c が多倍長複素数（cmulti）。vec はベクトル、mat は行列を表す。例外があるため宣言を優先する。

| 多倍長実数 | 確保 | 値の設定 | 複製 | 解放 |
|---|---|---|---|---|
| スカラー | `libis_rallocate_prec` | `libis_rset_d` | `libis_rallocate_clone` | `libis_rmfree` |
| ベクトル | `libis_rvec_allocate_prec` | `libis_rvec_set_dvec` | `libis_rvec_copy_rvec` | `libis_rvec_free` |
| 行列 | `libis_rmat_allocate_prec` | `libis_rmat_set_d` | `libis_rmat_copy_rmat` | `libis_rmat_free` |

スカラーの複製は新規確保。表のベクトルと行列のコピー先は先に確保する。解放時には確保時の長さ、行列では列間隔と列数を渡す。表の倍精度入力は既に double の値に使う。

**確保失敗**　`libis_rallocate_prec` と `libis_callocate_prec` は失敗時に `LIBIS_FAIL()` を呼び、既定ではプロセスが終了する。戻り値の NULL 検査で回復できない。通常の変換失敗は下例のように解放して戻る。

**精度と丸め**　十進 p 桁の情報量は約 p log₂(10) ビット。例えば30桁なら切り上げて100ビットを出発点とし、余裕を加えて128ビットで試し、さらに精度を上げて結果と残差を比較する。桁落ちや中間丸めがあるので固定の余裕で正確さは保証できない。中間変数にも十分な精度を与える。

MPFR に直接渡す `MPFR_RNDN` はその呼び出しの最近接丸め。libis の `libis_get_round_mode` を参照する演算には `libis_set_round_mode` の設定が効く。変更前に `libis_get_round_mode` で保存し、エラーで戻る経路も含めて復元する。設定はスレッド間で共有される。並列処理中は固定し、変更が必要なら参照する演算も含めて排他制御する。

- **十進入力**　binary64 の最近接丸めでは 9007199254740993 が 9007199254740992 になり、両者の差が 0 になる。文字列から128ビットに直接変換すると差は 1。変換失敗時に値を使わない。
- **行列**　`double a[] = {1,4,2,5,3,6};` は列優先の 2×3 行列。0 始まりで要素は `a[i + lda*j]`。列間隔 `lda` は行数以上で、この例では 2。積 A(2×3) B(3×2) の出力 C(2×2) は別領域に確保し、各行列の列間隔を渡す。区間例の上書きを他の演算に一般化しない。
- **[入出力](binary.ja.md)**　`libis_binary_load` は成功 0。不正引数、開けない場合、先頭4バイトの不足、未対応の形式・型変換は 1。形式と型の受理後の寸法異常、データ不足、確保失敗などは 2。クローズ失敗も 2 が優先される。失敗時は結果を使わない。保存と呼出側が所有するストリームのクローズも検査する。再読込後に精度、符号付きゼロ、無限大、NaN を個別に確認する。致命的エラーはプロセスを終了し得る。未検証の外部入力を直接渡さない。

**精度の区別**　`libis_set_default_prec` は以後の既定精度による確保に作用し、既存変数の精度は変えない。入力で失った桁は計算精度を上げても戻らない。例えば128ビットで計算した 1/3 を小数点以下6桁で表示すると 0.333333 になるが、内部の値は変わらない。誤差は表示値や double への変換値を使わず、多倍長のまま評価する。

### 数値検証

- 参照値 r、計算値 x に対して |x−r| ≤ atol + rtol |r| を使う。絶対許容値 atol は問題の単位と誤差規模に合わせ、相対許容値 rtol は無次元とする。r がゼロなら絶対誤差で判定し、ゼロ近傍でも小さな r で割らない。非有限値は先に別判定する。
- `libis_rsolve` は A を変更せず、右辺を上書きする。右辺には b の複製を渡す。終了情報を確認後、元の値で後退誤差 ‖Ax−b‖/(‖A‖‖x‖+‖b‖) を求める。
- 固有対では v ≠ 0 を確認し、各組の ‖Av−λv‖/((‖A‖+|λ|)‖v‖) を調べる。いずれも整合するノルムを使い、分母がゼロなら絶対残差を報告する。小さい残差だけでは解の前進誤差は保証できない。
- 区間では端点の順序、外向き丸め、独立に求めた値の包含と区間幅を確認する。有限個の標本だけでは全域の包含は証明できない。

## 4. インストール先の用例を検査する

新しいソースツリーの直下で実行する。POSIX シェル、CMake 3.21 以上、C11、GMP、MPFR が必要。インストール先とビルド先は空の状態から始める。`BUILD_TESTING=OFF` は本体用で、用例は別プロジェクトとして構成する。

```sh
cmake -S . -B build/repro -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
cmake --build build/repro --config Release --parallel 4
cmake --install build/repro --config Release --prefix "$PWD/build/local"
cmake -S build/local/share/libis/samples -B build/check -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/build/local"
cmake --build build/check --config Release --parallel 4 --verbose
ctest --test-dir build/check -C Release -V --no-tests=error --output-on-failure
```

[precision](../../samples/c/precision.c) · [decimal](../../samples/c/decimal.c) · [complex_square](../../samples/c/complex_square.c) · [interval](../../samples/c/interval.c) · [matrix_product](../../samples/c/matrix_product.c) · [solve](../../samples/c/solve.c) · [eigen](../../samples/c/eigen.c)

本体の変更後は空の作業先で再ビルド・再インストールする。`build/local` はインストール専用、本体試験は `build/tests` に分ける。`build/check/CMakeCache.txt` の `libis_DIR` と詳細出力のリンクコマンドがともに `build/local` 配下を指すことを確認する。既存の静的ライブラリやシステム版を選んでいたら、探索先を修正し、用例を新しいビルド先で再構成してから判定する。

**合格条件は 7/7。** [登録一覧](../../samples/examples.cmake)と実行名を照合する。`precision` は 1/3 を128ビットの最近接丸め（`MPFR_RNDN`）で x に格納し、130ビットで 3x − 1 = 2⁻¹²⁹ を検査する。表示文字列だけで判定しない。

### 最小プログラム

リポジトリ直下で `build/ai-src/main.c` と `build/ai-src/CMakeLists.txt` に以下を順に保存する。以下は POSIX シェル用。

```c
#include <isys.h>

int main(void)
{
    rmulti *x = libis_rallocate_prec(128);
    cmulti *z = libis_callocate_prec(128);
    int ok = mpfr_set_str(x, "9007199254740993", 10, MPFR_RNDN) == 0;
    if (ok) {
        libis_cset_dd(z, 2, 3);
        ok = mpfr_printf("%.0Rf, (%Rg, %Rg)\n", x, C_R(z), C_I(z)) > 0;
    }
    libis_cmfree(z);
    libis_rmfree(x);
    return !ok;
}
```

```cmake
cmake_minimum_required(VERSION 3.18)
project(ai_example LANGUAGES C)
find_package(libis CONFIG REQUIRED)
add_executable(ai_example main.c)
target_link_libraries(ai_example PRIVATE libis::libis)
if(MSVC)
  target_compile_options(ai_example PRIVATE /utf-8)
endif()
enable_testing()
add_test(NAME ai_example COMMAND ai_example)
```

```sh
cmake -S build/ai-src -B build/ai -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/build/local"
cmake --build build/ai --config Release --verbose
ctest --test-dir build/ai -C Release -V --no-tests=error
```

終了値 0 と出力 `9007199254740993, (2, 3)` の両方を確認する。

日本語 Windows では公開ヘッダーも UTF-8 として読むため、MSVC の利用側ターゲットにも上記の指定を付ける。`build/ai/CMakeCache.txt` の `libis_DIR` と詳細出力の libis のリンク先が両方とも `build/local` 配下であることを確認する。

### 上書きする連立方程式の検証

同じ CMakeLists.txt と次の `main.c` を `build/solve-src` に保存する。上の3コマンドで `build/ai-src` を `build/solve-src`、`build/ai` を `build/solve` に置き換える。3x = 1 の右辺の複製だけを上書きする。128ビットの解から256ビットで絶対残差を求め、2⁻¹²⁰ 以下なら終了値 0 とする。これはこの入力用の許容値である。

```c
#include <isys.h>

int main(void)
{
    libis_set_default_prec(128);
    rmulti **a = libis_rmat_allocate_prec(1, 1, 128);
    rmulti **b = libis_rvec_allocate_prec(1, 128);
    libis_rset_d(a[0], 3);
    libis_rset_d(b[0], 1);
    rmulti **x = libis_rvec_allocate_clone_rvec(1, b);
    int info = -1;
    libis_rsolve(1, 1, x, 1, a, 1, &info);
    int ok = 0;
    if (info == 0 && mpfr_number_p(x[0])) {
        mpfr_t err;
        mpfr_init2(err, 256);
        mpfr_mul(err, a[0], x[0], MPFR_RNDN);
        mpfr_sub(err, err, b[0], MPFR_RNDN);
        mpfr_abs(err, err, MPFR_RNDN);
        ok = mpfr_number_p(err) && mpfr_cmp_ui_2exp(err, 1, -120) <= 0;
        mpfr_clear(err);
    }
    libis_rvec_free(1, x);
    libis_rvec_free(1, b);
    libis_rmat_free(1, 1, a);
    return !ok;
}
```

## 5. 本体を変更した場合の試験

別の空のビルド先を使う。[試験一覧](../../test/README.ja.md)で対象を確認する。Python 3 があると `docs_index` が日英のリンクと用例一覧を検査する。MATLAB/MEX の実行には追加の設定が必要。

```sh
cmake -S . -B build/tests -DBUILD_TESTING=ON -DLIBIS_BUILD_PROGRAMS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/tests --config Release --parallel 4
ctest --test-dir build/tests -C Release --no-tests=error --output-on-failure
```

上記は macOS・Linux の POSIX シェル用。Windows では依存ライブラリの探索先を設定し、以下から環境に対応する本体試験を選ぶ。Visual Studio 2022 x64 の PowerShell では次を実行する。各コマンドの失敗時はそこで止める。

```powershell
cmake --preset msvc
cmake --build --preset msvc
ctest --preset msvc
```

MSYS2 の UCRT64 または CLANG64 シェルでは Ninja と対応コンパイラを用意する。

```sh
case "$MSYSTEM" in
  UCRT64) preset=ucrt64 ;;
  CLANG64) preset=clang64 ;;
  *) echo "Use UCRT64 or CLANG64" >&2; exit 1 ;;
esac
cmake --preset "$preset" &&
cmake --build --preset "$preset" &&
ctest --preset "$preset"
```

**試験の登録確認**　実行前に `ctest --test-dir build/tests -C Release -N`（プリセットでは `ctest --preset msvc -N` など）で確認する。`--no-tests=error` でも一部だけの欠落は検出できない。Python 3 が見つからなければ `public_header_sync` と `docs_index` は未登録。`docs_generate` はさらに Doxygen と Make が必要。`docs_ai_example` は Python 3、ネイティブビルド、相対インストール先が必要。未登録・未実行・失敗・合格を分けて報告する。

## 6. AI への依頼文と完了確認

> 使用可能な API は［範囲］、変更可能なファイルは［一覧］、維持する互換性は［既存 API・呼出規約］、成果物は［コード・試験・文書等］。対象は［利用側／本体］。［OS・CPU・コンパイラ・GMP/MPFR の版］で［操作］を行う。入力は［型・値・寸法・列間隔］、精度は［ビット数］、丸めは［方式］。［参照値］に対する［誤差指標と許容値］を検査し、参照した宣言と再現手順を示す。未確認の条件は明記する。

- [ ] 使用した版、宣言、リンク先、変更ファイルを記録した。
- [ ] 寸法、重複、解放、失敗経路、特殊値を確認した。
- [ ] 用例と本体について、実行コマンド、終了状態、件数、実測値、許容値を分けて示した。
- [ ] 未実施・失敗・未検証環境を明記し、リンク確認と実行確認を区別した。
