# libis の第三者著作物

[English](THIRD-PARTY.md)

本版の独自部分には MIT License を適用する。第三者部分と旧バイナリはこの許諾の対象外。検証用配布物は外部配布保留。以下は現行ソースの一覧。バイナリを確認する際は、作成元のコミット、BUILD.json と同梱の THIRD-PARTY.txt を照合する。記載が食い違う場合は配布しない。

libis 独自の MATLAB コードと MEX インターフェースのソースには MIT License が適用されます。この許諾は MathWorks 提供物には適用されません。MATLAB 向けにはソースのみを提供し、MEX は利用者が生成します。

MATLAB® と MathWorks® は The MathWorks, Inc. の登録商標です。libis は独立したプロジェクトです。

|対象と出所|版・利用箇所|適用条件と必要な対応|
|---|---|---|
|[MT19937](https://www.math.sci.hiroshima-u.ac.jp/m-mat/MT/emt.html)|2002年の初期化改良版、2005年の著作権表示を含む。mt19937ar.c と同名ヘッダー|BSD 3-Clause 系。MT19937.txt の著作権表示・3条件・免責を保持。原著者名を無断で推薦に使用しない。|
|[GeneralHashFunctions](https://www.partow.net/programming/hashfunctions/index.html)|Arash Partow、2002年。2026-12-28 取得の C 版。実装、ヘッダー、HashTest.c|MIT。GeneralHashFunctions.txt の著作権表示と許諾文・免責を保持。取得 ZIP のハッシュと変更点は NOTICE.md に記載。|
|[GNU GMP](https://gmplib.org/)|6 系。多倍長整数演算。実際の版は構成別に確認|GNU LGPL v3 を選択。利用者が別途導入。|
|[GNU MPFR](https://www.mpfr.org/)|4 系。多倍長浮動小数点演算。実際の版は構成別に確認|GNU LGPL v3 を選択。利用者が別途導入。|
|[MATLAB](https://www.mathworks.com/products/matlab.html)|任意の MEX 構成。ビルド時のリリース・更新番号と契約種別を確認|MathWorks の契約条件に従う。ヘッダー、版情報コード、SDK、実行環境を同梱しない。|

## GMP・MPFR の入手元とリンク方式

次は検証時の例。各成果物のヘッダー版、実際のロード先と版、パッケージの入手元は個別に照合する。

|環境|入手元|GMP / MPFR|実行時の参照名|
|---|---|---|---|
|macOS arm64|Homebrew|6.3.0 / 4.2.2|libgmp.10.dylib、libmpfr.6.dylib|
|Windows x64 MSVC・clang-cl|vcpkg x64-windows|6.3.0 / 4.2.2|gmp-10.dll、mpfr-6.dll|
|Windows x64 UCRT64・CLANG64|MSYS2 各環境|6.3.0 / 4.2.2|libgmp-10.dll、libmpfr-6.dll|
|Ubuntu 24.04 x86_64|Ubuntu パッケージ|6.3.0 / 4.2.1|libgmp.so.10、libmpfr.so.6|

静的版 libis のアーカイブに両依存先の実装を取り込まない。新規 MEX は両方を直接動的リンクする。旧版には静的リンクや MPFR 経由の間接参照がある。上表は旧版の依存関係や MATLAB での動作を保証しない。

## バイナリ別の確認

- **旧版に注意。** GeneralHashFunctions の MIT 版移行は 2688a5e8。旧 C 版 f1191057 とそれを使用した MEX には旧版の Common Public License 表記がある。今回の MIT 許諾を旧バイナリに適用しない。MATLAB 版 ZIP の BUILD.json で legacy_cpl_notice が true の場合も旧表記が含まれる。旧版はローカル検証に限定し、提供前に現行ソースで再構築する。
- GMP・MPFR はリンク先を確認する。静的リンク済み MEX などでは告知文に加えて再リンク用提供物等が必要となる。GNU 原文2件と同じ場所の README.md に確認手順を記載した。
- コンパイラのランタイム、OS ライブラリなどはビルド環境で変わる。追加で同梱する DLL・共有ライブラリや静的に取り込むコードは、実際の版、出所、改変、許諾と必要な告知を記録してから配布を判断する。
- ライセンス原文の場所はソースツリーでは cmake/licenses/、インストール先と ZIP では本書と同じ階層の licenses/。THIRD-PARTY.txt は CMake と ZIP が収録するソース由来の告知であり、本書は適用範囲の一覧である。

[MathWorks の商標表記](https://www.mathworks.com/company/aboutus/policies_statements/trademarks.html)
