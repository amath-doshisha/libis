# libis MATLAB 専用 ZIP

[English](INSTALL.md)

ローカル検証用。外部配布は保留中。展開後はこのファイルと同じ場所にある BUILD.json の release、extension を MATLAB の `['R' version('-release')]`、`mexext` と照合する。MATLAB 本体は含まない。クラスと MEX は一緒に保管し、旧版に上書きしない。

**この ZIP は検証専用です。** 同梱の MEX は公開対象外です。

libis 独自の MATLAB コードと MEX インターフェースのソースには MIT License が適用されます。この許諾は MathWorks 提供物には適用されません。MATLAB 向けにはソースのみを提供し、MEX は利用者が生成します。

MATLAB® と MathWorks® は The MathWorks, Inc. の登録商標です。libis は独立したプロジェクトです。

1. 新しい MATLAB で、展開先の絶対パスを指定する。作業フォルダの変更や genpath は不要。
2. 下記を実行し、`libis OK`、5、行列積の列ベクトル [3;7]、中点と半径 [5 3] を確認する。

```matlab
root = '/absolute/path/to/kit';
addpath(fullfile(root,'matlab','bin'))
libis_setup
disp(double(multi(2)+multi(3)))
disp(double(multi([1 2;3 4])*multi([1;1])))
v = imulti(2,8);
disp([double(imulti_mid(v)) double(imulti_rad(v))])
```

新規 MEX は設定後に libis_doctor で計算と実ロード先を確認する。ビルド用の libis_build_check は master 一式で使用する。必要なら解除前に libis_verify で ZIP 展開物を一括照合する。解除後または再起動後は先頭3行を再実行する。解除時は利用中の変数を保存してから `clear v; libis_unsetup` を実行する。環境が異なる場合は、公開後に GitHub の master 一式を取得し、[ソースからの導入](README.ja.md)に従う。専用 ZIP だけでは再生成できない。[配布条件](DISTRIBUTION.ja.md)も参照する。

この ZIP は非公開の評価専用です。通常は完全なソース一式から手元で MEX を作成してください。拡張子の一致だけでは互換性を判断できません。

<!-- gateway begin -->
<details>
<summary>非公開の評価用 ZIP を使う場合のみ</summary>

提供者の SHA-256 と照合し、空の版別フォルダに一式を展開する。BUILD.json の release と extension を使用する MATLAB のリリースと mexext の出力にそれぞれ照合する。UNVERIFIED と preview は通常の導入に使わない。

### 対応する MEX を使う

新しい MATLAB セッションで、root を **matlab フォルダの親**の絶対パスに変更する。作業フォルダは自分のプロジェクトのままでよい。

```matlab
root = '/absolute/path/to/libis';
addpath(fullfile(root,'matlab','bin'))
libis_setup
libis_check
```

現在のリリースと OS・CPU に合う拡張子の中から R2018a、次に R2017b を探す。各 API では appleclang、msvc、clang、残りは名前順。自動選択は実際にロードして基本・行列・区間計算を試し、不合格の候補を警告して次へ進む。引数を指定した場合は別の構成を選ばない。版やクラスの混在は解消してから再実行する。照合には JVM が必要。読み込みに失敗したら下の対処を確認する。旧 ZIP には libis_check がないため、同梱の説明を使用する。

設定後に `libis_verify` で実行用ファイルを一括照合できる。JVM が必要。解除後は matlab/bin の登録も外れるため、再設定は addpath から繰り返す。

新規の配布 MEX またはローカル MEX を選択後、`libis_doctor` を実行する。ファイル、選択した MEX、スカラー・行列・区間計算、GMP と MPFR の実ロード先と版を表示する。依存先を照会できない旧版は対象外。

</details>
<!-- gateway end -->
