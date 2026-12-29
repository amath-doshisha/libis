# libis コマンドラインアプリ

[English](README.md)

ソースを用途別に配置し、実行ファイル名は従来のままにしている。各コマンドのオプションは `-h`、`-help`、`--help` で確認できる。

|ディレクトリ|コマンド|用途|
|---|---|---|
|generate|matgen|Toeplitz、Frank、ipjfact 行列の生成|
|generate|matgen_dhToda|離散戸田系を用いた行列の生成|
|display|matshow|ベクトルや行列の表示・書き出し|
|display|matshow2|同じ次数の正方行列の成分比較|
|display|imatshow2|多倍長ベクトルと区間半径を用いた比較|
|transform|mattrans|行列の転置|
|eigen|mateig|固有値・固有ベクトルの計算|
|eigen|mateig_krawczyk|近似固有対の Krawczyk 法による検証|
|eigen|dqds_rmulti|行列または対角・副対角の二つのベクトルから多倍長で dqds 計算|
|eigen|eig_dqds|固定ファイル名での dqds 計算|
|nonlinear|solve_newton|Newton 法による非線形方程式の求解と誤差評価|

## ビルドと動作確認

GMP、MPFR、CMake、C11 コンパイラを用意し、リポジトリ直下で実行する。Python 3 があると数値結果を確認する cli_numeric も登録される。

```sh
cmake -S . -B build/programs -DLIBIS_BUILD_PROGRAMS=ON -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/programs --config Release --target libis_programs --parallel
ctest --test-dir build/programs -C Release -L cli --output-on-failure
```

Make では `make -C prog check` で同じ構成を作れる。旧方式の `make -C prog` は[環境別の静的ライブラリ](../lib/README.ja.md#legacy-make)と `include/` を使用し、実行ファイルを prog 直下に作る。

## 実行例

以下は単一構成のビルドを使う例。Visual Studio などでは実行ファイルの場所を `build/programs/Release` に読み替える。出力先の同名ファイルは上書きされるため、例では新しい作業ディレクトリを使う。

```sh
bin="$PWD/build/programs"
work=$(mktemp -d) && cd "$work" || exit 1
"$bin/matgen" -n 3 -entry 1,3,1 -o sym.dat
"$bin/matshow" sym.dat
"$bin/mattrans" sym.dat -o transpose.dat
"$bin/matshow2" -input1 sym.dat -input2 transpose.dat
"$bin/mateig" sym.dat -rhpeig -o-val r.dat -o-vec v.dat -o-val-e err.dat
"$bin/mateig_krawczyk" r.dat v.dat sym.dat
"$bin/imatshow2" -input1 r.dat -interval1 err.dat -input2 r.dat -rsub -vv
"$bin/dqds_rmulti" -in sym.dat -out eigen.bin
"$bin/solve_newton" -eqs '{x-1,y-2,z-3}' -n 10
```

- `-prec` はビット単位。表示桁数は対応するコマンドで `-f` または `-e` を使う。整数の後ろに単位などを付けない。
- `imatshow2` は各入力の型と長さをそろえる。第2入力の半径は `-interval2` で指定し、省略時は点として扱う。第1入力の順に最も近い未使用の第2入力を対応付ける。中点・半径のバイナリ保存は `-rrel` または `-crel` で使用する。
- `dqds_rmulti` の行列入力では次数 2 以上の対称三重対角行列を用いる。対角と上側副対角だけを読み取り、対称性やそれ以外の成分は検査しない。ベクトル入力は `-form 1 -indiag A0.bin A1.bin` で長さ n と n−1 の倍精度ベクトルを指定する。
- `eig_dqds` はカレントディレクトリの A0.bin と A1.bin を読み、lambda.bin と lambda_time.txt を書き出す。
- ファイルは libis のバイナリ形式。固有対の個数や検証の成否は各コマンドの計算結果で確認する。

固定名のファイルを扱うコマンドでは実行前に入力をバックアップします。正常終了だけでは解の存在や一意性を証明できません。
