# MATLAB の自作例

[English](README.md)

このフォルダだけを自分の開発先へコピーし、そこを MATLAB の作業フォルダにする。
ソースから生成した R2018a API 版を使う。第2引数の false は保存済み MEX を検証する開発者専用。再起動後も同じ手順を使う。

```matlab
setup_libis('/absolute/path/to/libis',true)
my_calculation
libis_unsetup
```

PROJECT_OK を確認する。版の変更前に作業を保存し、multi 変数を破棄して MATLAB を再起動する。

`libis_install(destination)` の後は旧設定を外して MATLAB を再起動し、setup_libis の第1引数にコピー先の絶対パスを指定します。自作プロジェクトはコピー先の外に置きます。

自動設定済みなら `which multi_mex -all` で確認し、setup_libis を省いて `my_calculation` を実行します。解除時は個人用 startup.m から目印で囲んだ部分だけを削除して MATLAB を再起動します。

再起動後はコピーしたプロジェクトに戻り、同じ計算を行います。ここでも PROJECT_OK を確認します。
