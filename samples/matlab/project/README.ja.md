# MATLAB の自作例

[English](README.md)

このフォルダだけを自分の開発先へコピーし、そこを MATLAB の作業フォルダにする。
ソースから生成した R2018a API 版を使う。第2引数の false は保存済み MEX を検証する開発者専用。再起動後も同じ手順を使う。

```matlab
setup_shared_libis('/absolute/path/to/libis',true)
my_calculation
libis_unsetup
```

PROJECT_OK を確認する。版の変更前に作業を保存し、multi 変数を破棄して MATLAB を再起動する。

`libis_install(destination)` の後は旧設定を外して MATLAB を再起動し、setup_shared_libis の第1引数にコピー先の絶対パスを指定します。自作プロジェクトはコピー先の外に置きます。

自動設定済みなら `which multi_mex -all` で確認し、setup_shared_libis を省いて `my_calculation` を実行します。解除時は個人用 startup.m から目印で囲んだ部分だけを削除して MATLAB を再起動します。

再起動後はコピーしたプロジェクトに戻り、同じ計算を行います。ここでも PROJECT_OK を確認します。

## 共有版の起動方法を選ぶ

[共有版の作成手順](../../../matlab/README.ja.md)で端末ごとに承認用の設定を保存する。次のどちらか一方を使う。同期フォルダ全体を検索パスに追加しない。

### 端末の startup.m に直接書く

信頼できる端末内の setup/ を指定する。下のパスは各端末で変更する。

```matlab
addpath('/absolute/path/to/libis/setup')
libis_shared('start',fullfile(prefdir,'libis-v1.mat'));
```

### サンプルの setup_shared_libis.m を使う

登録版の起動には `libis('start')` を使う。

このプロジェクトで `setup_shared_libis` を実行すると、同じフォルダの libis-R<版>-<mexext>.mat、次に prefdir の libis-v1.mat の順で選択する。明示するときは `setup_shared_libis(profileFile)`。既存の2引数形式も利用できる。プロジェクト外で使う場合は setup_shared_libis.m と libis_shared.m を同じ端末内フォルダに置く。例えば両OSでホームの .libis/current にそろえた場合、次の共通コードを手動で実行するか、端末の startup.m に記載する。

```matlab
if ispc, homeDir=getenv('USERPROFILE'); else, homeDir=getenv('HOME'); end
addpath(fullfile(homeDir,'.libis','current'))
setup_shared_libis
```

解除は multi 変数を消去してから `libis_shared('stop')`。次回の自動起動を止めるには追加した行だけを取り除く。
